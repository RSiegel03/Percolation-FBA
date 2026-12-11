"""Sweep CLI: every FBA parameter sweep and the randomized-network ensembles, one entry point.

    python -m percfba.run <sweep> --model {textbook,iML1515} [options]
    python -m percfba.run --help                       # every option, with the sweeps it applies to

sweep             notebook cell   writes (in $PERCFBA_DATA, default data/)       FBA?
essentiality      B1/B3           model_summary_<model>.json                     yes
complexity        B4              complexity_<model>.npz                         yes
richness          B7              richness_<slug>.npz                            yes
joint             B8              joint_<slug>[_zoomed].npz                      yes
mu --along complexity   B5        mu_<model>[_zoomed].npz       (reads complexity_<model>.npz)
mu --along richness     -         mu_richness_<model>.npz       (reads richness_<slug>.npz)
mu --along joint        -         mu_joint_<model>[_zoomed].npz (reads joint_<slug>[_zoomed].npz)
targeted          C1              targeted_<model>.npz                           yes
random-ensemble   Random nb 4     random_ensemble_<n>.npz (--model both)          yes
random-structure  (D3, new)       random_structure_ensemble_<model>.npz          no (graph only)
random-structure --layout  nb 2   random_structure_<model>.npz (fig07: seed-0 layout; FBA
                                  biomass check unless --no-biomass)

<slug> is "ec_core" for textbook (the notebooks' name) and the model id otherwise. "_zoomed"
is added when the phi or f range is not [0, 1]. Keys are those of the existing files (see
CLAUDE.md "Cached data keys"); every file also stores `command` (the exact command line),
`git_hash`, `created` and package/solver versions. essentiality's JSON holds the growth rates
on the complete and reference minimal medium, E_complete, E_minimal, E_m and the essential
reaction IDs behind each count (U5, U6).

Defaults (decision D10): 100 replicates for every FBA sweep; 101-point phi and f grids on
[0, 1] for complexity, richness and mu; mu on iML1515 zoomed to 51 points on phi in [0.95, 1];
joint 50 x 50, iML1515 zoomed to phi in [0.95, 1], f in [0.6, 1]. Seeds: complexity 1,
richness 2, joint 3, targeted 42; random sweeps use networks seeds --seed .. --seed+n-1
(default 0..999). mu --along richness/joint replays its source sweep's orders, so its seed
and n_reps default to the ones stored in the source file. random-structure path lengths are
exact (all sources) for textbook and a 200-source sample for iML1515, sampled with
random.Random(--path-seed) for the real network and --path-seed + 1 + s for network seed s.
Both models load as percfba.model.load / network_stats.load_graph: textbook from cobra's
bundle, iML1515 from BiGG (D7).

Safety: an existing output file is never overwritten without --force. --check recomputes
and compares with the existing file, writing nothing. --dry-run prints the resolved settings
and the output path, and loads nothing.

random-ensemble runs its seeds in chunks of --chunk (default 25), each in a fresh child process
(so the memory cobra/Gurobi leak per seed is returned when the child exits), and after each
chunk saves the records so far to <out>.partial.json. Rerunning the same command resumes from
that checkpoint; it is deleted once the .npz is written. Delete it by hand to start over.

Environments: random-structure (without --layout) is graph-only and runs in anaconda base.
Everything else imports cobra and solves LPs: run it in a fresh M3 process (Gurobi via the
gurobipy wheel, license ~/gurobi.lic; anaconda base has only GLPK). From the repo root:

    env -i HOME=$HOME LANG=C.UTF-8 PATH=$HOME/anaconda3/envs/M3/bin:/usr/bin:/bin \\
        PERCFBA_DATA=data/smoke \\
        $HOME/anaconda3/envs/M3/bin/python -s -u -m percfba.run complexity --model textbook \\
        --n-reps 2 > logs/complexity_textbook.log 2>&1

(-s, not -I: -I would drop the repo root from sys.path, so `-m percfba` would not import.)
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import shlex
import sys
import time
from datetime import datetime, timezone

import numpy as np

from percfba import paths
from percfba.progress import Progress

SWEEPS = ("essentiality", "complexity", "richness", "joint", "mu", "targeted",
          "random-ensemble", "random-structure")
FBA_REPS = 100                 # D10
CHUNK = 25                     # random-ensemble: seeds per child process and per checkpoint
N_NETWORKS = 1000              # random-ensemble / random-structure
SEED = {"complexity": 1, "richness": 2, "joint": 3, "targeted": 42,
        "random-ensemble": 0, "random-structure": 0}
MU_FULL_NB = {"textbook": 1.264, "iML1515": 20.727}    # complete-medium growth in the notebooks
TARGETED_NB = {"Degree": (0.9912, 0.0097), "Excess Degree": (0.9905, 0.0059),   # C1 printout
               "Betweenness": (0.9875, 0.0089), "Closeness": (0.9942, 0.0060)}  # (20 reps, seed 42)
LAYOUT_SEED, LAYOUT_ITERS = 42, 50
LAYOUT_NB = {   # numbers in the panel titles of archive:results/random_vs_real_structure.png
    "real": dict(scc=77.5, source=11.6, sink=7.7, isolated=3.2, reach_pct=73.1, stuck=505,
                 made=66, growth=74.9, missing=[]),
    "rand": dict(scc=89.8, source=2.0, sink=7.8, isolated=0.4, reach_pct=96.3, stuck=70,
                 made=65, growth=0.0, missing=["2ohph_c"]),
}

# Which sweeps accept each option (checked after parsing, so a stray option fails loudly).
GRID_OPTS = ("phi_min", "phi_max", "n_phi", "f_min", "f_max", "n_f")
APPLIES = {
    "n_reps": {"complexity", "richness", "joint", "mu", "targeted", "random-ensemble",
               "random-structure"},
    "seed": {"complexity", "richness", "joint", "mu", "targeted", "random-ensemble",
             "random-structure"},
    "phi_min": {"complexity", "joint", "mu"}, "phi_max": {"complexity", "joint", "mu"},
    "n_phi": {"complexity", "joint", "mu"},
    "f_min": {"richness", "joint"}, "f_max": {"richness", "joint"}, "n_f": {"richness", "joint"},
    "along": {"mu"}, "source": {"mu"},
    "alpha": {"targeted"}, "pareto_shape": {"targeted"},
    "n_sources": {"random-structure"}, "path_seed": {"random-structure"},
    "layout": {"random-structure"}, "no_biomass": {"random-structure"},
    "chunk": {"random-ensemble"},
    "check": SWEEPS[1:],
}

T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:8.1f}s] {msg}", flush=True)


def slug(model_id):
    return "ec_core" if model_id == "textbook" else model_id


# ---------------------------------------------------------------- arguments
def build_parser():
    ap = argparse.ArgumentParser(
        prog="python -m percfba.run",
        description="Run one sweep and write its file to $PERCFBA_DATA (default data/).\n\n"
                    + __doc__[__doc__.index("sweep  "):__doc__.index("<slug> is")],
        epilog="Defaults, seeds, naming and the M3 launch line: the module docstring "
               "(python -c 'import percfba.run as r; print(r.__doc__)').",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sweep", choices=SWEEPS)
    ap.add_argument("--model", required=True, choices=["textbook", "iML1515", "both"],
                    help="'both' only for random-ensemble (its file holds both models)")
    ap.add_argument("--n-reps", type=int, help=f"replicates (FBA sweeps, default {FBA_REPS}) "
                    f"or networks (random sweeps, default {N_NETWORKS})")
    ap.add_argument("--seed", type=int, help="RNG seed (complexity 1, richness 2, joint 3, "
                    "targeted 42); first network seed for random sweeps (0)")

    g = ap.add_argument_group("grids (D10 defaults; complexity, richness, joint, mu --along complexity)")
    g.add_argument("--phi-min", type=float, help="0; joint and mu on iML1515: 0.95")
    g.add_argument("--phi-max", type=float, help="1")
    g.add_argument("--n-phi", type=int, help="101; joint 50; mu on iML1515 51")
    g.add_argument("--f-min", type=float, help="0; joint on iML1515: 0.6")
    g.add_argument("--f-max", type=float, help="1")
    g.add_argument("--n-f", type=int, help="101; joint 50")

    g = ap.add_argument_group("mu")
    g.add_argument("--along", choices=["complexity", "richness", "joint"], default="complexity",
                   help="which sweep's orders mu is evaluated along (default complexity)")
    g.add_argument("--source", help="input file in the data folder (default: that sweep's file)")

    g = ap.add_argument_group("targeted")
    g.add_argument("--alpha", type=float, default=2.5, help="centrality bias exponent (default 2.5)")
    g.add_argument("--pareto-shape", type=float, default=2.0, help="Pareto noise shape (default 2.0)")

    g = ap.add_argument_group("random-structure")
    g.add_argument("--n-sources", type=int, help="path-length sources; 0 = all "
                   "(default: all for textbook, 200 for iML1515)")
    g.add_argument("--path-seed", type=int, default=42,
                   help="path sample seed of the real network; network seed s uses path-seed + 1 + s (default 42)")
    g.add_argument("--layout", action="store_true",
                   help="write the fig07 file instead: real vs one randomized network (seed "
                        "--seed), layouts and per-node classes")
    g.add_argument("--no-biomass", action="store_true",
                   help="--layout without the biomass-precursor FBA check")

    g = ap.add_argument_group("random-ensemble")
    g.add_argument("--chunk", type=int, default=CHUNK,
                   help=f"seeds per child process and per checkpoint (default {CHUNK})")

    g = ap.add_argument_group("output")
    g.add_argument("--out", help="file name in the data folder (default: as in the table above)")
    g.add_argument("--force", action="store_true", help="overwrite an existing output file")
    g.add_argument("--check", action="store_true",
                   help="recompute and compare with the existing file; write nothing")
    g.add_argument("--dry-run", action="store_true",
                   help="print the resolved settings and output path, then stop")
    return ap


def parse_args(argv=None):
    ap = build_parser()
    args = ap.parse_args(argv)
    defaults = vars(ap.parse_args([args.sweep, "--model", args.model]))
    for opt, sweeps in APPLIES.items():
        if getattr(args, opt) != defaults[opt] and args.sweep not in sweeps:
            ap.error(f"--{opt.replace('_', '-')} does not apply to {args.sweep}")
    if args.sweep == "mu" and args.along != "complexity":
        bad = [o for o in GRID_OPTS if getattr(args, o) is not None]
        if bad:
            ap.error(f"mu --along {args.along} takes its grid from --source, not --{bad[0].replace('_', '-')}")
    if args.sweep == "mu" and args.along == "complexity" and args.seed is not None:
        ap.error("mu --along complexity reuses the stored orders and draws no random numbers: no --seed")
    if args.sweep != "mu" and args.source:
        ap.error("--source applies to mu only")
    if args.model == "both" and args.sweep != "random-ensemble":
        ap.error("--model both applies to random-ensemble only")
    if args.sweep == "random-ensemble" and args.model != "both" and not (args.check or args.dry_run):
        ap.error("random-ensemble writes both models into one file: use --model both")
    if args.no_biomass and not args.layout:
        ap.error("--no-biomass needs --layout")
    if args.check and args.force:
        ap.error("--check and --force exclude each other")
    if args.chunk < 1:
        ap.error("--chunk must be >= 1")
    if args.n_reps is not None and args.n_reps < 1:
        ap.error("--n-reps must be >= 1")
    return args


def _grid(args, axis, default):
    lo = default[0] if getattr(args, f"{axis}_min") is None else getattr(args, f"{axis}_min")
    hi = default[1] if getattr(args, f"{axis}_max") is None else getattr(args, f"{axis}_max")
    n = default[2] if getattr(args, f"n_{axis}") is None else getattr(args, f"n_{axis}")
    return (float(lo), float(hi), int(n))


def resolve(args):
    """Fill in every default; returns a dict of settings, including the output file name."""
    s, mid = args.sweep, args.model
    iml = mid == "iML1515"
    r = dict(sweep=s, model=mid)
    if s in ("complexity", "richness", "joint", "targeted"):
        r["n_reps"] = args.n_reps or FBA_REPS
        r["seed"] = SEED[s] if args.seed is None else args.seed
    if s == "complexity":
        r["phi"] = _grid(args, "phi", (0.0, 1.0, 101))
        name = f"complexity_{mid}.npz"
    elif s == "richness":
        r["f"] = _grid(args, "f", (0.0, 1.0, 101))
        name = f"richness_{slug(mid)}.npz"
    elif s == "joint":
        r["phi"] = _grid(args, "phi", (0.95 if iml else 0.0, 1.0, 50))
        r["f"] = _grid(args, "f", (0.6 if iml else 0.0, 1.0, 50))
        zoomed = r["phi"][:2] != (0.0, 1.0) or r["f"][:2] != (0.0, 1.0)
        name = f"joint_{slug(mid)}{'_zoomed' if zoomed else ''}.npz"
    elif s == "essentiality":
        name = f"model_summary_{mid}.json"
    elif s == "targeted":
        r.update(alpha=args.alpha, pareto_shape=args.pareto_shape)
        name = f"targeted_{mid}.npz"
    elif s == "mu":
        r["along"] = args.along
        if args.along == "complexity":
            r["phi"] = _grid(args, "phi", (0.95, 1.0, 51) if iml else (0.0, 1.0, 101))
            r["source"] = args.source or f"complexity_{mid}.npz"
            name = f"mu_{mid}{'' if r['phi'][:2] == (0.0, 1.0) else '_zoomed'}.npz"
        elif args.along == "richness":
            r["source"] = args.source or f"richness_{slug(mid)}.npz"
            name = f"mu_richness_{mid}.npz"
        else:
            r["source"] = args.source or ("joint_iML1515_zoomed.npz" if iml else "joint_ec_core.npz")
            name = f"mu_joint_{mid}{'_zoomed' if 'zoomed' in r['source'] else ''}.npz"
        r["n_reps"], r["seed"] = args.n_reps, args.seed        # None: from the source file
        src = paths.DATA_DIR / r["source"]
        if src.exists():
            d = np.load(src)
            if args.along == "complexity":
                n_src = len(d["nstar_fba"])
            elif args.along == "richness":
                n_src = len(d["nstar_f"])
            else:                          # B8 did not store n_reps; it used 20
                n_src = int(d["n_reps"]) if "n_reps" in d.files else 20
            if r["n_reps"] is None:
                r["n_reps"] = n_src
            if r["seed"] is None and args.along != "complexity":
                r["seed"] = int(d["seed"]) if "seed" in d.files else SEED[args.along]
            if args.along == "complexity" and r["n_reps"] > n_src:
                raise SystemExit(f"--n-reps {r['n_reps']} > {n_src} orders in {r['source']}")
        elif not args.dry_run:
            raise SystemExit(f"{r['source']} not found in {paths.DATA_DIR}")
    elif s == "random-ensemble":
        r["n_reps"] = args.n_reps or N_NETWORKS
        r["seed"] = SEED[s] if args.seed is None else args.seed
        r["models"] = ["textbook", "iML1515"] if mid == "both" else [mid]
        r["chunk"] = args.chunk
        name = f"random_ensemble_{r['n_reps']}.npz"
    elif s == "random-structure":
        r["seed"] = SEED[s] if args.seed is None else args.seed
        if args.layout:
            r.update(layout_seed=LAYOUT_SEED, layout_iterations=LAYOUT_ITERS,
                     biomass=not args.no_biomass)
            name = f"random_structure_{mid}.npz"
        else:
            r["n_reps"] = args.n_reps or N_NETWORKS
            n_src = args.n_sources if args.n_sources is not None else (200 if iml else 0)
            r.update(n_sources=n_src, path_seed=args.path_seed)
            name = f"random_structure_ensemble_{mid}.npz"
    r["out"] = paths.DATA_DIR / (args.out or name)
    return r


# ---------------------------------------------------------------- metadata, output
def command_line(argv):
    env = f"PERCFBA_DATA={shlex.quote(os.environ['PERCFBA_DATA'])} " if "PERCFBA_DATA" in os.environ else ""
    return env + "python -m percfba.run " + shlex.join(argv)


def stamps(argv, solver=None):
    import networkx as nx
    d = dict(command=command_line(argv), git_hash=paths.git_hash(),
             created=datetime.now(timezone.utc).isoformat(timespec="seconds"),
             python_version=platform.python_version(), numpy_version=np.__version__,
             networkx_version=nx.__version__)
    try:
        import cobra
        d["cobra_version"] = cobra.__version__
    except ImportError:
        pass
    if solver is not None:
        d["solver"] = solver
    return d


def compare(path, res):
    """Compare the keys `res` shares with the existing file. True if all match."""
    ref = np.load(path, allow_pickle=False)
    ok = True
    for key, val in res.items():
        if key not in ref.files:
            continue
        a, b = np.asarray(ref[key]), np.asarray(val)
        if a.dtype.kind in "fc" or b.dtype.kind in "fc":
            same = a.shape == b.shape and np.allclose(a, b, equal_nan=True)
        else:
            same = a.shape == b.shape and np.array_equal(a, b)
        log(f"  {key:16s} {'same' if same else 'DIFFERENT'}  existing {a.shape}, new {b.shape}")
        ok &= bool(same)
    return ok


def finish(args, r, res, meta):
    """--check: compare; else write r['out'] (npz, or json for essentiality). Returns exit code."""
    out = r["out"]
    if args.check:
        ok = compare(out, res)
        log(f"CHECK {'OK' if ok else 'FAILED'}: {out}")
        return 0 if ok else 1
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.suffix == ".json":
        with open(out, "w") as f:
            json.dump({**res, **meta}, f, indent=1)
    else:
        np.savez_compressed(out, **res, **meta)
    log(f"wrote {out}")
    return 0


def load_model(mid):
    from percfba import model as pm
    ns = pm.load(mid, log=log)
    m = ns.model
    solver = m.solver.interface.__name__
    log(f"{mid}: {len(ns.internal)} internal reactions, {len(ns.exchanges)} exchanges; solver "
        f"{solver}; complete-medium growth {m.slim_optimize():.3f} (notebook {MU_FULL_NB[mid]})")
    if "gurobi" not in solver:
        log("WARNING: not Gurobi; the cached files were made with Gurobi in the M3 env")
    return ns, solver


# ---------------------------------------------------------------- FBA sweeps
def mean_field_inputs(ns):
    """B2: empirical degree pmfs, f_supplied and k (no FBA)."""
    from percfba import meanfield as mf
    from percfba.model import model_to_graph

    d = mf.degree_pmfs(model_to_graph(ns.model), ns.model, ns.internal, ns.exchanges,
                       ns.objective_ids)
    if d["k"] != mf.K_PRECURSORS[ns.model_id]:
        log(f"WARNING: k = {d['k']}, K_PRECURSORS says {mf.K_PRECURSORS[ns.model_id]}")
    log(f"mean field: f_supplied {d['f_supplied']:.3f}, k {d['k']}")
    return d


def essentiality_counts(ns):
    from percfba.sweeps import essentiality
    ess = essentiality(ns)
    log(f"essential reactions: complete medium E = {ess['E_complete']}, minimal medium "
        f"E = {ess['E_minimal']}; essential exchanges (complete medium) E_m = {ess['E_m']}")
    return ess


def run_essentiality(r, ns):
    ess = essentiality_counts(ns)
    m = ns.model
    growth_complete = m.slim_optimize()
    with m:
        m.medium = ns.ref_medium
        growth_minimal = m.slim_optimize()
    log(f"growth: complete medium {growth_complete:.3f}, reference minimal medium {growth_minimal:.3f}")
    return dict(model=r["model"], growth_complete=growth_complete, growth_minimal=growth_minimal,
                n_internal=len(ns.internal), n_exchanges=len(ns.exchanges),
                reference_medium=dict(ns.ref_medium), **ess)


def run_complexity(r, ns):
    from percfba import meanfield as mf
    from percfba.sweeps import complexity_sweep, logistic_fit, p_grow

    ess = essentiality_counts(ns)
    d = mean_field_inputs(ns)
    N, phis = len(ns.internal), np.linspace(*r["phi"])
    orders, nstar_fba = complexity_sweep(ns, n_reps=r["n_reps"], seed=r["seed"], log=log)
    S_mf, phi_c_mf = mf.mean_field_curve(phis, d["f_supplied"], d["emp_sub_pmf"], d["emp_prod_pmf"])
    phi_star = nstar_fba / N
    log(f"FBA phi* mean {phi_star.mean():.3f} width {phi_star.std():.3f}; mean-field phi_c {phi_c_mf}")
    if phi_c_mf is not None:
        log(f"theory gap Delta = {phi_star.mean() - phi_c_mf:.3f}")
    try:
        log(f"logistic fit FBA (phi_c, scale): {logistic_fit(phis, p_grow(nstar_fba, N, phis))}")
    except (RuntimeError, TypeError, ValueError) as e:
        log(f"logistic fit failed: {e}")
    return dict(phis=phis, orders=orders, nstar_fba=nstar_fba, S_mf=S_mf, N=N, E=ess["E_complete"],
                n_reps=r["n_reps"], seed=r["seed"])


def run_richness(r, ns):
    from percfba import meanfield as mf
    from percfba.sweeps import richness_sweep

    ess = essentiality_counts(ns)
    d = mean_field_inputs(ns)
    M, fs = len(ns.exchanges), np.linspace(*r["f"])
    nstar_f = richness_sweep(ns, n_reps=r["n_reps"], seed=r["seed"], log=log)
    S_mf_f, _ = mf.mean_field_f_curve(fs * d["f_supplied"], 1.0, d["emp_sub_pmf"], d["emp_prod_pmf"])
    log(f"FBA f* mean {(nstar_f / M).mean():.3f} width {(nstar_f / M).std():.3f}; "
        f"mean-field f_c {mf.f_c(fs, S_mf_f)}")
    return dict(fs=fs, nstar_f=nstar_f, S_mf_f=S_mf_f, M=M, E_m=ess["E_m"],
                n_reps=r["n_reps"], seed=r["seed"])


def run_joint(r, ns):
    from percfba import meanfield as mf
    from percfba.sweeps import joint_sweep

    d = mean_field_inputs(ns)
    f_vals, phi_vals = np.linspace(*r["f"]), np.linspace(*r["phi"])
    viable = joint_sweep(ns, f_vals, phi_vals, n_reps=r["n_reps"], seed=r["seed"], log=log)
    mf_grid = mf.mean_field_grid(phi_vals, f_vals, d["f_supplied"], d["emp_sub_pmf"],
                                 d["emp_prod_pmf"], d["k"])
    log(f"viable: {(viable > 0).sum()} of {viable.size} grid points grow in some replicate")
    return dict(f_vals=f_vals, phi_vals=phi_vals, viable=viable, mf=mf_grid,
                n_reps=r["n_reps"], seed=r["seed"])


def run_mu(r, ns):
    from percfba import sweeps

    m, mid = ns.model, r["model"]
    mu_full = m.slim_optimize()
    N, M = len(ns.internal), len(ns.exchanges)
    d = np.load(paths.data(r["source"]))
    n_reps, seed = r["n_reps"], r["seed"]
    if r["along"] == "complexity":
        orders, nstar = d["orders"][:n_reps], d["nstar_fba"][:n_reps]
        if int(d["N"]) != N or orders.shape != (n_reps, N):
            raise SystemExit(f"{r['source']}: N {int(d['N'])} / orders {orders.shape} do not fit "
                             f"{mid} (N = {N}, n_reps {n_reps})")
        phis_mu = np.linspace(*r["phi"])
        log(f"{r['source']}: {n_reps} replicates, phi* = {(nstar / N).mean():.4f}")
        mu, mu_bar, mu_std, mu_n_nan = sweeps.mu_sweep(m, ns.internal, orders, nstar, N, phis_mu,
                                                       mu_full, log=log)
        n_viable = np.isfinite(mu).sum(axis=0)
        res = dict(phis_mu=phis_mu, mu=mu, mu_bar=mu_bar, mu_std=mu_std, mu_n_nan=mu_n_nan,
                   n_viable=n_viable, mu_full=mu_full, N=N, n_reps=n_reps, source=r["source"])
        rows, ok = zip(phis_mu, n_viable, mu_bar, mu_std), True
    elif r["along"] == "richness":
        if M != int(d["M"]):
            raise SystemExit(f"{r['source']}: M = {int(d['M'])}, model has {M} exchanges")
        fs = d["fs"]
        log(f"richness: {n_reps} reps, seed {seed}, {len(fs)} f values (from {r['source']})")
        mu = sweeps.mu_richness_sweep(m, ns.exchanges, sweeps.richness_orders(ns.exchanges, n_reps, seed),
                                      fs, mu_full, log=log)
        mu_bar, mu_std, n_viable = sweeps.mu_stats(mu)
        P_check, P_cached = n_viable / n_reps, sweeps.p_grow(d["nstar_f"], M, fs)
        ok = n_reps == len(d["nstar_f"]) and np.allclose(P_check, P_cached)
        res = dict(fs=fs, mu=mu, mu_bar=mu_bar, mu_std=mu_std, n_viable=n_viable, P_check=P_check,
                   P_cached=P_cached, mu_full=mu_full, M=M, n_reps=n_reps, seed=seed,
                   source=r["source"])
        rows = zip(fs, n_viable, mu_bar, mu_std)
    else:
        f_vals, phi_vals, viable_cached = d["f_vals"], d["phi_vals"], d["viable"]
        log(f"joint: {n_reps} reps, seed {seed}, grid {len(f_vals)} f x {len(phi_vals)} phi "
            f"(from {r['source']})")
        mu = sweeps.mu_joint_sweep(m, ns.internal, ns.exchanges,
                                   sweeps.joint_orders(N, ns.exchanges, n_reps, seed),
                                   f_vals, phi_vals, mu_full, log=log)
        mu_bar, mu_std, n_viable = sweeps.mu_stats(mu)
        viable_check = n_viable / n_reps
        ok = bool(np.allclose(viable_check, viable_cached))
        res = dict(f_vals=f_vals, phi_vals=phi_vals, mu=mu, mu_bar=mu_bar, mu_std=mu_std,
                   n_viable=n_viable, viable_check=viable_check, viable_cached=viable_cached,
                   mu_full=mu_full, N=N, M=M, n_reps=n_reps, seed=seed, source=r["source"])
        rows = []
    for g, nv, mb, ms in rows:
        if nv:
            log(f"  {g:.4f}  n_viable {nv:4d}  mu_bar {mb:.4f}  mu_std {ms:.4f}")
    log(("viable fraction matches " if ok else
         "WARNING: replayed orders differ from the source sweep: viable fraction differs from ")
        + r["source"])
    return res


def run_targeted(r, ns):
    from percfba.targeted import targeted_sweep

    N = len(ns.internal)
    metrics, nstar = targeted_sweep(ns, n_reps=r["n_reps"], seed=r["seed"], alpha=r["alpha"],
                                    pareto_shape=r["pareto_shape"], log=log)
    nb = (r["model"], r["n_reps"], r["seed"], r["alpha"], r["pareto_shape"]) == ("iML1515", 20, 42, 2.5, 2.0)
    for i, name in enumerate(metrics):
        ps = nstar[i] / N
        mean, sd = round(ps.mean(), 4), round(ps.std(), 4)       # np.std, ddof=0, as in C1
        note = ""
        if nb:
            note = "  notebook " + ("OK" if (mean, sd) == TARGETED_NB[name] else f"MISMATCH {TARGETED_NB[name]}")
        log(f"  {name:15s} mean phi* {mean:.4f} (std {sd:.4f}){note}")
    return dict(metrics=np.array(metrics), nstar=nstar, N=N, n_reps=r["n_reps"],
                alpha=r["alpha"], pareto_shape=r["pareto_shape"], seed=r["seed"])


# ---------------------------------------------------------------- random networks
def checkpoint_path(r):
    return r["out"].with_name(r["out"].stem + ".partial.json")


def _ckpt_settings(r):
    """What the records depend on; a checkpoint with other settings is never resumed."""
    return dict(seed=int(r["seed"]), n_reps=int(r["n_reps"]), models=list(r["models"]))


def _load_ckpt(path, settings):
    if not path.exists():
        return {}
    with open(path) as f:
        ck = json.load(f)
    if ck["settings"] != settings:
        raise SystemExit(f"{path} holds a run with other settings ({ck['settings']}, now "
                         f"{settings}); delete it to start over")
    log(f"checkpoint {path}: " + ", ".join(f"{k} {len(v)} seeds" for k, v in ck["records"].items()))
    return ck["records"]


def _save_ckpt(path, settings, records):
    """Write via a temporary file and os.replace, so a crash mid-write keeps the last checkpoint."""
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w") as f:
        json.dump({"settings": settings, "records": records}, f)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def run_random_ensemble(r):
    """Random nb cell 4 (classify_randomized_runs) for seeds seed..seed+n-1, per model.

    Seeds run in chunks of r["chunk"], each chunk in a fresh spawned child process
    (randomize.classify_chunk), and the records are checkpointed after every chunk."""
    import multiprocessing as mp
    from percfba import randomize as rz
    from percfba.network_stats import load_graph
    import cobra

    short = {"textbook": "core", "iML1515": "iml"}
    seeds = [int(s) for s in range(r["seed"], r["seed"] + r["n_reps"])]
    out_dir = r["out"].parent
    out_dir.mkdir(parents=True, exist_ok=True)
    ck, settings = checkpoint_path(r), _ckpt_settings(r)
    done = _load_ckpt(ck, settings)
    ctx = mp.get_context("spawn")      # a clean child: no Gurobi state copied from this process

    res = dict(seeds=np.array(seeds), categories=np.array(["grows", "fails Sv = 0 only", "fails missing path"]),
               source="percfba.run random-ensemble (classify_randomized_runs, Random nb cell 4)")
    for mid in r["models"]:
        name = short[mid]
        recs = done.setdefault(name, [])
        todo = seeds[len(recs):]
        if todo:
            G = load_graph(mid)
            log(f"{name}: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges; seeds "
                f"{todo[0]}..{todo[-1]}" + (f" (resuming; {len(recs)} in checkpoint)" if recs else "")
                + f"; {r['chunk']} per child process")
            prog = Progress(len(todo), f"[{name}] seeds", log)
            pool = ctx.Pool(processes=1, maxtasksperchild=1)
            try:
                for i in range(0, len(todo), r["chunk"]):
                    chunk = todo[i:i + r["chunk"]]
                    recs.extend(pool.apply(rz.classify_chunk, (mid, G, chunk)))
                    _save_ckpt(ck, settings, done)
                    prog.step(len(chunk))
                pool.close()
            except BaseException:
                pool.terminate()
                raise
            finally:
                pool.join()
            del G
        else:
            log(f"{name}: all {len(recs)} seeds in checkpoint")
        if [x["seed"] for x in recs] != seeds:
            raise SystemExit(f"{name}: checkpoint seeds do not match {seeds[0]}..{seeds[-1]}")
        cat = np.array([rz.OUTCOME_CATS.index(x["plain_cat"]) for x in recs], dtype=np.int8)
        res.update({f"{name}_cat": cat,
                    f"{name}_missing_sv0": np.array([x["missing_strict"] for x in recs], dtype=np.int16),
                    f"{name}_missing_paths": np.array([x["missing_paths_only"] for x in recs], dtype=np.int16),
                    f"{name}_mu_strict": np.array([x["mu_strict"] for x in recs]),
                    f"{name}_n_prec": int(recs[0]["n_prec"])})
        for i, c in enumerate(rz.OUTCOME_CATS):
            log(f"  {c:36s}: {int((cat == i).sum()):4d}/{len(cat)}")
    return res, cobra.Configuration().solver.__name__   # the module, e.g. optlang.gurobi_interface


def run_random_structure(r):
    """D3: graph statistics of the real network and of every randomized network (no FBA)."""
    from percfba import randomize as rz
    from percfba.network_stats import load_graph, structure_row

    mid = r["model"]
    G, protect = load_graph(mid), rz.PROTECT[mid]
    n_src = r["n_sources"] or None          # 0 = all sources (exact)
    seeds = np.arange(r["seed"], r["seed"] + r["n_reps"])
    log(f"{mid}: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges; protect {protect}; "
        f"path sources {'all' if n_src is None else n_src}; seeds {seeds[0]}..{seeds[-1]}")
    real = structure_row(G, protect, n_src, r["path_seed"])
    rows = []
    prog = Progress(len(seeds), "networks", log)
    for s in seeds:
        H = rz.randomize_graph(G, protect=protect, seed=int(s))
        rows.append(structure_row(H, protect, n_src, r["path_seed"] + 1 + int(s)))
        prog.step()
    res = dict(seeds=seeds, protect=np.array(protect), n_sources=r["n_sources"],
               path_seed=r["path_seed"],
               model_source="cobra bundled textbook" if mid == "textbook" else "BiGG")
    for k in real:
        res[f"real_{k}"] = real[k]
        res[f"rand_{k}"] = np.array([row[k] for row in rows])
    for k in ("pct_scc", "pct_source", "pct_wcc", "mean_path_length", "reach_pct", "stuck_mets"):
        v = res[f"rand_{k}"]
        log(f"  {k:18s} real {real[k]:9.3f}   randomized {v.mean():9.3f} +- {v.std(ddof=1) if len(v) > 1 else 0:.3f}")
    return res


def run_random_layout(r):
    """fig07 data: real vs one randomized network, layouts and per-node classes (Random nb cell 2)."""
    import cobra
    from percfba import randomize as rz
    from percfba.network_stats import load_graph

    mid = r["model"]
    G_real, protect = load_graph(mid), rz.PROTECT[mid]
    G_rand = rz.randomize_graph(G_real, protect=protect, seed=r["seed"])
    nodes = list(G_real.nodes)
    res, mismatches = {}, []
    for name, G in (("real", G_real), ("rand", G_rand)):
        log(f"layout and structure: {name}")
        pos = rz.distributed_spring_layout(G, seed=r["layout_seed"], iterations=r["layout_iterations"])
        d = rz.figure_data(G, pos, nodes, protect=protect, biomass=r["biomass"])
        if mid == "iML1515" and r["seed"] == 0:
            e = LAYOUT_NB[name]
            got = {k: round(d[f"pct_{k}"], 1) for k in rz.FIG_ZONES}
            got.update(reach_pct=round(d["reach_pct"], 1), stuck=int(d["stuck_mets"]))
            if r["biomass"]:
                got.update(made=int(d["bio_made"].sum()), growth=round(float(d["growth"]), 1),
                           missing=sorted(d["missing_ids"]))
            for k, v in got.items():
                log(f"  {name} {k:10s} {v}" + ("" if v == e[k] else f"   <-- old figure: {e[k]}"))
                if v != e[k]:
                    mismatches.append(f"{name}.{k}")
        res.update({f"{name}_{k}": np.asarray(v) for k, v in d.items()})
    if mismatches:
        log(f"differs from the old figure: {', '.join(mismatches)}")
    res.update(nodes=np.array(nodes),
               is_reaction=np.array([G_real.nodes[n]["bipartite"] == 1 for n in nodes]),
               rand_seed=r["seed"], layout_seed=r["layout_seed"],
               layout_iterations=r["layout_iterations"], biomass_check=r["biomass"],
               model_source="cobra bundled textbook" if mid == "textbook" else "BiGG")
    return res, cobra.Configuration().solver.__name__   # the module, e.g. optlang.gurobi_interface


# ---------------------------------------------------------------- main
def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    args = parse_args(argv)
    r = resolve(args)
    out = r["out"]
    log("settings: " + ", ".join(f"{k}={v}" for k, v in r.items() if k != "out"))
    log(f"output: {out}{' (check only, nothing written)' if args.check else ''}")
    if args.check and not out.exists():
        raise SystemExit(f"--check: {out} does not exist")
    if not args.check and out.exists() and not args.force:
        raise SystemExit(f"{out} exists; pass --force to overwrite (or --check to compare)")
    if args.dry_run:
        return 0

    s, solver = r["sweep"], None
    if s == "random-structure" and "layout_seed" not in r:
        res = run_random_structure(r)
    elif s == "random-structure":
        res, solver = run_random_layout(r)
    elif s == "random-ensemble":
        res, solver = run_random_ensemble(r)
    else:
        ns, solver = load_model(r["model"])
        res = {"essentiality": run_essentiality, "complexity": run_complexity,
               "richness": run_richness, "joint": run_joint, "mu": run_mu,
               "targeted": run_targeted}[s](r, ns)
    rc = finish(args, r, res, stamps(argv, solver))
    if s == "random-ensemble" and rc == 0:
        checkpoint_path(r).unlink(missing_ok=True)
        log(f"removed checkpoint {checkpoint_path(r)}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
