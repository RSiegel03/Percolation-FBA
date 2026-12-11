"""FBA sweeps B3/B4/B7/B8 (essentiality, complexity, richness, joint) for one model.

Copied from MOCS1_Project_Percolation_Sims_{ECcore,iML}.ipynb. The FBA loops are
percfba.sweeps.{essentiality, complexity_sweep, richness_sweep, joint_sweep}; this script adds
the mean-field curves, the printouts and np.savez with the notebooks' keys and file names:

    sweep         cell  file in data/                                keys
    essentiality  B3    (none: prints E_complete, E_minimal, E_m)
    complexity    B4    complexity_<model>.npz                        phis, orders, nstar_fba, S_mf, N, E
    richness      B7    richness_<slug>.npz                           fs, nstar_f, S_mf_f, M, E_m
    joint         B8    joint_<slug>.npz, joint_<slug>_zoomed.npz     f_vals, phi_vals, viable, mf

<slug> is "ec_core" for textbook (the notebooks' inconsistent name) and the model id otherwise.
Every file also gets n_reps, seed, cobra/numpy versions and the solver. The joint file name
gets "_zoomed" when the grid differs from the notebook's (f in [0, 1] x 25; phi in [0, 1] x 25
for textbook, x 50 for iML1515). data/joint_iML1515_zoomed.npz had no notebook cell; its grid
was f = linspace(0.6, 1, 25), phi = linspace(0.95, 1, 50) (seed and n_reps not recorded).

Defaults reproduce the cached files: seeds 1 (B4), 2 (B7), 3 (B8); n_reps 100 (B4), 100 (B7;
20 for iML1515, as in data/richness_iML1515.npz) and 20 (B8).

Safety: an existing output file is never overwritten without --force. --check computes the
sweep and compares it with the existing file instead of writing anything.

Run times (Gurobi): textbook takes seconds to minutes; iML1515 complexity and joint take
hours. Run it in a fresh M3 process (Gurobi, cobra 0.29.1, as the notebooks; anaconda base
has only GLPK). Fill in GUROBI_HOME / LD_LIBRARY_PATH as for scripts/compute_mu.py:

    env -i HOME=$HOME LANG=C.UTF-8 PATH=/home/rseag/anaconda3/envs/M3/bin:/usr/bin:/bin \\
        GUROBI_HOME=... LD_LIBRARY_PATH=... \\
        /home/rseag/anaconda3/envs/M3/bin/python -I -u scripts/compute_sweeps.py textbook complexity \\
        > scripts/compute_sweeps_textbook_complexity.log 2>&1

    ... compute_sweeps.py textbook richness --check           # recompute, compare with data/, write nothing
    ... compute_sweeps.py iML1515 joint --f-min 0.6 --phi-min 0.95    # zoomed grid -> joint_iML1515_zoomed.npz
    ... compute_sweeps.py iML1515 complexity --n-reps 200 --out complexity_iML1515_200.npz --force
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))   # needed under `python -I`

import numpy as np  # noqa: E402

SWEEPS = ("essentiality", "complexity", "richness", "joint")
SEED = {"complexity": 1, "richness": 2, "joint": 3}
N_REPS = {("complexity", "textbook"): 100, ("complexity", "iML1515"): 100,
          ("richness", "textbook"): 100, ("richness", "iML1515"): 20,
          ("joint", "textbook"): 20, ("joint", "iML1515"): 20}
N_PHI_JOINT = {"textbook": 25, "iML1515": 50}
N_F_JOINT = 25
GRID = np.linspace(0, 1, 101)          # B4's phis and B7's fs
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:8.1f}s] {msg}", flush=True)


def slug(model_id):
    return "ec_core" if model_id == "textbook" else model_id


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("model", choices=["textbook", "iML1515"])
    ap.add_argument("sweep", choices=SWEEPS)
    ap.add_argument("--n-reps", type=int, help="replicates (default: as the cached file)")
    ap.add_argument("--seed", type=int, help="RNG seed (default: the notebook's)")
    g = ap.add_argument_group("joint grid")
    g.add_argument("--f-min", type=float, default=0.0)
    g.add_argument("--f-max", type=float, default=1.0)
    g.add_argument("--n-f", type=int, default=N_F_JOINT)
    g.add_argument("--phi-min", type=float, default=0.0)
    g.add_argument("--phi-max", type=float, default=1.0)
    g.add_argument("--n-phi", type=int, help="default 25 (textbook) or 50 (iML1515)")
    ap.add_argument("--out", help="file name in data/ (default: the notebook's name)")
    ap.add_argument("--force", action="store_true", help="overwrite an existing output file")
    ap.add_argument("--check", action="store_true",
                    help="compare with the existing data/ file; write nothing")
    return ap.parse_args(argv)


def joint_grid(args):
    n_phi = args.n_phi or N_PHI_JOINT[args.model]
    grid = (args.f_min, args.f_max, args.n_f, args.phi_min, args.phi_max, n_phi)
    default = grid == (0.0, 1.0, N_F_JOINT, 0.0, 1.0, N_PHI_JOINT[args.model])
    return np.linspace(*grid[:3]), np.linspace(*grid[3:]), default


def out_name(args):
    if args.out:
        return args.out
    if args.sweep == "complexity":
        return f"complexity_{args.model}.npz"
    if args.sweep == "richness":
        return f"richness_{slug(args.model)}.npz"
    _, _, default = joint_grid(args)
    return f"joint_{slug(args.model)}{'' if default else '_zoomed'}.npz"


def compare(path, res):
    """Compare the notebook keys of `res` with the cached file. Returns True if all match."""
    ref = np.load(path)
    ok = True
    for key, val in res.items():
        if key not in ref.files:
            continue
        a, b = np.asarray(ref[key]), np.asarray(val)
        same = a.shape == b.shape and (np.array_equal(a, b) if a.dtype.kind in "iu"
                                       else np.allclose(a, b, equal_nan=True))
        log(f"  {key:10s} {'same' if same else 'DIFFERENT'}  cached {a.shape}, new {b.shape}")
        ok &= bool(same)
    return ok


def mean_field_inputs(ns):
    """B2: empirical degree pmfs, f_supplied and k (no FBA)."""
    from percfba import meanfield as mf
    from percfba import model as pm

    G = pm.model_to_graph(ns.model)
    d = mf.degree_pmfs(G, ns.model, ns.internal, ns.exchanges, ns.objective_ids)
    if d["k"] != mf.K_PRECURSORS[ns.model_id]:
        log(f"WARNING: k = {d['k']}, K_PRECURSORS says {mf.K_PRECURSORS[ns.model_id]}")
    log(f"mean field: f_supplied {d['f_supplied']:.3f}, k {d['k']}")
    return d


def run_complexity(ns, ess, d, n_reps, seed):
    from percfba import meanfield as mf
    from percfba.sweeps import complexity_sweep, logistic_fit, p_grow

    N = len(ns.internal)
    phis = GRID
    orders, nstar_fba = complexity_sweep(ns, n_reps=n_reps, seed=seed, log=log)
    P_fba = p_grow(nstar_fba, N, phis)
    phi_star_fba = nstar_fba / N
    S_mf, phi_c_mf = mf.mean_field_curve(phis, d["f_supplied"], d["emp_sub_pmf"], d["emp_prod_pmf"])
    log(f"FBA phi* mean {phi_star_fba.mean():.3f}  width {phi_star_fba.std():.3f}")
    log(f"mean-field phi_c {phi_c_mf}")
    if phi_c_mf is not None:
        log(f"theory gap Delta = phi_c(FBA) - phi_c(theory) = {phi_star_fba.mean() - phi_c_mf:.3f}")
    try:
        log(f"logistic fit FBA (phi_c, scale): {logistic_fit(phis, P_fba)}")
    except RuntimeError as e:
        log(f"logistic fit failed: {e}")
    return dict(phis=phis, orders=orders, nstar_fba=nstar_fba, S_mf=S_mf, N=N, E=ess["E_complete"])


def run_richness(ns, ess, d, n_reps, seed):
    from percfba import meanfield as mf
    from percfba.sweeps import richness_sweep

    M = len(ns.exchanges)
    fs = GRID
    nstar_f = richness_sweep(ns, n_reps=n_reps, seed=seed, log=log)
    # mean-field at phi = 1, with supplied fraction f * f_supplied
    S_mf_f, _ = mf.mean_field_f_curve(fs * d["f_supplied"], 1.0, d["emp_sub_pmf"], d["emp_prod_pmf"])
    f_c_mf = mf.f_c(fs, S_mf_f)
    log(f"FBA f* mean {(nstar_f / M).mean():.3f} width {(nstar_f / M).std():.3f}; "
        f"mean-field f_c {f_c_mf}")
    return dict(fs=fs, nstar_f=nstar_f, S_mf_f=S_mf_f, M=M, E_m=ess["E_m"])


def run_joint(ns, d, n_reps, seed, f_vals, phi_vals):
    from percfba import meanfield as mf
    from percfba.sweeps import joint_sweep

    viable = joint_sweep(ns, f_vals, phi_vals, n_reps=n_reps, seed=seed, log=log)
    mf_grid = mf.mean_field_grid(phi_vals, f_vals, d["f_supplied"],
                                 d["emp_sub_pmf"], d["emp_prod_pmf"], d["k"])
    log(f"viable: {(viable > 0).sum()} of {viable.size} grid points grow in some replicate")
    return dict(f_vals=f_vals, phi_vals=phi_vals, viable=viable, mf=mf_grid)


def main(argv=None):
    args = parse_args(argv)
    mid, sweep = args.model, args.sweep
    if args.check and args.force:
        sys.exit("--check and --force exclude each other")

    out = None
    if sweep != "essentiality":
        out = ROOT / "data" / out_name(args)
        if args.check:
            if not out.exists():
                sys.exit(f"--check: {out} does not exist")
        elif out.exists() and not args.force:
            sys.exit(f"{out} exists; pass --force to overwrite (or --check to compare)")
        n_reps = args.n_reps or N_REPS[(sweep, mid)]
        seed = SEED[sweep] if args.seed is None else args.seed
        log(f"{sweep} sweep, {mid}: n_reps {n_reps}, seed {seed} -> "
            f"{'check against ' if args.check else ''}{out.relative_to(ROOT)}")

    from percfba import model as pm
    from percfba.sweeps import essentiality
    import cobra

    ns = pm.load(mid, log=log)
    m = ns.model
    solver = m.solver.interface.__name__
    log(f"{mid}: {len(ns.internal)} internal reactions, {len(ns.exchanges)} exchanges; "
        f"solver {solver}; complete-medium growth {m.slim_optimize():.3f}")
    if "gurobi" not in solver:
        log("WARNING: not Gurobi; the cached files were made with Gurobi in the M3 env")

    ess = None
    if sweep in ("essentiality", "complexity", "richness"):
        ess = essentiality(ns)
        log(f"essential reactions: complete medium E = {ess['E_complete']}")
        log(f"essential reactions: minimal medium  E = {ess['E_minimal']}")
        log(f"essential nutrients/exchanges (complete medium) E_m = {ess['E_m']}")
    if sweep == "essentiality":
        return 0

    d = mean_field_inputs(ns)
    if sweep == "complexity":
        res = run_complexity(ns, ess, d, n_reps, seed)
    elif sweep == "richness":
        res = run_richness(ns, ess, d, n_reps, seed)
    else:
        f_vals, phi_vals, _ = joint_grid(args)
        log(f"grid: f linspace({f_vals[0]}, {f_vals[-1]}, {len(f_vals)}), "
            f"phi linspace({phi_vals[0]}, {phi_vals[-1]}, {len(phi_vals)})")
        res = run_joint(ns, d, n_reps, seed, f_vals, phi_vals)

    if args.check:
        ok = compare(out, res)
        log(f"CHECK {'OK' if ok else 'FAILED'}: {out.name}")
        return 0 if ok else 1

    np.savez(out, **res, n_reps=n_reps, seed=seed, cobra_version=cobra.__version__,
             numpy_version=np.__version__, solver=solver)
    log(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
