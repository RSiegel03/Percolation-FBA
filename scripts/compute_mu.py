"""Conditional growth rate mu-bar(phi) (notebook cell B5) for any model, on a chosen phi grid.

B5 does not redo the B4 complexity sweep. It reuses B4's random reaction orders and
per-replicate thresholds n*_i, cached in data/complexity_<model>.npz, and runs one FBA solve
per viable (replicate, phi) point:
    mu[i, j] = growth(order_i[:n] kept, n = int(phi_j * N)) / mu_full   if n >= n*_i, else NaN
    mu_bar   = nanmean over replicates   (the mean over viable replicates only)

The notebook used phis_mu = linspace(0, 1, 51). That leaves iML1515 (phi* ~ 0.99) with
only 3 viable points, so --phi-min/--phi-max/--n-phi zoom the grid.

Output keys: phis_mu, mu_bar (as B5; fig03 reads these two), plus mu (per replicate),
n_viable (per phi), mu_full, N, n_reps, source, and version stamps.
Default file: data/mu_<model>.npz on the notebook grid, data/mu_<model>_zoomed.npz otherwise.
The script refuses to overwrite an existing file unless --force is given.

Run it in a fresh M3 process (Gurobi, cobra 0.29.1, as the notebooks; anaconda base has only GLPK):

    env -i HOME=$HOME LANG=C.UTF-8 PATH=/home/rseag/anaconda3/envs/M3/bin:/usr/bin:/bin \\
        GUROBI_HOME=... LD_LIBRARY_PATH=... \\
        /home/rseag/anaconda3/envs/M3/bin/python -I -u scripts/compute_mu.py textbook \\
        > scripts/compute_mu_textbook.log 2>&1

    ... compute_mu.py iML1515                                          # default grid (0..1); the old notebook mu_iML1515.npz was dropped, so no check
    ... compute_mu.py iML1515 --phi-min 0.95 --phi-max 1 --n-phi 51    # zoomed, writes mu_iML1515_zoomed.npz

--sweep richness / joint: mu along the richness sweep (B7) or on the joint (f, phi) grid
(B8). Neither cell stored its random orders, so they are replayed from the seeds
(percfba.sweeps.richness_orders / joint_orders); the script then checks that the viable
fraction it finds matches the cached P_grow (richness: p_grow(nstar_f) on fs; joint: viable).
    richness: reads data/richness_<slug>.npz (fs, n_reps = len(nstar_f), seed 2)
              writes data/mu_richness_<model>.npz: fs, mu (n_reps, n_f), mu_bar, mu_std,
              n_viable, P_check, P_cached, mu_full, M, n_reps, seed, source, versions
    joint:    reads --source (default joint_ec_core.npz / joint_iML1515_zoomed.npz) for the
              grid; n_reps 20, seed 3 (B8's defaults; not recorded for the zoomed iML file,
              so the check there may fail: the mu data is then from fresh draws)
              writes data/mu_joint_<model>[_zoomed].npz: f_vals, phi_vals, mu (n_reps, n_f,
              n_phi), mu_bar, mu_std, n_viable, viable_check, viable_cached, mu_full, N, M, ...
    ... compute_mu.py textbook --sweep richness
    ... compute_mu.py iML1515 --sweep joint                            # hours (25 x 50 grid)

Model setup is percfba.model.load() (cell B0: complete medium, feasibility 1e-9).
The sweep is percfba.sweeps.mu_sweep (cell B5).
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))   # needed under `python -I`

import numpy as np  # noqa: E402

from percfba import paths  # noqa: E402

DEFAULT_GRID = (0.0, 1.0, 51)                          # B5's phis_mu
MU_FULL_NB = {"textbook": 1.264, "iML1515": 20.727}    # (complete reference medium)
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:8.1f}s] {msg}", flush=True)


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("model", choices=["textbook", "iML1515"])
    ap.add_argument("--sweep", choices=["complexity", "richness", "joint"], default="complexity")
    ap.add_argument("--source", help="joint only: cached B8 file in data/ that gives the grid")
    ap.add_argument("--n-reps", type=int, help="richness/joint only (default: as the cached sweep)")
    ap.add_argument("--seed", type=int, help="richness/joint only (default: 2 / 3, the notebook's)")
    ap.add_argument("--phi-min", type=float, default=DEFAULT_GRID[0])
    ap.add_argument("--phi-max", type=float, default=DEFAULT_GRID[1])
    ap.add_argument("--n-phi", type=int, default=DEFAULT_GRID[2])
    ap.add_argument("--out", help="file name in data/ (default mu_<model>.npz, or "
                                  "mu_<model>_zoomed.npz for a non-default grid)")
    ap.add_argument("--force", action="store_true", help="overwrite an existing output file")
    return ap.parse_args(argv)


def _versions(m):
    import cobra
    return dict(cobra_version=cobra.__version__, numpy_version=np.__version__,
                solver=m.solver.interface.__name__)


def main_other(args):
    """--sweep richness / joint (see the module docstring)."""
    from percfba import model as pmodel
    from percfba import sweeps

    mid, slug = args.model, ("ec_core" if args.model == "textbook" else args.model)
    if args.sweep == "richness":
        src = f"richness_{slug}.npz"
        out = ROOT / "data" / (args.out or f"mu_richness_{mid}.npz")
    else:
        src = args.source or ("joint_ec_core.npz" if mid == "textbook" else "joint_iML1515_zoomed.npz")
        out = ROOT / "data" / (args.out or f"mu_joint_{mid}{'_zoomed' if 'zoomed' in src else ''}.npz")
    if out.exists() and not args.force:
        sys.exit(f"{out} exists; pass --force to overwrite")
    d = np.load(paths.data(src))

    ns = pmodel.load(mid, log=log)
    m = ns.model
    mu_full = m.slim_optimize()
    log(f"{mid}: {len(ns.internal)} internal, {len(ns.exchanges)} exchanges; solver "
        f"{m.solver.interface.__name__}; complete-medium growth {mu_full:.3f} (nb: {MU_FULL_NB[mid]})")
    N, M = len(ns.internal), len(ns.exchanges)

    if args.sweep == "richness":
        assert M == int(d["M"]), (M, int(d["M"]))
        fs, nstar_f = d["fs"], d["nstar_f"]
        n_reps = args.n_reps or len(nstar_f)
        seed = 2 if args.seed is None else args.seed
        log(f"richness: {n_reps} reps, seed {seed}, {len(fs)} f values (from {src})")
        mu = sweeps.mu_richness_sweep(m, ns.exchanges, sweeps.richness_orders(ns.exchanges, n_reps, seed),
                                      fs, mu_full, log=log)
        mu_bar, mu_std, n_viable = sweeps.mu_stats(mu)
        P_check, P_cached = n_viable / n_reps, sweeps.p_grow(nstar_f, M, fs)
        ok = n_reps == len(nstar_f) and np.allclose(P_check, P_cached)
        np.savez(out, fs=fs, mu=mu, mu_bar=mu_bar, mu_std=mu_std, n_viable=n_viable,
                 P_check=P_check, P_cached=P_cached, mu_full=mu_full, M=M, n_reps=n_reps,
                 seed=seed, source=src, **_versions(m))
        rows = zip(fs, n_viable, mu_bar, mu_std)
    else:
        f_vals, phi_vals, viable_cached = d["f_vals"], d["phi_vals"], d["viable"]
        n_reps = args.n_reps or 20
        seed = 3 if args.seed is None else args.seed
        log(f"joint: {n_reps} reps, seed {seed}, grid {len(f_vals)} f x {len(phi_vals)} phi (from {src})")
        mu = sweeps.mu_joint_sweep(m, ns.internal, ns.exchanges,
                                   sweeps.joint_orders(N, ns.exchanges, n_reps, seed),
                                   f_vals, phi_vals, mu_full, log=log)
        mu_bar, mu_std, n_viable = sweeps.mu_stats(mu)
        viable_check = n_viable / n_reps
        ok = np.allclose(viable_check, viable_cached)
        np.savez(out, f_vals=f_vals, phi_vals=phi_vals, mu=mu, mu_bar=mu_bar, mu_std=mu_std,
                 n_viable=n_viable, viable_check=viable_check, viable_cached=viable_cached,
                 mu_full=mu_full, N=N, M=M, n_reps=n_reps, seed=seed, source=src, **_versions(m))
        rows = []
    log(f"wrote {out}")
    for g, nv, mb, ms in rows:
        if nv:
            log(f"  f {g:.3f}  n_viable {nv:4d}  mu_bar {mb:.4f}  mu_std {ms:.4f}")
    log(("CHECK OK: viable fraction matches " if ok else
         "CHECK FAILED (replayed orders differ from the cached sweep): viable fraction differs from ")
        + f"data/{src}")
    return 0 if ok else 1


def main(argv=None):
    args = parse_args(argv)
    if args.sweep != "complexity":
        return main_other(args)
    mid = args.model
    grid = (args.phi_min, args.phi_max, args.n_phi)
    default_grid = grid == DEFAULT_GRID
    name = args.out if args.out else (f"mu_{mid}.npz" if default_grid else f"mu_{mid}_zoomed.npz")
    out = ROOT / "data" / name

    # Reference for the check: the existing default-grid file, read before anything is written.
    ref = None
    ref_path = ROOT / "data" / f"mu_{mid}.npz"
    if default_grid and ref_path.exists():
        r = np.load(ref_path)
        ref = (r["phis_mu"].copy(), r["mu_bar"].copy())

    if out.exists() and not args.force:
        if ref is not None and out == ref_path:
            log(f"{out.name} exists: computing for the check only, not overwriting (use --force)")
            out = None
        else:
            sys.exit(f"{out} exists; pass --force to overwrite")

    from percfba import model as pmodel
    from percfba.sweeps import mu_sweep
    import cobra

    ns = pmodel.load(mid, log=log)
    m = ns.model
    mu_full = m.slim_optimize()
    log(f"{mid}: {len(ns.internal)} internal reactions, {len(ns.exchanges)} exchanges; "
        f"solver {m.solver.interface.__name__}; complete-medium growth {mu_full:.3f} "
        f"(nb: {MU_FULL_NB[mid]})")

    d = np.load(paths.data(f"complexity_{mid}.npz"))
    orders, nstar, N = d["orders"], d["nstar_fba"], int(d["N"])
    assert N == len(ns.internal), (N, len(ns.internal))
    assert orders.shape == (len(nstar), N), orders.shape
    log(f"cached B4: {len(nstar)} replicates, phi* = {(nstar / N).mean():.4f} "
        f"(min {nstar.min() / N:.4f}, max {nstar.max() / N:.4f})")

    phis_mu = np.linspace(*grid)
    log(f"phi grid: linspace({grid[0]}, {grid[1]}, {grid[2]})")
    mu, mu_bar, mu_std, mu_n_nan = mu_sweep(m, ns.internal, orders, nstar, N, phis_mu, mu_full, log=log)
    n_viable = np.isfinite(mu).sum(axis=0)
    print(out)
    if out is not None:
        np.savez(out, phis_mu=phis_mu, mu_bar=mu_bar, mu=mu, n_viable=n_viable, mu_std=mu_std, mu_n_nan=mu_n_nan,
                 mu_full=mu_full, N=N, n_reps=len(nstar), source=f"complexity_{mid}.npz",
                 cobra_version=cobra.__version__, numpy_version=np.__version__,
                 solver=m.solver.interface.__name__)
        log(f"wrote {out}")

    log("  phi      n_viable  mu_bar  mu_std  mu_n_nan")
    for p, nv, mb, ms, mn in zip(phis_mu, n_viable, mu_bar, mu_std, mu_n_nan):
        if nv:
            log(f"  {p:.4f}  {nv:4d}      {mb:.4f}  {ms:.4f}  {mn:4d}")

    if ref is None:
        return 0
    ok = np.array_equal(ref[0], phis_mu) and np.allclose(ref[1], mu_bar, equal_nan=True)
    log("CHECK OK: mu_bar matches data/" + ref_path.name if ok
        else "CHECK FAILED: mu_bar differs from data/" + ref_path.name)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
