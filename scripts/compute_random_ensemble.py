"""Recompute the 1,000-network randomized ensemble -> random_ensemble_1000.npz (fig06).

The cached data/random_ensemble_1000.npz came from a sweep that was run once, outside the
repo; its per-seed results survive only as the lists in data/random_ensemble_1000_lists.json
(read by scripts/extract_random_ensemble.py). This script is the code to redo that sweep:
MOCS1_Project_Random_Network_Comparisons.ipynb cell 4 (classify_randomized_runs, now in
percfba.randomize) with n_runs = 1000, i.e. seeds 0..999, for both models.

  E. coli core  model_to_graph(cobra textbook), protect=("ATPM",)
  iML1515       model_to_graph(SysBioChalmers/ecModels iML1515.xml), protect=PROTECT_IML

Per seed: degree-preserving rewiring (randomize_graph, seed = run index), then FBA with all
EX_ exchanges open: strict growth (Sv = 0), and, if it fails, one sink LP per biomass
precursor; then growth with the metabolite balances relaxed (Sv >= 0: metabolites may accumulate, "ignoring waste"),
and, if that fails too, the sink LPs again. Categories (OUTCOME_CATS order):
0 grows, 1 fails Sv = 0 only (waste buildup), 2 fails missing path (unreachable).

Keys written: the same as extract_random_ensemble.py (seeds, categories, {iml,core}_cat,
_missing_sv0, _missing_paths, _n_prec, source), plus {iml,core}_mu_strict and version stamps.
The notebook never ran the core ensemble at n = 1000; it hard-coded all core runs as growing.
Here the core ensemble is computed, so core_* holds real results.

No exact-match guarantee: the original run's solver and package versions were not recorded,
so a rerun may differ in a few seeds. --check reports the agreement with the cached file.

Safety: an existing output file is never overwritten without --force. --check computes the
ensemble and compares it with the existing file instead of writing anything.

Cost: each iML1515 seed is a full rewiring (~10 swaps per edge) plus up to ~135 LPs, so
1,000 seeds take hours; the core ensemble takes minutes. Run it in a fresh M3 process
(Gurobi, cobra 0.29.1), as for the other compute scripts:

    env -i HOME=$HOME LANG=C.UTF-8 PATH=/home/rseag/anaconda3/envs/M3/bin:/usr/bin:/bin \\
        GUROBI_HOME=... LD_LIBRARY_PATH=... \\
        /home/rseag/anaconda3/envs/M3/bin/python -I -u scripts/compute_random_ensemble.py --check \\
        > scripts/compute_random_ensemble.log 2>&1

    ... compute_random_ensemble.py --n-runs 5 --out random_ensemble_5.npz   # quick run (cell 4's N_RUNS_LIVE)
    ... compute_random_ensemble.py --models iml --check                      # iML1515 only
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from percfba import paths, randomize as rz  # noqa: E402

DEFAULT_OUT = "random_ensemble_1000.npz"
N_RUNS = 1000
# Short names in the cached npz, in OUTCOME_CATS order (see extract_random_ensemble.py).
CATEGORIES = ["grows", "fails Sv = 0 only", "fails missing path"]
PROTECT = {"core": ("ATPM",), "iml": rz.PROTECT_IML}

T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:8.1f}s] {msg}", flush=True)


def load_graph(name):
    import cobra
    model = cobra.io.load_model("textbook") if name == "core" else rz.load_iml()
    return rz.model_to_graph(model), model.solver.interface.__name__


def to_arrays(records):
    return dict(
        cat=np.array([rz.OUTCOME_CATS.index(r["plain_cat"]) for r in records], dtype=np.int8),
        missing_sv0=np.array([r["missing_strict"] for r in records], dtype=np.int16),
        missing_paths=np.array([r["missing_paths_only"] for r in records], dtype=np.int16),
        mu_strict=np.array([r["mu_strict"] for r in records]),
        n_prec=int(records[0]["n_prec"]),
    )


def summary(name, a):
    """The text part of the notebook's plot_failure_summary."""
    n = len(a["cat"])
    log(f"=== {name} (n={n}) ===")
    for i, c in enumerate(rz.OUTCOME_CATS):
        cnt = int((a["cat"] == i).sum())
        log(f"  {c:36s}: {cnt:4d}/{n} ({100 * cnt / n:.1f}%)")
    fail = a["cat"] > 0
    if fail.any():
        log(f"  Among non-growing runs ({fail.sum()}): mean missing strict "
            f"{a['missing_sv0'][fail].mean():.2f}, ignoring waste "
            f"{a['missing_paths'][fail].mean():.2f} / {a['n_prec']}")


def compare(name, a, cached):
    """Per-seed agreement with the cached file."""
    ok = True
    for k in ("cat", "missing_sv0", "missing_paths"):
        old = cached[f"{name}_{k}"][: len(a[k])]
        same = int((old == a[k]).sum())
        log(f"  check {name}_{k}: {same}/{len(old)} seeds agree")
        ok &= same == len(old)
    return ok


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--models", choices=["both", "core", "iml"], default="both")
    ap.add_argument("--n-runs", type=int, default=N_RUNS, help="seeds 0..n-1 (default 1000)")
    ap.add_argument("--out", default=DEFAULT_OUT, help="file name in data/")
    ap.add_argument("--force", action="store_true", help="overwrite an existing output file")
    ap.add_argument("--check", action="store_true",
                    help="compare with the existing file instead of writing")
    args = ap.parse_args(argv)

    out = ROOT / "data" / args.out
    if args.check and args.force:
        sys.exit("--check and --force exclude each other")
    if args.check and not out.exists():
        sys.exit(f"--check: {out} does not exist")
    if not args.check and out.exists() and not args.force:
        sys.exit(f"{out} exists; pass --force to overwrite (or --check to compare)")
    if not args.check and args.models != "both":
        sys.exit("writing needs --models both (the file holds both ensembles); use --check")

    import cobra
    import networkx as nx

    names = ["core", "iml"] if args.models == "both" else [args.models]
    res, solver = {}, {}
    for name in names:
        G, solver[name] = load_graph(name)
        log(f"{name}: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges; "
            f"solver {solver[name]}; {args.n_runs} seeds")
        recs = rz.classify_randomized_runs(G, protect=PROTECT[name], n_runs=args.n_runs,
                                           label=name, log=log)
        res[name] = to_arrays(recs)
        summary(name, res[name])

    if args.check:
        cached = np.load(paths.data(args.out))
        ok = all(compare(name, res[name], cached) for name in names)
        log("check: all seeds agree" if ok else "check: differences (see above)")
        return

    keys = {f"{name}_{k}": v for name in names for k, v in res[name].items()}
    np.savez_compressed(
        out, seeds=np.arange(args.n_runs), categories=np.array(CATEGORIES), **keys,
        source="scripts/compute_random_ensemble.py (classify_randomized_runs, nb cell 4)",
        cobra_version=cobra.__version__, numpy_version=np.__version__,
        networkx_version=nx.__version__, solver=solver["iml"],
    )
    log(f"wrote {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
