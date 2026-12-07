"""Extract the 1,000-run random-ensemble results into random_ensemble_1000.npz.

The degree-preserving randomization sweep (seeds 0..999) was run once, and its
per-seed results were typed into MOCS1_Project_Random_Network_Comparisons.ipynb,
cell 6, as Python lists. This script parses those lists out of the notebook JSON
(read-only; nothing is executed, no FBA) and saves them as arrays.

Keys written:
  iml_cat            int8[1000]  0 grows, 1 fails Sv = 0 only (waste buildup),
                                 2 fails missing path (unreachable)
  iml_missing_sv0    int16[1000] biomass precursors not producible, strict Sv = 0
  iml_missing_paths  int16[1000] same, with metabolite drains open (paths only)
  iml_n_prec, core_n_prec        66, 16 (biomass precursors tested)
  core_cat, core_missing_sv0, core_missing_paths
                                 all zeros: every randomized core network grew
                                 (cell 6 hard-codes this)
  seeds              int[1000]   0..999
  categories         str[3]      category names, in index order
"""
from __future__ import annotations

import ast
import json
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
NB = ROOT / "MOCS1_Project_Random_Network_Comparisons.ipynb"
OUT = ROOT / "random_ensemble_1000.npz"   # repo root, like the other caches (moves to data/ at cleanup)
CELL = 6
N_RUNS = 1000
CATEGORIES = ["grows", "fails Sv = 0 only", "fails missing path"]

# Counts the notebook printed from these lists (cell 6 output); checked below.
EXPECTED_COUNTS = [247, 394, 359]


def saved_list(src: str, name: str) -> np.ndarray:
    m = re.search(rf"^{name}\s*=\s*(\[[^\]]*\])", src, re.M)
    if m is None:
        raise KeyError(f"{name} not found in cell {CELL}")
    return np.array(ast.literal_eval(m.group(1)), dtype=int)


def main():
    nb = json.loads(NB.read_text())
    src = "".join(nb["cells"][CELL]["source"])
    cat = saved_list(src, "SAVED_1000_CAT_IDX")
    paths = saved_list(src, "SAVED_1000_MISSING_PATHS")
    sv0 = saved_list(src, "SAVED_1000_MISSING_SV0")

    for name, a in [("cat", cat), ("paths", paths), ("sv0", sv0)]:
        assert a.shape == (N_RUNS,), (name, a.shape)
    assert set(np.unique(cat)) <= {0, 1, 2}
    counts = np.bincount(cat, minlength=3).tolist()
    assert counts == EXPECTED_COUNTS, counts
    # consistency: growing runs miss nothing; "paths only" can never miss more than strict
    assert (sv0[cat == 0] == 0).all() and (paths[cat == 0] == 0).all()
    assert (paths <= sv0).all()

    zeros = np.zeros(N_RUNS, dtype=np.int16)
    np.savez_compressed(
        OUT,
        seeds=np.arange(N_RUNS),
        categories=np.array(CATEGORIES),
        iml_cat=cat.astype(np.int8), iml_missing_sv0=sv0.astype(np.int16),
        iml_missing_paths=paths.astype(np.int16), iml_n_prec=66,
        core_cat=zeros.astype(np.int8), core_missing_sv0=zeros, core_missing_paths=zeros,
        core_n_prec=16,
        source=f"{NB.name} cell {CELL} (SAVED_1000_* lists)",
    )
    fail = cat > 0
    print(f"wrote {OUT.name}")
    print("iML counts (grows, Sv=0 only, missing path):", counts)
    print(f"non-growing {fail.sum()}: mean missing strict {sv0[fail].mean():.2f}, "
          f"paths only {paths[fail].mean():.2f} / 66")


if __name__ == "__main__":
    main()
