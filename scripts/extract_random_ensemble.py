"""Extract the 1,000-run random-ensemble results into random_ensemble_1000.npz.

The degree-preserving randomization sweep (seeds 0..999) was run once, and its
per-seed results were typed into MOCS1_Project_Random_Network_Comparisons.ipynb
(cell 6, now on the archive branch) as Python lists. Those lists are copied verbatim
into data/random_ensemble_1000_lists.json; this script reads them (no FBA) and saves
them as arrays. To rerun the sweep itself: python -m percfba.run random-ensemble --model both.
tests/test_random_ensemble.py checks the lists and the output against the notebook's counts.

Since bc2ef70, data/random_ensemble_1000.npz is the full BiGG rerun from percfba.run (same
per-seed arrays, plus *_mu_strict and run stamps), so this script refuses to overwrite an
existing file unless given --force.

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

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
LISTS = ROOT / "data" / "random_ensemble_1000_lists.json"
OUT = ROOT / "data" / "random_ensemble_1000.npz"
N_RUNS = 1000
CATEGORIES = ["grows", "fails Sv = 0 only", "fails missing path"]


def read_list(lists: dict, key: str) -> np.ndarray:
    """One SAVED_1000_* list as an int array; raises ValueError unless it has N_RUNS entries."""
    a = np.array(lists[key], dtype=int)
    if a.shape != (N_RUNS,):
        raise ValueError(f"{key} in {LISTS.name} has shape {a.shape}; expected ({N_RUNS},)")
    return a


def main() -> None:
    if OUT.exists() and "--force" not in sys.argv[1:]:
        sys.exit(f"{OUT.name} exists (the percfba.run rerun); pass --force to replace it")
    lists = json.loads(LISTS.read_text())
    cat = read_list(lists, "SAVED_1000_CAT_IDX")
    paths = read_list(lists, "SAVED_1000_MISSING_PATHS")
    sv0 = read_list(lists, "SAVED_1000_MISSING_SV0")
    counts = np.bincount(cat, minlength=3).tolist()

    zeros = np.zeros(N_RUNS, dtype=np.int16)
    np.savez_compressed(
        OUT,
        seeds=np.arange(N_RUNS),
        categories=np.array(CATEGORIES),
        iml_cat=cat.astype(np.int8), iml_missing_sv0=sv0.astype(np.int16),
        iml_missing_paths=paths.astype(np.int16), iml_n_prec=66,
        core_cat=zeros.astype(np.int8), core_missing_sv0=zeros, core_missing_paths=zeros,
        core_n_prec=16,
        source="MOCS1_Project_Random_Network_Comparisons.ipynb cell 6 (SAVED_1000_* lists)",
    )
    fail = cat > 0
    print(f"wrote {OUT.name}")
    print("iML counts (grows, Sv=0 only, missing path):", counts)
    print(f"non-growing {fail.sum()}: mean missing strict {sv0[fail].mean():.2f}, "
          f"paths only {paths[fail].mean():.2f} / 66")


if __name__ == "__main__":
    main()
