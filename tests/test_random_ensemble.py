"""data/random_ensemble_1000.npz against the lists it was extracted from.

Expected counts are the Random_Network_Comparisons notebook's cell 6 printout.
Moved here from scripts/extract_random_ensemble.py in S4.
"""
import json

import numpy as np

from percfba import paths

N_RUNS = 1000
EXPECTED_IML_COUNTS = [247, 394, 359]   # grows, fails Sv = 0 only, fails missing path


def _lists():
    raw = json.loads((paths.ROOT / "data" / "random_ensemble_1000_lists.json").read_text())
    return (np.array(raw["SAVED_1000_CAT_IDX"]), np.array(raw["SAVED_1000_MISSING_SV0"]),
            np.array(raw["SAVED_1000_MISSING_PATHS"]))


def test_lists_have_notebook_counts():
    category, missing_sv0, missing_paths = _lists()
    for a in (category, missing_sv0, missing_paths):
        assert a.shape == (N_RUNS,)
    assert set(np.unique(category)) <= {0, 1, 2}
    assert np.bincount(category, minlength=3).tolist() == EXPECTED_IML_COUNTS


def test_lists_are_consistent():
    category, missing_sv0, missing_paths = _lists()
    grows = category == 0
    assert (missing_sv0[grows] == 0).all() and (missing_paths[grows] == 0).all()
    assert (missing_paths <= missing_sv0).all()   # opening drains can only help


def test_npz_holds_the_iml_category_counts():
    d = np.load(paths.ROOT / "data" / "random_ensemble_1000.npz")
    assert np.bincount(d["iml_cat"], minlength=3).tolist() == EXPECTED_IML_COUNTS
    assert (d["core_cat"] == 0).all()
