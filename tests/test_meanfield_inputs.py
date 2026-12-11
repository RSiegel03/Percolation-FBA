"""data/meanfield_inputs_<model>.npz against the notebook printouts (cells B0, B2, B2b, B2c).

The expected numbers are what the frozen notebooks printed, at the precision they printed;
data/degree_fits_<model>.csv is notebook cell B2b's own saved table.
Moved here from scripts/compute_meanfield_inputs.py in S4.
"""
import csv

import numpy as np
import pytest

from percfba import paths
from percfba.meanfield import K_PRECURSORS, pmf_from_degrees, zipf_prod_pmf

EXPECTED = {
    "textbook": dict(n_internal=73, n_exchanges=20, mean_sub="1.13", mean_prod="2.25",
                     f_supplied="0.300", k=12, k_all=16,
                     p0="0.083", zipf_n=10, alpha="1.36", alpha_se="0.18", n_sens={}),
    "iML1515": dict(n_internal=2372, n_exchanges=331, mean_sub="1.23", mean_prod="2.35",
                    f_supplied="0.176", k=61, k_all=None,
                    p0="0.035", zipf_n=303, alpha="2.156", alpha_se="0.030",
                    # B2c sensitivity table: cutoff n -> (alpha, SE, data points dropped)
                    n_sens={10: ("2.033", "0.040", 42), 20: ("2.090", "0.035", 14),
                            50: ("2.140", "0.032", 6), 303: ("2.156", "0.030", 0)}),
}
MODELS = list(EXPECTED)


def _load(model_id):
    return np.load(paths.ROOT / "data" / f"meanfield_inputs_{model_id}.npz")


def _mean(pmf):
    return np.dot(np.arange(len(pmf)), pmf)


@pytest.mark.parametrize("model_id", MODELS)
def test_counts_and_pmfs(model_id):
    d, want = _load(model_id), EXPECTED[model_id]
    assert int(d["n_internal"]) == want["n_internal"]
    assert int(d["n_exchanges"]) == want["n_exchanges"]
    assert f"{_mean(d['sub_pmf']):.2f}" == want["mean_sub"]
    assert f"{_mean(d['prod_pmf']):.2f}" == want["mean_prod"]
    assert f"{float(d['f_supplied']):.3f}" == want["f_supplied"]
    assert int(d["k"]) == want["k"] == K_PRECURSORS[model_id]
    if want["k_all"] is not None:
        assert int(d["k_all"]) == want["k_all"]


@pytest.mark.parametrize("model_id", MODELS)
def test_zipf_fit(model_id):
    d, want = _load(model_id), EXPECTED[model_id]
    decimals = len(want["alpha"].split(".")[1])
    assert f"{float(d['zipf_p0']):.3f}" == want["p0"]
    assert int(d["zipf_n"]) == want["zipf_n"]
    assert f"{float(d['zipf_alpha']):.{decimals}f}" == want["alpha"]
    assert f"{float(d['zipf_alpha_se']):.{decimals}f}" == want["alpha_se"]
    for n, alpha, se, dropped in d["zipf_sens"]:
        if int(n) in want["n_sens"]:
            assert (f"{alpha:.3f}", f"{se:.3f}", int(dropped)) == want["n_sens"][int(n)]


@pytest.mark.parametrize("model_id", MODELS)
def test_stored_pmfs_match_their_samples(model_id):
    """The producer pmf and the Zipf pmf can be rebuilt from the stored samples and fit."""
    d = _load(model_id)
    assert np.allclose(pmf_from_degrees(d["prod_all"]), d["prod_pmf"])
    rebuilt = zipf_prod_pmf(float(d["zipf_alpha"]), int(d["zipf_n"]), float(d["zipf_p0"]))
    assert np.allclose(rebuilt, d["zipf_prod_pmf"])


@pytest.mark.parametrize("model_id", MODELS)
def test_degree_fits_match_notebook_csv(model_id):
    d = _load(model_id)
    columns = list(d["fit_cols"])
    with open(paths.ROOT / "data" / f"degree_fits_{model_id}.csv") as fh:
        rows = {(r["distribution"], r["fit"]): r for r in csv.DictReader(fh)}
    for i, name in enumerate(d["deg_names"]):
        for j, mode in enumerate(d["fit_modes"]):
            want = [float(rows[str(name), str(mode)][c]) for c in columns]
            np.testing.assert_allclose(d["deg_fits"][i, j], want, rtol=1e-6, atol=1e-12,
                                       err_msg=f"{name} / {mode}")


@pytest.mark.parametrize("model_id", MODELS)
def test_power_law_ccdf_spans_xmin_to_kmax(model_id):
    d = _load(model_id)
    columns = list(d["fit_cols"])
    for i in range(len(d["deg_names"])):
        row = dict(zip(columns, d["deg_fits"][i, 0]))
        k_max = int(d[f"deg_{i}"].max())
        assert int(row["k_max"]) == k_max
        assert len(d[f"pl_ccdf_{i}"]) == k_max - int(row["xmin"]) + 1
