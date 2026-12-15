"""Sweep outputs vs the numbers the frozen notebooks printed (formerly logged by percfba.run)."""
import json

import numpy as np
import pytest

from percfba import paths

# Complete-medium growth rate (1/h) printed by notebook B1.
FULL_GROWTH_RATE = {"textbook": 1.264, "iML1515": 20.727}

# Notebook C1 printout: mean and SD (ddof = 0) of phi* per metric, iML1515, 20 reps, seed 42,
# alpha 2.5, Pareto shape 2.0.
TARGETED_C1 = {"Degree": (0.9912, 0.0097), "Excess Degree": (0.9905, 0.0059),
               "Betweenness": (0.9875, 0.0089), "Closeness": (0.9942, 0.0060)}

# fig07 panel numbers (iML1515, network seed 0). "real" matches the panel titles of
# archive:results/random_vs_real_structure.png. "rand" is the BiGG re-run of 2026-12-14 (D7);
# the archived figure used the ecModels copy of iML1515, whose seed-0 network gave
# scc 89.8, source 2.0, sink 7.8, reach 96.3 %, 70 stuck, made 65, missing ["2ohph_c"].
LAYOUT_FIGURE = {
    "real": dict(scc=77.5, source=11.6, sink=7.7, isolated=3.2, reach_pct=73.1, stuck=505,
                 made=66, growth=74.9, missing=[]),
    "rand": dict(scc=90.0, source=1.9, sink=7.7, isolated=0.4, reach_pct=96.1, stuck=73,
                 made=61, growth=0.0,
                 missing=["2ohph_c", "ca2_c", "kdo2lipid4_e", "murein5px4p_p", "pheme_c"]),
}


@pytest.mark.parametrize("model_id", list(FULL_GROWTH_RATE))
def test_full_growth_rate(model_id):
    with open(paths.data(f"model_summary_{model_id}.json")) as f:
        summary = json.load(f)
    assert round(summary["growth_complete"], 3) == FULL_GROWTH_RATE[model_id]


def test_targeted_matches_c1():
    data = np.load(paths.data("targeted_iML1515.npz"))
    settings = (int(data["n_reps"]), int(data["seed"]), float(data["alpha"]),
                float(data["pareto_shape"]))
    if settings != (20, 42, 2.5, 2.0):
        pytest.skip(f"targeted_iML1515.npz has (n_reps, seed, alpha, shape) = {settings}, "
                    "not the C1 settings")
    n_internal = int(data["N"])
    for metric, threshold_index in zip(data["metrics"], data["nstar"]):
        complexity_threshold = threshold_index / n_internal
        got = (round(complexity_threshold.mean(), 4), round(complexity_threshold.std(), 4))
        assert got == TARGETED_C1[str(metric)], metric


@pytest.mark.parametrize("network", list(LAYOUT_FIGURE))
def test_layout_matches_old_figure(network):
    data = np.load(paths.data("random_structure_iML1515.npz"))
    if int(data["rand_seed"]) != 0:
        pytest.skip("layout file is not network seed 0")
    expected = LAYOUT_FIGURE[network]
    got = {zone: round(float(data[f"{network}_pct_{zone}"]), 1)
           for zone in ("scc", "source", "sink", "isolated")}
    got.update(reach_pct=round(float(data[f"{network}_reach_pct"]), 1),
               stuck=int(data[f"{network}_stuck_mets"]))
    if bool(data["biomass_check"]):
        got.update(made=int(data[f"{network}_bio_made"].sum()),
                   growth=round(float(data[f"{network}_growth"]), 1),
                   missing=sorted(str(m) for m in data[f"{network}_missing_ids"]))
    assert got == {k: expected[k] for k in got}
