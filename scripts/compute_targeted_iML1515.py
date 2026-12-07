"""One-off recompute of notebook cell C1 (centrality-targeted percolation, iML1515).

C1 printed only the mean phi* per metric and never saved per-replicate thresholds.
This script reproduces it exactly and saves the thresholds to data/targeted_iML1515.npz, the only input fig08_targeted
needs besides data/complexity_iML1515.npz.

Run it with the notebook's own kernel (conda env M3: Gurobi, cobra 0.29.1, numpy 1.23.3);
a different solver or numpy version can change the viability calls or the RNG draws:

    /home/rseag/anaconda3/envs/M3/bin/python scripts/compute_targeted_iML1515.py

Every piece below is copied from MOCS1_Project_Percolation_Sims_iML.ipynb:
  cell 1  EPS, UPTAKE, bisect_threshold
  cell 6  model_to_graph, reaction_nodes
  cell 8  B0: model load, `exchanges`, `protected`, `internal`, set_complete_medium, grows_without
  cell 23 N = len(internal)
  cell 36 get_internal_centrality_scores, heavy_tail_removal_order (verbatim)
  cell 37 the sweep loop (N_REPS_ORD, ALPHA, PARETO_SHAPE, rng seed 42 created right before it)
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import networkx as nx
import cobra
import httpx
from cobra.io.web.load import get_model_from_gzip_sbml

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "targeted_iML1515.npz"
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:8.1f}s] {msg}", flush=True)


# ---------------------------------------------------------------- cell 1
EPS = 1e-6        # growth threshold (biomass flux > EPS counts as growth)
UPTAKE = -10.0    # lower bound of an open exchange


def bisect_threshold(test, n_max):
    """Smallest n in [0, n_max] with test(n) True, for a monotone test
    (False ... False True ... True). Returns n_max + 1 if test(n_max) is False.
    About log2(n_max) calls."""
    if not test(n_max):
        return n_max + 1
    lo, hi = -1, n_max
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if test(mid):
            hi = mid
        else:
            lo = mid
    return hi


# ---------------------------------------------------------------- cell 6
def model_to_graph(model):
    G = nx.DiGraph(name=model.id, objective_direction=model.objective_direction)

    for m in model.metabolites:
        G.add_node(m.id, bipartite=0, name=m.name,
                   compartment=m.compartment, formula=m.formula)

    boundary = {r.id for r in model.boundary}
    for r in model.reactions:
        kind = ("objective" if r.objective_coefficient != 0
                else "exchange" if r.id in boundary else "internal")
        stoich = {m.id: c for m, c in r.metabolites.items()}

        if r.reversibility:
            halves = [(f"{r.id}_fwd", stoich, (0, r.upper_bound), r.objective_coefficient),
                      (f"{r.id}_rev", {m: -c for m, c in stoich.items()}, (0, -r.lower_bound), 0)]
        else:
            halves = [(r.id, stoich, r.bounds, r.objective_coefficient)]

        for node, st, (lb, ub), obj in halves:
            G.add_node(node, bipartite=1, kind=kind, source=r.id, name=r.name,
                       lb=lb, ub=ub, objective=obj)
            for met, c in st.items():
                edge = (met, node) if c < 0 else (node, met)
                G.add_edge(*edge, coef=abs(c))
    return G


def reaction_nodes(G, kind=None):
    """Reaction node ids (optionally of one kind), in a fixed order."""
    return [n for n, d in G.nodes(data=True)
            if d["bipartite"] == 1 and (kind is None or d["kind"] == kind)]


# ---------------------------------------------------------------- cell 8 (B0)
MODEL_ID = "iML1515"
log(f"downloading {MODEL_ID} from BiGG")
url = f"https://bigg.ucsd.edu/static/models/{MODEL_ID}.xml.gz"
for attempt in range(3):  # retries/timeout only change the download, not the model
    try:
        response = httpx.get(url, verify=False, follow_redirects=True, timeout=120)
        response.raise_for_status()
        break
    except httpx.HTTPError as e:
        log(f"download attempt {attempt + 1} failed: {e!r}")
        if attempt == 2:
            raise
        time.sleep(10)
model = get_model_from_gzip_sbml(response.content)
model.solver.configuration.tolerances.feasibility = 1e-9

exchanges = [r.id for r in model.exchanges]
objective_ids = {r.id for r in model.reactions if r.objective_coefficient != 0}
protected = ({r.id for r in model.boundary} | objective_ids
             | {r.id for r in model.reactions if r.id.startswith(("ATPM", "BIOMASS", "Biomass"))})
internal = [r.id for r in model.reactions if r.id not in protected]


def set_complete_medium(m):
    """f = 1: every exchange open for uptake (secretion always allowed)."""
    for rid in exchanges:
        m.reactions.get_by_id(rid).lower_bound = UPTAKE


set_complete_medium(model)
mu_full = model.slim_optimize()
log(f"{MODEL_ID}: {len(internal)} internal reactions, {len(exchanges)} exchanges; "
    f"solver {model.solver.interface.__name__}; complete-medium growth {mu_full:.3f} (nb: 20.727)")


def grows_without(m, off):
    """FBA viability with the reactions in `off` knocked out (both directions)."""
    with m:
        for rid in off:
            m.reactions.get_by_id(rid).bounds = (0, 0)
        return m.slim_optimize(error_value=0.0) > EPS


# ---------------------------------------------------------------- cell 10 / cell 23
G = model_to_graph(model)
N = len(internal)
assert N == 2372, N


# ---------------------------------------------------------------- cell 36 (verbatim)
# Centrality scores on the bipartite graph G (mapped to COBRA internal reaction IDs)
def get_internal_centrality_scores(G, internal_ids):
    internal_set = set(internal_ids)
    # Only score half-reactions belonging to our `internal` list
    rxn_halves = [
        n for n in reaction_nodes(G)
        if G.nodes[n]["source"] in internal_set and G.nodes[n]["ub"] > 0
    ]

    # Compute graph-level centralities once
    bc = nx.betweenness_centrality(G, normalized=True)
    cc_in = nx.closeness_centrality(G)
    cc_out = nx.closeness_centrality(G.reverse(copy=False))

    raw_metrics = {
        "Degree": {n: float(G.degree(n)) for n in rxn_halves},
        "Excess Degree": {n: max(0.0, float(G.degree(n) - 1)) for n in rxn_halves},
        "Betweenness": {n: float(bc[n]) for n in rxn_halves},
        "Closeness": {n: 0.5 * (cc_in[n] + cc_out[n]) for n in rxn_halves},
    }

    # Aggregate reversible halves (_fwd / _rev) back to parent COBRA reaction ID
    aggregated = {name: {rid: 0.0 for rid in internal_ids} for name in raw_metrics}
    for name, node_scores in raw_metrics.items():
        for n, val in node_scores.items():
            parent_id = G.nodes[n]["source"]
            # Use max across fwd/rev directions (or sum if preferred)
            aggregated[name][parent_id] = max(aggregated[name][parent_id], val)

    return aggregated


def heavy_tail_removal_order(rxn_ids, score_dict, rng, alpha=2.5, pareto_shape=2.0):
    """
    Returns a full permutation of `rxn_ids` ordered for removal:
    higher-centrality reactions are much more likely to appear FIRST (removed earliest).
    """
    vals = np.array([score_dict[r] for r in rxn_ids], dtype=float)
    if vals.max() > 0:
        vals = vals / vals.max()
    eps = 1e-3
    # In NumPy, the generator method is pareto() instead of paretovariate()
    pareto_noise = rng.pareto(pareto_shape, size=len(rxn_ids))
    weights = ((vals + eps) ** alpha) * pareto_noise
    probs = weights / weights.sum()

    # Sampling all N items without replacement produces a weighted removal order
    perm_idx = rng.choice(len(rxn_ids), size=len(rxn_ids), replace=False, p=probs)
    return [rxn_ids[i] for i in perm_idx]


# ---------------------------------------------------------------- cell 37 (sweep only, no plot)
N_REPS_ORD = 20
ALPHA = 2.5
PARETO_SHAPE = 2.0
SEED = 42
EXPECTED = {"Degree": (0.9912, 0.0097), "Excess Degree": (0.9905, 0.0059),
            "Betweenness": (0.9875, 0.0089), "Closeness": (0.9942, 0.0060)}  # nb printout

log("computing bipartite centrality metrics")
centrality_scores = get_internal_centrality_scores(G, internal)
metrics = list(centrality_scores)
assert metrics == ["Degree", "Excess Degree", "Betweenness", "Closeness"], metrics
log("centralities done")

rng = np.random.default_rng(SEED)
nstar = np.zeros((len(metrics), N_REPS_ORD), dtype=int)
for i, name in enumerate(metrics):
    score_dict = centrality_scores[name]
    log(f"bisecting ordered removals for: {name}")
    for rep in range(N_REPS_ORD):
        rem_order = heavy_tail_removal_order(
            internal, score_dict, rng, alpha=ALPHA, pareto_shape=PARETO_SHAPE
        )
        off_fn = lambda n: rem_order[: (N - n)]
        nstar[i, rep] = bisect_threshold(lambda n: grows_without(model, off_fn(n)), N)
        log(f"  {name} rep {rep + 1:2d}/{N_REPS_ORD}: n* = {nstar[i, rep]} (phi* = {nstar[i, rep] / N:.4f})")

np.savez(OUT, metrics=np.array(metrics), nstar=nstar, N=N, n_reps=N_REPS_ORD,
         alpha=ALPHA, pareto_shape=PARETO_SHAPE, seed=SEED,
         cobra_version=cobra.__version__, numpy_version=np.__version__,
         networkx_version=nx.__version__, solver=model.solver.interface.__name__)
log(f"wrote {OUT}")

# ---------------------------------------------------------------- check against the nb printout
ok = True
for i, name in enumerate(metrics):
    ps = nstar[i] / N
    m, s = round(ps.mean(), 4), round(ps.std(), 4)   # np.std, ddof=0, as in C1
    match = (m, s) == EXPECTED[name]
    ok &= match
    log(f"  {name:15s} mean phi* = {m:.4f} (std {s:.4f})  nb {EXPECTED[name][0]:.4f} "
        f"({EXPECTED[name][1]:.4f})  {'OK' if match else 'MISMATCH'}")
log("CHECK PASSED" if ok else "CHECK FAILED")
sys.exit(0 if ok else 1)
