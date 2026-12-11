"""Centrality-targeted reaction removal (notebook cell C1, iML1515).

Copied verbatim from MOCS1_Project_Percolation_Sims_iML.ipynb cell 36 (centralities, removal
order) and cell 37 (`targeted_sweep`, the loop). `python -m percfba.run targeted` writes its
result to data/targeted_<model>.npz. Only the imports changed: `reaction_nodes` comes from
percfba.model (the same code as the notebook's cell 6).
"""
from __future__ import annotations

import networkx as nx
import numpy as np

from percfba.model import reaction_nodes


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


# cell 37: the sweep loop (no plot). One rng for all metrics, created after the centralities,
# drawn in the cell's order (metric, then replicate), so seed 42 / 20 reps reproduce C1.
def targeted_sweep(ns, n_reps=20, seed=42, alpha=2.5, pareto_shape=2.0, log=None):
    """Thresholds n* for removal orders biased toward high-centrality reactions.

    `ns` is the percfba.model.load() namespace (complete medium). Returns (metrics, nstar),
    nstar of shape (len(metrics), n_reps); phi* = nstar / len(ns.internal). Runs FBA."""
    from .model import grows_without, model_to_graph
    from .progress import Progress
    from .sweeps import bisect_threshold

    model, internal = ns.model, ns.internal
    N = len(internal)
    scores = get_internal_centrality_scores(model_to_graph(model), internal)
    metrics = list(scores)
    rng = np.random.default_rng(seed)
    nstar = np.zeros((len(metrics), n_reps), dtype=int)
    prog = Progress(len(metrics) * n_reps, "targeted", log)
    for i, name in enumerate(metrics):
        for rep in range(n_reps):
            order = heavy_tail_removal_order(internal, scores[name], rng,
                                             alpha=alpha, pareto_shape=pareto_shape)
            nstar[i, rep] = bisect_threshold(lambda n: grows_without(model, order[: N - n]), N)
            prog.step(note=f"{name} rep {rep + 1}: phi* = {nstar[i, rep] / N:.4f}")
    return metrics, nstar
