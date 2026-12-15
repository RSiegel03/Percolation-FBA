"""Centrality-targeted reaction removal (Fig. 8).

Reactions are removed in an order biased toward high centrality (degree, excess degree,
betweenness or closeness on the bipartite graph), and the FBA threshold n* is found for
each order. It reads and writes no files; `python -m percfba.run targeted` saves the result
to data/targeted_<model>.npz. The algorithm and its random-number calls follow notebook
cell C1 (MOCS1_Project_Percolation_Sims_iML.ipynb, archive branch), so seed 42 with 20 replicates gives the
notebook's numbers.
"""
from __future__ import annotations

from typing import Callable, Sequence

import networkx as nx
import numpy as np

from percfba.model import reaction_nodes

SCORE_FLOOR = 1e-3          # added to normalized scores so zero-centrality reactions can be drawn


def get_internal_centrality_scores(graph: nx.DiGraph,
                                   internal: Sequence[str]) -> dict[str, dict[str, float]]:
    """Centrality of every internal reaction under four metrics.

    Scores are computed on the reaction nodes of `graph` whose source reaction is in
    `internal` and that can carry flux (ub > 0). A reversible reaction has two nodes
    (_fwd / _rev); its score is the larger of the two. Reactions without a scored node get 0.

    Parameters
    ----------
    graph : networkx.DiGraph
        Bipartite graph (`percfba.model.model_to_graph` format).
    internal : sequence of str
        Internal reaction ids to score.

    Returns
    -------
    dict
        {metric: {reaction id: score}} for metrics "Degree", "Excess Degree" (degree - 1,
        floored at 0), "Betweenness" (normalized) and "Closeness" (mean of in- and
        out-closeness).
    """
    internal_set = set(internal)
    directed_reactions = [n for n in reaction_nodes(graph)
                          if graph.nodes[n]["source"] in internal_set and graph.nodes[n]["ub"] > 0]

    betweenness = nx.betweenness_centrality(graph, normalized=True)
    closeness_in = nx.closeness_centrality(graph)
    closeness_out = nx.closeness_centrality(graph.reverse(copy=False))
    node_scores = {
        "Degree": {n: float(graph.degree(n)) for n in directed_reactions},
        "Excess Degree": {n: max(0.0, float(graph.degree(n) - 1)) for n in directed_reactions},
        "Betweenness": {n: float(betweenness[n]) for n in directed_reactions},
        "Closeness": {n: 0.5 * (closeness_in[n] + closeness_out[n]) for n in directed_reactions},
    }

    scores = {metric: {reaction: 0.0 for reaction in internal} for metric in node_scores}
    for metric, by_node in node_scores.items():
        for node, value in by_node.items():
            reaction = graph.nodes[node]["source"]
            scores[metric][reaction] = max(scores[metric][reaction], value)
    return scores


def heavy_tail_removal_order(reaction_ids: Sequence[str], scores: dict[str, float],
                             rng: np.random.Generator, alpha: float = 2.5,
                             pareto_shape: float = 2.0) -> list[str]:
    """A random permutation of `reaction_ids` in which high-score reactions tend to come first.

    Weights are (score / max score + SCORE_FLOOR)^alpha times Pareto(pareto_shape) noise;
    the order is drawn without replacement with probabilities proportional to the weights.
    The first reactions of the list are removed first.

    Parameters
    ----------
    reaction_ids : sequence of str
        Reactions to order.
    scores : dict of str to float
        Centrality score per reaction (one metric of `get_internal_centrality_scores`).
    rng : numpy.random.Generator
        Source of the Pareto noise and the draw.
    alpha : float, default 2.5
        Exponent on the normalised score; larger means stricter targeting.
    pareto_shape : float, default 2.0
        Shape of the Pareto noise; smaller means heavier-tailed noise.

    Returns
    -------
    list of str
        All of `reaction_ids`, in removal order.
    """
    values = np.array([scores[r] for r in reaction_ids], dtype=float)
    if values.max() > 0:
        values = values / values.max()
    noise = rng.pareto(pareto_shape, size=len(reaction_ids))
    weights = ((values + SCORE_FLOOR) ** alpha) * noise
    order = rng.choice(len(reaction_ids), size=len(reaction_ids), replace=False,
                       p=weights / weights.sum())
    return [reaction_ids[i] for i in order]


def essential_centrality(scores: np.ndarray, is_essential: np.ndarray,
                         top_fraction: float = 0.1) -> dict[str, float]:
    """Compare the centrality of the essential reactions with that of all other reactions (U9).

    Answers the paper's §4.4 question: are the reactions whose single deletion is lethal
    concentrated among the most central ones? Ties share their average rank.

    Parameters
    ----------
    scores : numpy.ndarray
        Centrality of each internal reaction under one metric, shape (n_internal,).
    is_essential : numpy.ndarray of bool
        True for the essential reactions (complete medium), same shape as `scores`.
    top_fraction : float, default 0.1
        Share of the most central reactions counted as "top".

    Returns
    -------
    dict of str to float
        n_essential; mean_percentile_essential and mean_percentile_rest (mean percentile rank,
        0 = least and 1 = most central; 0.5 = no preference); median_score_essential and
        median_score_rest; pct_essential_in_top (percent of essential reactions among the top
        `top_fraction` of all reactions by percentile rank); pct_all_in_top (percent of all
        reactions in that set, the no-preference value: below `top_fraction` * 100 when ties
        straddle the cut); mwu_p
        (two-sided Mann-Whitney U, essential vs rest).
    """
    from scipy.stats import mannwhitneyu, rankdata

    scores, is_essential = np.asarray(scores, dtype=float), np.asarray(is_essential, dtype=bool)
    if scores.shape != is_essential.shape or not is_essential.any() or is_essential.all():
        raise ValueError("scores and is_essential must have the same shape, with both "
                         "essential and non-essential reactions")
    percentile = (rankdata(scores) - 1) / (len(scores) - 1)        # 0 = lowest, 1 = highest
    top = percentile >= 1 - top_fraction
    return {"n_essential": int(is_essential.sum()),
            "mean_percentile_essential": float(percentile[is_essential].mean()),
            "mean_percentile_rest": float(percentile[~is_essential].mean()),
            "median_score_essential": float(np.median(scores[is_essential])),
            "median_score_rest": float(np.median(scores[~is_essential])),
            "pct_essential_in_top": float(100 * top[is_essential].mean()),
            "pct_all_in_top": float(100 * top.mean()),
            "mwu_p": float(mannwhitneyu(scores[is_essential], scores[~is_essential],
                                        alternative="two-sided").pvalue)}


def targeted_sweep(setup, n_reps: int = 20, seed: int = 42, alpha: float = 2.5,
                   pareto_shape: float = 2.0,
                   log: Callable[[str], None] | None = None) -> tuple[list[str], np.ndarray]:
    """Thresholds n* for removal orders biased toward high-centrality reactions. Runs FBA.

    Parameters
    ----------
    setup : percfba.model.ModelSetup
        Model on the complete medium.
    n_reps : int, default 20
        Removal orders per metric.
    seed : int, default 42
        Seed of the one numpy Generator shared by all metrics; orders are drawn metric by
        metric, replicate by replicate, as in notebook C1.
    alpha : float, default 2.5
        Centrality bias exponent (see `heavy_tail_removal_order`).
    pareto_shape : float, default 2.0
        Shape of the Pareto noise (see `heavy_tail_removal_order`).
    log : callable, optional
        Progress printer.

    Returns
    -------
    metrics : list of str
        Centrality metric names.
    threshold_index : numpy.ndarray
        Kept reactions at which the model first grows, shape (len(metrics), n_reps);
        phi* = threshold_index / N.
    """
    from .model import grows_without, model_to_graph
    from .progress import Progress
    from .sweeps import bisect_threshold

    model, internal = setup.model, setup.internal
    n_internal = len(internal)
    scores = get_internal_centrality_scores(model_to_graph(model), internal)
    metrics = list(scores)
    rng = np.random.default_rng(seed)
    threshold_index = np.zeros((len(metrics), n_reps), dtype=int)
    progress = Progress(len(metrics) * n_reps, "targeted", log)
    for i, metric in enumerate(metrics):
        for rep in range(n_reps):
            order = heavy_tail_removal_order(internal, scores[metric], rng,
                                             alpha=alpha, pareto_shape=pareto_shape)
            threshold_index[i, rep] = bisect_threshold(
                lambda n_kept: grows_without(model, order[: n_internal - n_kept]), n_internal)
            progress.step(note=f"{metric} rep {rep + 1}: "
                               f"phi* = {threshold_index[i, rep] / n_internal:.4f}")
    return metrics, threshold_index
