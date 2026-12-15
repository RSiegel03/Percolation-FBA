"""Degree-preserving rewiring of the metabolic network and the checks behind paper §4.6.

What it does:
  randomize_graph            degree-preserving edge swaps among internal reactions
  graph_to_model             rebuild a COBRA model from a (rewired) graph
  flow_zones                 bow-tie zones: largest SCC, its source and sink sets, the rest
  step_by_step_reachability  network expansion from the exchanges and currency metabolites
  figure_data                per-node arrays that Fig. 7 draws
  classify_randomized_runs   why a randomized network fails to grow (Fig. 6 categories)

It reads and writes no files; `python -m percfba.run random-ensemble` / `random-structure`
call it and save the results. The algorithms are those of
MOCS1_Project_Random_Network_Comparisons.ipynb (archive branch), and the random-number calls are kept in the
same order, so a seed gives the same network as in the notebook.

cobra is imported inside the functions that need it, so the graph-only code runs without it.
"""
from __future__ import annotations

import random
from collections import deque
from typing import Callable, Iterable, Sequence

import networkx as nx
import numpy as np

from percfba.model import reaction_nodes
from percfba.progress import Progress

# Never rewired: ATPM and the biomass reaction. (The notebook protected only "ATPM" for
# E. coli core; that rewires identically, because objective nodes are never moved.)
PROTECT_IML = ("ATPM", "BIOMASS_Ec_iML1515_WT_75p37M")
PROTECT_CORE = ("ATPM", "Biomass_Ecoli_core")
PROTECT = {"textbook": PROTECT_CORE, "iML1515": PROTECT_IML}

# Currency metabolites (without compartment suffix) counted as available from the start
# of network expansion.
BASIC_HELPERS = {
    "atp", "adp", "amp", "nad", "nadh", "nadp", "nadph",
    "h2o", "h", "pi", "ppi", "coa", "fad", "fadh2", "q8", "q8h2",
}

FIG_ZONES = ("scc", "source", "sink", "isolated")

# Failure categories of a randomized network; the index is the *_cat value stored in
# random_ensemble_<n>.npz.
OUTCOME_CATS = [
    "Grows (Sv = 0 satisfied)",
    "Fails Sv = 0 Only (Waste Buildup)",
    "Fails Missing Path (Unreachable)",
]

GROWTH_EPS = 1e-6           # fluxes at or below this count as zero


# ---------------------------------------------------------------- rewiring
def randomize_graph(graph: nx.DiGraph, n_swaps: int | None = None, protect: Sequence[str] = (),
                    seed: int | None = None) -> nx.DiGraph:
    """Rewired copy of `graph` with every node's in- and out-degree preserved.

    Each swap exchanges the metabolites of two substrate edges (m1 -> r1, m2 -> r2 becomes
    m2 -> r1, m1 -> r2) or of two product edges, among internal reactions not in `protect`.
    Swaps that would create a duplicate edge or a self-pairing are rejected. Stoichiometric
    coefficients stay with their edge position.

    Parameters
    ----------
    graph : networkx.DiGraph
        Bipartite graph (`percfba.model.model_to_graph` format); not changed.
    n_swaps : int, optional
        Accepted swaps to make. Defaults to 10 x the number of movable edges.
    protect : sequence of str, default ()
        Reaction ids never rewired.
    seed : int, optional
        Seed of the random.Random that picks the swaps.

    Returns
    -------
    networkx.DiGraph
        The rewired copy.
    """
    rng = random.Random(seed)
    rewired = graph.copy()
    movable = sorted(set(reaction_nodes(rewired, "internal")) - set(protect))
    substrate_edges = [(m, r) for r in movable for m in rewired.predecessors(r)]
    product_edges = [(r, m) for r in movable for m in rewired.successors(r)]
    n_swaps = n_swaps or 10 * (len(substrate_edges) + len(product_edges))
    p_substrate = len(substrate_edges) / (len(substrate_edges) + len(product_edges))
    done = tries = 0
    while done < n_swaps and tries < 100 * n_swaps:
        tries += 1
        is_substrate = rng.random() < p_substrate
        pool = substrate_edges if is_substrate else product_edges
        i, j = rng.sample(range(len(pool)), 2)
        (r1, m1), (r2, m2) = [(e[1], e[0]) if is_substrate else e for e in (pool[i], pool[j])]
        if m1 == m2 or any(rewired.has_edge(r, m) or rewired.has_edge(m, r)
                           for r, m in ((r1, m2), (r2, m1))):
            continue
        coef_i, coef_j = rewired.edges[pool[i]]["coef"], rewired.edges[pool[j]]["coef"]
        rewired.remove_edges_from([pool[i], pool[j]])
        new_i, new_j = ((m2, r1), (m1, r2)) if is_substrate else ((r1, m2), (r2, m1))
        rewired.add_edge(*new_i, coef=coef_i)
        rewired.add_edge(*new_j, coef=coef_j)
        pool[i], pool[j] = new_i, new_j
        done += 1
    return rewired


def graph_to_model(graph: nx.DiGraph):
    """COBRA model with one irreversible reaction per reaction node of `graph`.

    Metabolites without edges are dropped. Bounds and objective coefficients come from the
    node attributes that percfba.model.model_to_graph stores.

    Parameters
    ----------
    graph : networkx.DiGraph
        Bipartite graph in the `percfba.model.model_to_graph` format (real or rewired).

    Returns
    -------
    cobra.Model
        A new model; reversible reactions appear as two irreversible ones.
    """
    import cobra

    model = cobra.Model(graph.graph.get("name", "graph_model"))
    model.add_metabolites([
        cobra.Metabolite(n, name=attrs["name"], compartment=attrs["compartment"],
                         formula=attrs["formula"])
        for n, attrs in graph.nodes(data=True) if attrs["bipartite"] == 0 and graph.degree(n) > 0
    ])
    reactions = []
    for n in reaction_nodes(graph):
        attrs = graph.nodes[n]
        reaction = cobra.Reaction(n, name=attrs["name"], lower_bound=attrs["lb"],
                                  upper_bound=attrs["ub"])
        stoichiometry = {model.metabolites.get_by_id(m): -graph.edges[m, n]["coef"]
                         for m in graph.predecessors(n)}
        for m in graph.successors(n):
            metabolite = model.metabolites.get_by_id(m)
            stoichiometry[metabolite] = stoichiometry.get(metabolite, 0.0) + graph.edges[n, m]["coef"]
        reaction.add_metabolites(stoichiometry)
        reactions.append(reaction)
    model.add_reactions(reactions)
    for n in reaction_nodes(graph):
        if graph.nodes[n]["objective"]:
            model.reactions.get_by_id(n).objective_coefficient = graph.nodes[n]["objective"]
    model.objective_direction = graph.graph.get("objective_direction", "max")
    return model


def distributed_spring_layout(graph: nx.DiGraph, seed: int = 42,
                              iterations: int = 50) -> dict[str, np.ndarray]:
    """Spring layout in which edges between hubs pull less (weight 1 / sqrt(deg u * deg v)).

    Parameters
    ----------
    graph : networkx.DiGraph
        Graph to lay out (as undirected).
    seed : int, default 42
        Seed of the initial positions.
    iterations : int, default 50
        Spring-layout iterations.

    Returns
    -------
    dict of str to numpy.ndarray
        Node id -> (x, y) position.
    """
    undirected = graph.to_undirected()
    for u, v in undirected.edges():
        undirected[u][v]["w_vis"] = 1.0 / np.sqrt(max(undirected.degree(u) * undirected.degree(v), 1))
    optimal_distance = 2.2 / np.sqrt(undirected.number_of_nodes())
    return nx.spring_layout(undirected, k=optimal_distance, weight="w_vis",
                            iterations=iterations, seed=seed)


# ---------------------------------------------------------------- structure checks
def _reachable_from(graph: nx.DiGraph, sources: Iterable[str]) -> set[str]:
    """Nodes reachable from any of `sources` along edge directions (sources included)."""
    seen = set(sources)
    queue = deque(sources)
    while queue:
        u = queue.popleft()
        for v in graph.successors(u):
            if v not in seen:
                seen.add(v)
                queue.append(v)
    return seen


def flow_zones(graph: nx.DiGraph) -> dict[str, set[str]]:
    """Bow-tie zones: the largest strongly connected component (scc), the nodes that reach it
    (source), the nodes it reaches (sink), and the rest (isolated).

    Parameters
    ----------
    graph : networkx.DiGraph
        Directed graph.

    Returns
    -------
    dict of str to set of str
        Keys "scc", "source", "sink", "isolated"; each node is in exactly one set.
    """
    scc = max(nx.strongly_connected_components(graph), key=len)
    sinks = _reachable_from(graph, scc) - scc
    sources = _reachable_from(graph.reverse(copy=False), scc) - scc
    isolated = set(graph.nodes()) - scc - sources - sinks
    return {"scc": scc, "source": sources, "sink": sinks, "isolated": isolated}


def _is_uptake_exchange(attrs: dict, node: str) -> bool:
    return attrs["kind"] == "exchange" and attrs.get("source", node).startswith("EX_")


def step_by_step_reachability(graph: nx.DiGraph, protect: Sequence[str] = PROTECT_IML) -> dict:
    """Network expansion from the exchange metabolites and the currency metabolites.

    A reaction fires once all its substrates are reached; its products are then reached.
    Repeats until nothing changes. Graph only, no FBA.

    Parameters
    ----------
    graph : networkx.DiGraph
        Bipartite graph (`percfba.model.model_to_graph` format).
    protect : sequence of str, default PROTECT_IML
        Protected reactions (ATPM, biomass), excluded from the expansion.

    Returns
    -------
    dict
        Node sets "inputs" (starting metabolites and exchange reactions), "reachable"
        (metabolites reached later and reactions that fired) and "stuck" (metabolites never
        reached and reactions that never fired); "reach_pct" (% of metabolites reached) and
        "stuck_mets_count".
    """
    metabolites = [n for n, attrs in graph.nodes(data=True) if attrs["bipartite"] == 0]
    starting_inputs, exchanges = set(), set()
    for n, attrs in graph.nodes(data=True):
        if attrs["bipartite"] == 1 and _is_uptake_exchange(attrs, n):
            exchanges.add(n)
            starting_inputs |= set(graph.predecessors(n)) | set(graph.successors(n))
    for m in metabolites:
        if (m.rsplit("_", 1)[0] if "_" in m else m) in BASIC_HELPERS:
            starting_inputs.add(m)

    protected = set(protect)
    candidates = [
        n for n, attrs in graph.nodes(data=True)
        if attrs["bipartite"] == 1 and attrs["kind"] == "internal"
        and n not in protected and attrs.get("source", n) not in protected
        and attrs.get("ub", 1000.0) > 0
    ]
    reached, fired, changed = set(starting_inputs), set(), True
    while changed:
        changed = False
        for r in candidates:
            if r not in fired and all(m in reached for m in graph.predecessors(r)):
                fired.add(r)
                for product in graph.successors(r):
                    if product not in reached:
                        reached.add(product)
                        changed = True

    stuck_metabolites = set(metabolites) - reached
    return {
        "inputs": starting_inputs | exchanges,
        "reachable": (reached - starting_inputs) | fired,
        "stuck": stuck_metabolites | (set(candidates) - fired),
        "reach_pct": 100.0 * len(reached) / max(len(metabolites), 1),
        "stuck_mets_count": len(stuck_metabolites),
    }


def _objective_nodes(graph: nx.DiGraph) -> list[str]:
    return [n for n, attrs in graph.nodes(data=True)
            if attrs["bipartite"] == 1 and attrs["kind"] == "objective"]


def _objective_node(graph: nx.DiGraph) -> str:
    """The (first) objective reaction node: the biomass reaction."""
    return _objective_nodes(graph)[0]


def _open_uptakes(model, graph: nx.DiGraph) -> None:
    """Open every uptake exchange of `model` (built by graph_to_model) in full.

    A split exchange (_fwd / _rev halves) gets (0, 1000) per half, an unsplit one (-1000, 1000)."""
    for reaction in model.reactions:
        if _is_uptake_exchange(graph.nodes[reaction.id], reaction.id):
            split = reaction.id.endswith("_rev") or reaction.id.endswith("_fwd")
            reaction.bounds = (0.0, 1000.0) if split else (-1000.0, 1000.0)


def check_needed_biomass_metabolites(graph: nx.DiGraph, eps: float = GROWTH_EPS) -> dict:
    """FBA growth on all uptakes, and which biomass precursors can be made one at a time.

    Parameters
    ----------
    graph : networkx.DiGraph
        Bipartite graph (`percfba.model.model_to_graph` format).
    eps : float, default GROWTH_EPS
        Fluxes at or below this count as zero.

    Returns
    -------
    dict
        "bio_node" (biomass reaction node), "needed" (precursor ids), "made", "missing",
        "growth" (1/h, 0 if below eps) and "active_rxns" (internal reactions carrying flux).
    """
    biomass = _objective_node(graph)
    needed = sorted(graph.predecessors(biomass))
    model = graph_to_model(graph)
    _open_uptakes(model, graph)

    solution = model.optimize()
    growth = (float(solution.objective_value)
              if solution.status == "optimal" and solution.objective_value > eps else 0.0)
    active = {
        r.id for r in model.reactions
        if growth > eps and r.id in graph and graph.nodes[r.id]["kind"] == "internal"
        and abs(solution.fluxes[r.id]) > eps
    }
    if "ATPM" in model.reactions:
        model.reactions.get_by_id("ATPM").lower_bound = 0.0

    made, missing = [], []
    for precursor in needed:
        with model:
            demand = model.add_boundary(model.metabolites.get_by_id(precursor), type="demand")
            model.objective = demand
            flux = float(model.slim_optimize(error_value=0.0) or 0.0)
            (made if not np.isnan(flux) and flux > eps else missing).append(precursor)
    return {"bio_node": biomass, "needed": needed, "made": made, "missing": missing,
            "growth": growth, "active_rxns": active}


def figure_data(graph: nx.DiGraph, positions: dict, nodes: Sequence[str],
                protect: Sequence[str] = PROTECT_IML, biomass: bool = True) -> dict:
    """Arrays Fig. 7 draws for `graph`, indexed like `nodes`.

    Positions, undirected edges (pairs of node indices), flow-zone, reachability and
    objective masks, and with `biomass` (runs FBA) the biomass-precursor masks, growth and
    the ids of missing precursors.

    Parameters
    ----------
    graph : networkx.DiGraph
        Real or rewired network.
    positions : dict
        Node id -> (x, y), shared by the real and rewired drawings.
    nodes : sequence of str
        Node order of every returned array.
    protect : sequence of str, default PROTECT_IML
        Protected reactions for the reachability expansion.
    biomass : bool, default True
        Also run FBA for the biomass-precursor checks.

    Returns
    -------
    dict
        Arrays keyed as in data/random_structure_<model>.npz without the real_/rand_ prefix.
    """
    index = {n: i for i, n in enumerate(nodes)}

    def mask(members: Iterable[str]) -> np.ndarray:
        selected = np.zeros(len(nodes), dtype=bool)
        selected[[index[n] for n in members]] = True
        return selected

    undirected = graph.to_undirected()
    data = {"pos": np.array([positions[n] for n in nodes]),
            "edges": np.array([(index[u], index[v]) for u, v in undirected.edges()], dtype=np.int32)}
    zones = flow_zones(graph)
    for zone in FIG_ZONES:
        data[f"zone_{zone}"] = mask(zones[zone])
        data[f"pct_{zone}"] = 100 * len(zones[zone]) / graph.number_of_nodes()
    reach = step_by_step_reachability(graph, protect=protect)
    for key in ("inputs", "reachable", "stuck"):
        data[f"reach_{key}"] = mask(reach[key])
    data["reach_pct"], data["stuck_mets"] = reach["reach_pct"], reach["stuck_mets_count"]
    data["objective"] = mask(_objective_nodes(graph))
    if biomass:
        info = check_needed_biomass_metabolites(graph)
        blocked = {r for m in info["missing"] for r in graph.predecessors(m)}
        data.update(bio_made=mask(info["made"]), bio_missing=mask(info["missing"]),
                    bio_needed=mask(info["needed"]), bio_active=mask(info["active_rxns"]),
                    bio_blocked=mask(blocked), growth=info["growth"])
        data["missing_ids"] = [nodes[i] for i in np.flatnonzero(data["bio_missing"])]
    return data


# ---------------------------------------------------------------- growth failure classes
def _growth(model, eps: float) -> float:
    """slim_optimize, with NaN and values at or below eps counted as 0."""
    value = float(model.slim_optimize(error_value=0.0) or 0.0)
    return 0.0 if np.isnan(value) or value <= eps else value


def _count_unproducible(model, needed: Sequence[str], sinks: dict, eps: float) -> int:
    """Precursors in `needed` that no flux can drain, tested one sink at a time.

    The biomass objective must already be switched off. Each sink is opened, maximized and
    closed again; a precursor without a sink (not in the model) counts as unproducible."""
    n_missing = 0
    for precursor in needed:
        if precursor not in sinks:
            n_missing += 1
            continue
        sink = sinks[precursor]
        sink.upper_bound = 1000.0
        model.solver.objective.set_linear_coefficients({sink.forward_variable: 1.0})
        if _growth(model, eps) <= eps:
            n_missing += 1
        model.solver.objective.set_linear_coefficients({sink.forward_variable: 0.0})
        sink.upper_bound = 0.0
    return n_missing


def _add_closed_sinks(model, needed: Sequence[str]) -> dict:
    """A closed sink reaction for every precursor in the model; precursor id -> reaction."""
    import cobra

    sinks = {}
    for precursor in needed:
        if precursor in model.metabolites:
            sink = cobra.Reaction(f"_SINK_{precursor}", lower_bound=0.0, upper_bound=0.0)
            sink.add_metabolites({model.metabolites.get_by_id(precursor): -1.0})
            sinks[precursor] = sink
    model.add_reactions(list(sinks.values()))
    return sinks


def classify_one(base: nx.DiGraph, protect: Sequence[str], seed: int, biomass: str,
                 needed: Sequence[str], eps: float = GROWTH_EPS) -> dict:
    """Rewire `base` with `seed` and classify why the result does or does not grow.

    Steady state (Sv = 0) first: growth on all uptakes. If it fails, the steady-state
    constraint is relaxed to Sv <= 0 (metabolites may accumulate). Growth then means the
    network failed only because it could not dispose of waste; no growth means some
    precursor has no production path. Precursors that cannot be drained are counted in
    each regime that fails.

    Parameters
    ----------
    base : networkx.DiGraph
        The real network's graph, rewired by `seed`.
    protect : sequence of str
        Reactions left out of the rewiring (ATPM, biomass).
    seed : int
        Rewiring seed.
    biomass : str
        Biomass reaction node id.
    needed : sequence of str
        Biomass precursor ids.
    eps : float, default GROWTH_EPS
        Fluxes at or below this count as zero.

    Returns
    -------
    dict
        The record stored per seed: seed, plain_cat (an `OUTCOME_CATS` entry), mu_strict
        (growth at Sv = 0, 1/h), missing_strict, missing_paths_only and n_prec.
    """
    randomized = randomize_graph(base, protect=protect, seed=seed)
    model = graph_to_model(randomized)
    _open_uptakes(model, randomized)
    biomass_reaction = model.reactions.get_by_id(biomass)
    mu_strict = _growth(model, eps)
    if "ATPM" in model.reactions:
        model.reactions.get_by_id("ATPM").lower_bound = 0.0
    sinks = _add_closed_sinks(model, needed)

    missing_strict = 0
    if mu_strict <= eps:
        model.solver.objective.set_linear_coefficients({biomass_reaction.forward_variable: 0.0})
        missing_strict = _count_unproducible(model, needed, sinks, eps)
        model.solver.objective.set_linear_coefficients({biomass_reaction.forward_variable: 1.0})

    for metabolite in model.metabolites:          # Sv = 0 becomes Sv <= 0
        model.constraints[metabolite.id].ub = None
    mu_ignore_waste = _growth(model, eps)

    missing_paths_only = 0
    if mu_ignore_waste <= eps:
        model.solver.objective.set_linear_coefficients({biomass_reaction.forward_variable: 0.0})
        missing_paths_only = _count_unproducible(model, needed, sinks, eps)

    if mu_strict > eps:
        category = OUTCOME_CATS[0]
    elif mu_ignore_waste > eps:
        category = OUTCOME_CATS[1]
    else:
        category = OUTCOME_CATS[2]
    return {"seed": seed, "plain_cat": category, "mu_strict": mu_strict,
            "missing_strict": missing_strict, "missing_paths_only": missing_paths_only,
            "n_prec": len(needed)}


def classify_randomized_runs(base: nx.DiGraph, protect: Sequence[str], seeds: Sequence[int],
                             eps: float = GROWTH_EPS,
                             log: Callable[[str], None] | None = None) -> list[dict]:
    """`classify_one` for each seed.

    Parameters
    ----------
    base : networkx.DiGraph
        The real network's graph.
    protect : sequence of str
        Reactions left out of the rewiring.
    seeds : sequence of int
        Rewiring seeds.
    eps : float, default GROWTH_EPS
        Fluxes at or below this count as zero.
    log : callable, optional
        Progress printer.

    Returns
    -------
    list of dict
        One `classify_one` record per seed.
    """
    biomass = _objective_node(base)
    needed = sorted(base.predecessors(biomass))
    progress = Progress(len(seeds), "seeds", log)
    records = []
    for seed in seeds:
        records.append(classify_one(base, protect, seed, biomass, needed, eps))
        progress.step()
    return records


def classify_chunk(model_id: str, base: nx.DiGraph, seeds: Sequence[int]) -> list[dict]:
    """classify_randomized_runs for `seeds`, silently, for one child process of percfba.run.

    Every seed leaves ~3-5 MB of native cobra/optlang/Gurobi memory behind (iML1515;
    gc.collect() and disposing the Gurobi model do not free it), and only a process exit
    returns it to the OS. Defined here, not in percfba.run, so it pickles by module name.

    Parameters
    ----------
    model_id : str
        "textbook" or "iML1515", selects the protected reactions.
    base : networkx.DiGraph
        The real network's graph.
    seeds : sequence of int
        This chunk's rewiring seeds.

    Returns
    -------
    list of dict
        One `classify_one` record per seed.
    """
    return classify_randomized_runs(base, protect=PROTECT[model_id], seeds=[int(s) for s in seeds])
