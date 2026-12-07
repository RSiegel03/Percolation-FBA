"""Degree-preserving rewiring and the structure checks of the random-network comparison.

Copied verbatim from MOCS1_Project_Random_Network_Comparisons.ipynb (cell 0: rewiring,
graph -> cobra model, layout; cell 2: flow zones, step-by-step reachability, biomass
precursor check). Each block is marked with its source cell. Only the imports changed.
`model_to_graph` / `reaction_nodes` are the same as in percfba.model and are imported from there.

cobra is imported inside the functions that need it, so the graph-only code runs without it.
"""
from __future__ import annotations

import random
from collections import deque

import networkx as nx
import numpy as np

from percfba.model import model_to_graph, reaction_nodes  # noqa: F401  (same code as cell 0)

# cell 0: PROTECT_IML
PROTECT_IML = ("ATPM", "BIOMASS_Ec_iML1515_WT_75p37M")

# cell 0: BASIC_HELPERS
BASIC_HELPERS = {
    "atp", "adp", "amp", "nad", "nadh", "nadp", "nadph",
    "h2o", "h", "pi", "ppi", "coa", "fad", "fadh2", "q8", "q8h2",
}


# cell 0: randomize_graph
def randomize_graph(G, n_swaps=None, protect=(), seed=None):
    rng = random.Random(seed)
    H = G.copy()
    movable = sorted(set(reaction_nodes(H, "internal")) - set(protect))
    subs = [(m, r) for r in movable for m in H.predecessors(r)]
    prods = [(r, m) for r in movable for m in H.successors(r)]
    n_swaps = n_swaps or 10 * (len(subs) + len(prods))
    done = tries = 0
    while done < n_swaps and tries < 100 * n_swaps:
        tries += 1
        is_sub = rng.random() < len(subs) / (len(subs) + len(prods))
        pool = subs if is_sub else prods
        i, j = rng.sample(range(len(pool)), 2)
        (r1, m1), (r2, m2) = [(e[1], e[0]) if is_sub else e for e in (pool[i], pool[j])]
        if m1 == m2 or any(H.has_edge(r, m) or H.has_edge(m, r) for r, m in ((r1, m2), (r2, m1))):
            continue
        c1, c2 = H.edges[pool[i]]["coef"], H.edges[pool[j]]["coef"]
        H.remove_edges_from([pool[i], pool[j]])
        new_i, new_j = ((m2, r1), (m1, r2)) if is_sub else ((r1, m2), (r2, m1))
        H.add_edge(*new_i, coef=c1)
        H.add_edge(*new_j, coef=c2)
        pool[i], pool[j] = new_i, new_j
        done += 1
    return H


# cell 0: graph_to_model
def graph_to_model(G):
    import cobra as cb

    mdl = cb.Model(G.graph.get("name", "graph_model"))
    mdl.add_metabolites([
        cb.Metabolite(n, name=d["name"], compartment=d["compartment"], formula=d["formula"])
        for n, d in G.nodes(data=True) if d["bipartite"] == 0 and G.degree(n) > 0
    ])
    rxns = []
    for n in reaction_nodes(G):
        d = G.nodes[n]
        r = cb.Reaction(n, name=d["name"], lower_bound=d["lb"], upper_bound=d["ub"])
        stoich = {mdl.metabolites.get_by_id(m): -G.edges[m, n]["coef"] for m in G.predecessors(n)}
        for m in G.successors(n):
            met = mdl.metabolites.get_by_id(m)
            stoich[met] = stoich.get(met, 0.0) + G.edges[n, m]["coef"]
        r.add_metabolites(stoich)
        rxns.append(r)
    mdl.add_reactions(rxns)
    for n in reaction_nodes(G):
        if G.nodes[n]["objective"]:
            mdl.reactions.get_by_id(n).objective_coefficient = G.nodes[n]["objective"]
    mdl.objective_direction = G.graph.get("objective_direction", "max")
    return mdl


# cell 0: distributed_spring_layout
def distributed_spring_layout(G, seed=42, iterations=50):
    U = G.to_undirected()
    for u, v in U.edges():
        U[u][v]["w_vis"] = 1.0 / np.sqrt(max(U.degree(u) * U.degree(v), 1))
    k_opt = 2.2 / np.sqrt(U.number_of_nodes())
    return nx.spring_layout(U, k=k_opt, weight="w_vis", iterations=iterations, seed=seed)


# cell 2: _multi_source_reach
def _multi_source_reach(G, sources):
    seen = set(sources)
    q = deque(sources)
    while q:
        u = q.popleft()
        for v in G.successors(u):
            if v not in seen:
                seen.add(v)
                q.append(v)
    return seen


# cell 2: flow_zones
def flow_zones(G):
    scc = max(nx.strongly_connected_components(G), key=len)
    sinks = _multi_source_reach(G, scc) - scc
    sources = _multi_source_reach(G.reverse(copy=False), scc) - scc
    isolated = set(G.nodes()) - scc - sources - sinks
    return {"scc": scc, "source": sources, "sink": sinks, "isolated": isolated}


# cell 2: step_by_step_reachability
def step_by_step_reachability(G, protect=PROTECT_IML):
    mets = [n for n, d in G.nodes(data=True) if d["bipartite"] == 0]
    starting_inputs, ex_rxns = set(), set()
    for n, d in G.nodes(data=True):
        if d["bipartite"] == 1 and d["kind"] == "exchange" and d.get("source", n).startswith("EX_"):
            ex_rxns.add(n)
            starting_inputs |= set(G.predecessors(n)) | set(G.successors(n))
    for m in mets:
        if (m.rsplit("_", 1)[0] if "_" in m else m) in BASIC_HELPERS:
            starting_inputs.add(m)

    prot = set(protect)
    cand_rxns = [
        n for n, d in G.nodes(data=True)
        if d["bipartite"] == 1 and d["kind"] == "internal"
        and n not in prot and d.get("source", n) not in prot and d.get("ub", 1000.0) > 0
    ]
    reached_mets, active_rxns, changed = set(starting_inputs), set(), True
    while changed:
        changed = False
        for r in cand_rxns:
            if r not in active_rxns and all(m in reached_mets for m in G.predecessors(r)):
                active_rxns.add(r)
                for p in G.successors(r):
                    if p not in reached_mets:
                        reached_mets.add(p)
                        changed = True

    stuck_mets = set(mets) - reached_mets
    return {
        "inputs": starting_inputs | ex_rxns,
        "reachable": (reached_mets - starting_inputs) | active_rxns,
        "stuck": stuck_mets | (set(cand_rxns) - active_rxns),
        "reach_pct": 100.0 * len(reached_mets) / max(len(mets), 1),
        "stuck_mets_count": len(stuck_mets),
    }


# cell 2: check_needed_biomass_metabolites
def check_needed_biomass_metabolites(G, eps=1e-6):
    bio_node = [n for n, d in G.nodes(data=True) if d["bipartite"] == 1 and d["kind"] == "objective"][0]
    needed = sorted(G.predecessors(bio_node))
    m_fba = graph_to_model(G)
    for rxn in m_fba.reactions:
        nd = G.nodes[rxn.id]
        if nd["kind"] == "exchange" and nd.get("source", rxn.id).startswith("EX_"):
            rxn.bounds = (0.0, 1000.0) if (rxn.id.endswith("_rev") or rxn.id.endswith("_fwd")) else (-1000.0, 1000.0)

    sol = m_fba.optimize()
    growth = float(sol.objective_value) if sol.status == "optimal" and sol.objective_value > eps else 0.0
    active_rxns = {
        r.id for r in m_fba.reactions
        if growth > eps and r.id in G and G.nodes[r.id]["kind"] == "internal" and abs(sol.fluxes[r.id]) > eps
    }
    if "ATPM" in m_fba.reactions:
        m_fba.reactions.get_by_id("ATPM").lower_bound = 0.0

    made, missing = [], []
    for p in needed:
        with m_fba:
            dm = m_fba.add_boundary(m_fba.metabolites.get_by_id(p), type="demand")
            m_fba.objective = dm
            val = float(m_fba.slim_optimize(error_value=0.0) or 0.0)
            if not np.isnan(val) and val > eps:
                made.append(p)
            else:
                missing.append(p)
    return {"bio_node": bio_node, "needed": needed, "made": made, "missing": missing, "growth": growth, "active_rxns": active_rxns}
