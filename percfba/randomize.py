"""Degree-preserving rewiring and the structure checks of the random-network comparison.

Copied verbatim from MOCS1_Project_Random_Network_Comparisons.ipynb (cell 0: rewiring,
graph -> cobra model, layout; cell 2: flow zones, step-by-step reachability, biomass
precursor check; cell 4: OUTCOME_CATS and classify_randomized_runs, the per-seed failure
classification behind random_ensemble_1000.npz). Each block is marked with its source cell.
Only the imports changed, except where a block says otherwise.
`model_to_graph` / `reaction_nodes` are the same as in percfba.model and are imported from there.

cobra is imported inside the functions that need it, so the graph-only code runs without it.
"""
from __future__ import annotations

import random
from collections import deque

import networkx as nx
import numpy as np

from percfba.model import model_to_graph, reaction_nodes  # noqa: F401  (same code as cell 0)
from percfba.progress import Progress

# cell 0: PROTECT_IML. PROTECT_CORE is the same choice for E. coli core (its ATPM and biomass
# reactions; the cell used ("ATPM",), which rewires identically: objective nodes never move).
PROTECT_IML = ("ATPM", "BIOMASS_Ec_iML1515_WT_75p37M")
PROTECT_CORE = ("ATPM", "Biomass_Ecoli_core")
PROTECT = {"textbook": PROTECT_CORE, "iML1515": PROTECT_IML}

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


# Per-node data of the Random_Network_Comparisons cell 2 figure (fig07), moved here from
# the former scripts/compute_random_structure.py: node classes for every panel plus the summary numbers.
FIG_ZONES = ("scc", "source", "sink", "isolated")


def figure_data(G, pos, nodes, protect=PROTECT_IML, biomass=True):
    """Arrays fig07 draws for graph G: positions, undirected edges (node indices), flow-zone,
    reachability and (with `biomass`, which runs FBA) biomass-precursor masks over `nodes`."""
    idx = {n: i for i, n in enumerate(nodes)}

    def mask(members):
        a = np.zeros(len(nodes), dtype=bool)
        a[[idx[n] for n in members]] = True
        return a

    U = G.to_undirected()
    d = {"pos": np.array([pos[n] for n in nodes]),
         "edges": np.array([(idx[u], idx[v]) for u, v in U.edges()], dtype=np.int32)}
    z = flow_zones(G)
    for k in FIG_ZONES:
        d[f"zone_{k}"] = mask(z[k])
        d[f"pct_{k}"] = 100 * len(z[k]) / G.number_of_nodes()
    r = step_by_step_reachability(G, protect=protect)
    for k in ("inputs", "reachable", "stuck"):
        d[f"reach_{k}"] = mask(r[k])
    d["reach_pct"], d["stuck_mets"] = r["reach_pct"], r["stuck_mets_count"]
    d["objective"] = mask([n for n, dd in G.nodes(data=True)
                           if dd["bipartite"] == 1 and dd["kind"] == "objective"])
    if biomass:
        info = check_needed_biomass_metabolites(G)
        blocked = {rp for m in info["missing"] for rp in G.predecessors(m)}
        d.update(bio_made=mask(info["made"]), bio_missing=mask(info["missing"]),
                 bio_needed=mask(info["needed"]), bio_active=mask(info["active_rxns"]),
                 bio_blocked=mask(blocked), growth=info["growth"])
        d["missing_ids"] = [nodes[i] for i in np.flatnonzero(d["bio_missing"])]
    return d


# cell 0 loaded iML1515 from SysBioChalmers/ecModels (eciML1515/model/iML1515.xml). Decision D7:
# every iML1515 load now uses BiGG (percfba.network_stats.load_graph); both sources give the
# same structure statistics (5,252 nodes). The old `load_iml` / `IML_URL` were removed.


# cell 4: OUTCOME_CATS (index order = SAVED_1000_CAT_IDX = random_ensemble_1000.npz *_cat)
OUTCOME_CATS = [
    "Grows (Sv = 0 satisfied)",
    "Fails Sv = 0 Only (Waste Buildup)",
    "Fails Missing Path (Unreachable)",
]


# cell 4: classify_randomized_runs. Changes from the cell: it returns the list of records
# (the cell wrapped them in a pandas DataFrame), progress goes through `log`, and `seeds`
# (default range(n_runs), as in the cell) lets a run be split into chunks.
def classify_randomized_runs(G_base, protect, n_runs=5, label="", eps=1e-6, seeds=None, log=print):
    import cobra as cb

    bio_id = [n for n, d in G_base.nodes(data=True) if d["bipartite"] == 1 and d["kind"] == "objective"][0]
    needed = sorted(G_base.predecessors(bio_id))
    records = []
    seeds = range(n_runs) if seeds is None else seeds
    prog = Progress(len(seeds), f"[{label}] seeds", log if label else None)

    for seed in seeds:
        G_r = randomize_graph(G_base, protect=protect, seed=seed)
        m = graph_to_model(G_r)
        for rxn in m.reactions:
            nd = G_r.nodes[rxn.id]
            if nd["kind"] == "exchange" and nd.get("source", rxn.id).startswith("EX_"):
                rxn.bounds = (0.0, 1000.0) if (rxn.id.endswith("_rev") or rxn.id.endswith("_fwd")) else (-1000.0, 1000.0)

        bio_rxn = m.reactions.get_by_id(bio_id)
        mu_strict = float(m.slim_optimize(error_value=0.0) or 0.0)
        if np.isnan(mu_strict) or mu_strict <= eps:
            mu_strict = 0.0

        if "ATPM" in m.reactions:
            m.reactions.get_by_id("ATPM").lower_bound = 0.0

        sinks, sink_rxns = {}, []
        for p in needed:
            if p in m.metabolites:
                r_sk = cb.Reaction(f"_SINK_{p}", lower_bound=0.0, upper_bound=0.0)
                r_sk.add_metabolites({m.metabolites.get_by_id(p): -1.0})
                sink_rxns.append(r_sk)
                sinks[p] = r_sk
        m.add_reactions(sink_rxns)

        missing_strict = 0
        if mu_strict <= eps:
            m.solver.objective.set_linear_coefficients({bio_rxn.forward_variable: 0.0})
            for p in needed:
                if p not in sinks:
                    missing_strict += 1
                    continue
                sk = sinks[p]
                sk.upper_bound = 1000.0
                m.solver.objective.set_linear_coefficients({sk.forward_variable: 1.0})
                v = float(m.slim_optimize(error_value=0.0) or 0.0)
                if np.isnan(v) or v <= eps:
                    missing_strict += 1
                m.solver.objective.set_linear_coefficients({sk.forward_variable: 0.0})
                sk.upper_bound = 0.0
            m.solver.objective.set_linear_coefficients({bio_rxn.forward_variable: 1.0})

        for met in m.metabolites:
            m.constraints[met.id].ub = None
        mu_ignore_waste = float(m.slim_optimize(error_value=0.0) or 0.0)
        if np.isnan(mu_ignore_waste) or mu_ignore_waste <= eps:
            mu_ignore_waste = 0.0

        missing_paths_only = 0
        if mu_ignore_waste <= eps:
            m.solver.objective.set_linear_coefficients({bio_rxn.forward_variable: 0.0})
            for p in needed:
                if p not in sinks:
                    missing_paths_only += 1
                    continue
                sk = sinks[p]
                sk.upper_bound = 1000.0
                m.solver.objective.set_linear_coefficients({sk.forward_variable: 1.0})
                v = float(m.slim_optimize(error_value=0.0) or 0.0)
                if np.isnan(v) or v <= eps:
                    missing_paths_only += 1
                m.solver.objective.set_linear_coefficients({sk.forward_variable: 0.0})
                sk.upper_bound = 0.0

        if mu_strict > eps:
            cat = "Grows (Sv = 0 satisfied)"
        elif mu_ignore_waste > eps:
            cat = "Fails Sv = 0 Only (Waste Buildup)"
        else:
            cat = "Fails Missing Path (Unreachable)"

        records.append({
            "seed": seed,
            "plain_cat": cat,
            "mu_strict": mu_strict,
            "missing_strict": missing_strict,
            "missing_paths_only": missing_paths_only,
            "n_prec": len(needed),
        })
        prog.step()
    return records


def classify_chunk(model_id, G_base, seeds):
    """classify_randomized_runs for `seeds`, silently. percfba.run calls it in a fresh child
    process per chunk: every seed leaves ~3-5 MB of native cobra/optlang/Gurobi memory behind
    (iML1515; gc.collect() and disposing the Gurobi model do not free it), and only a process
    exit returns it to the OS. Defined here, not in percfba.run, so it pickles by module name."""
    return classify_randomized_runs(G_base, protect=PROTECT[model_id], seeds=[int(s) for s in seeds],
                                    log=None)
