"""COBRA model -> bipartite graph, reaction classes and media (notebook cells 1, B0, graph cell).

Copied from MOCS1_Project_Percolation_Sims_{ECcore,iML}.ipynb. The only changes:
notebook globals (`exchanges`) became arguments, and `load()` wraps the B0 cell.
`load()` runs no FBA (B0's `slim_optimize()` printout is left out).

cobra is imported inside `load()`, so figure scripts can import this module without it.
"""
from __future__ import annotations

import time
from types import SimpleNamespace

import networkx as nx

# ---------------------------------------------------------------- cell 1
EPS = 1e-6        # growth threshold (biomass flux > EPS counts as growth)
UPTAKE = -10.0    # lower bound of an open exchange


# ---------------------------------------------------------------- graph cell
# cobra model -> networkx bipartite graph
# Nodes:  metabolites (bipartite=0) and reactions (bipartite=1).
# Edges:  metabolite -> reaction for substrates, reaction -> metabolite for
#         products, with the |stoichiometric coefficient| stored as 'coef'.
# Reaction nodes carry their bounds, objective coefficient and a 'kind'
# ("exchange", "objective" or "internal"), so the graph alone is enough to
# rebuild a cobra model later. A reversible reaction R becomes two
# irreversible nodes, R_fwd and R_rev (the reverse direction, products and
# substrates swapped).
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


# ---------------------------------------------------------------- B0
def _download_bigg(model_id, timeout=120, retries=3, log=print):
    """iML1515 etc. from BiGG (B0's httpx download, plus a timeout and retries:
    these change only the download, not the model)."""
    import httpx
    from cobra.io.web.load import get_model_from_gzip_sbml

    url = f"https://bigg.ucsd.edu/static/models/{model_id}.xml.gz"
    for attempt in range(retries):
        try:
            response = httpx.get(url, verify=False, follow_redirects=True, timeout=timeout)
            response.raise_for_status()
            break
        except httpx.HTTPError as e:
            log(f"download attempt {attempt + 1} failed: {e!r}")
            if attempt == retries - 1:
                raise
            time.sleep(10)
    return get_model_from_gzip_sbml(response.content)


def load(model_id, timeout=120, retries=3, log=print):
    """B0: model, reaction classes, media. Leaves the model on the complete medium.

    "textbook" comes from cobra's bundled models (ECcore notebook), anything else
    from BiGG (iML notebook). Returns a namespace with model, model_id, ref_medium,
    exchanges, objective_ids, protected, internal.
    """
    import cobra

    if model_id == "textbook":
        model = cobra.io.load_model("textbook")
    else:
        model = _download_bigg(model_id, timeout=timeout, retries=retries, log=log)

    model.solver.configuration.tolerances.feasibility = 1e-9

    ref_medium = dict(model.medium)     # glucose minimal medium (reference)
    exchanges = [r.id for r in model.exchanges]
    objective_ids = {r.id for r in model.reactions if r.objective_coefficient != 0}
    protected = ({r.id for r in model.boundary} | objective_ids
                 | {r.id for r in model.reactions if r.id.startswith(("ATPM", "BIOMASS", "Biomass"))})
    internal = [r.id for r in model.reactions if r.id not in protected]

    set_complete_medium(model, exchanges)
    return SimpleNamespace(model=model, model_id=model_id, ref_medium=ref_medium,
                           exchanges=exchanges, objective_ids=objective_ids,
                           protected=protected, internal=internal)


def set_complete_medium(m, exchanges):
    """f = 1: every exchange open for uptake (secretion always allowed)."""
    for rid in exchanges:
        m.reactions.get_by_id(rid).lower_bound = UPTAKE


def grows_without(m, off):
    """FBA viability with the reactions in `off` knocked out (both directions)."""
    with m:
        for rid in off:
            m.reactions.get_by_id(rid).bounds = (0, 0)
        return m.slim_optimize(error_value=0.0) > EPS


def grows_with_nutrients(m, open_ids, exchanges):
    """FBA viability with only `open_ids` exchanges open for uptake."""
    open_ids = set(open_ids)
    with m:
        for rid in exchanges:
            m.reactions.get_by_id(rid).lower_bound = UPTAKE if rid in open_ids else 0.0
        return m.slim_optimize(error_value=0.0) > EPS
