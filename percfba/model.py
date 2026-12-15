"""Load a COBRA model, split its reactions into classes, set media and test growth.

`load` returns a `ModelSetup`: the model on the complete medium (every exchange open) with
its internal reactions, exchanges and reference minimal medium. `model_to_graph` turns a
model into the bipartite metabolite-reaction graph that the mean-field and network code
use. The growth tests (`grows_without`, `grows_with_nutrients`) run one FBA each.

Reads the textbook model from cobra's bundled copy and every other model from BiGG
(network download). Writes nothing. cobra is imported inside the functions that need it,
so figure scripts can import this module without cobra.
"""
from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Callable, Iterable

import networkx as nx

EPS = 1e-6        # growth threshold: biomass flux > EPS counts as growth
UPTAKE = -10.0    # lower bound of an open exchange (mmol/gDW/h)


@dataclass
class ModelSetup:
    """A COBRA model on the complete medium, with its reaction classes. Built by `load`.

    Attributes
    ----------
    model : cobra.Model
        The model, on the complete medium (every exchange open for uptake).
    model_id : str
        "textbook" or a BiGG id such as "iML1515".
    ref_medium : dict of str to float
        The model's own (glucose minimal) medium: exchange id -> uptake bound.
    exchanges : list of str
        Exchange reaction ids (M of them).
    objective_ids : set of str
        Objective (biomass) reaction ids.
    protected : set of str
        Reactions never removed: boundary, objective, ATPM and biomass.
    internal : list of str
        Removable reactions (N of them), in model order.
    """
    model: object               # cobra.Model, on the complete medium
    model_id: str               # "textbook" or a BiGG id such as "iML1515"
    ref_medium: dict            # the model's own (glucose minimal) medium: exchange id -> uptake
    exchanges: list[str]        # exchange reaction ids (M of them)
    objective_ids: set[str]     # objective (biomass) reaction ids
    protected: set[str]         # never removed: boundary, objective, ATPM and biomass reactions
    internal: list[str]         # removable reactions (N of them), in model order


def model_to_graph(model) -> nx.DiGraph:
    """Bipartite directed graph of a COBRA model.

    Nodes are metabolites (bipartite=0) and reactions (bipartite=1). Edges run
    metabolite -> reaction for substrates and reaction -> metabolite for products, with the
    absolute stoichiometric coefficient as 'coef'. A reversible reaction R becomes two
    irreversible nodes, R_fwd and R_rev (products and substrates swapped). Reaction nodes
    carry their bounds, objective coefficient, source reaction id and a 'kind'
    ("exchange", "objective" or "internal"), so the graph alone can rebuild the model.

    Parameters
    ----------
    model : cobra.Model
        Any COBRA model; its current bounds are stored on the reaction nodes.

    Returns
    -------
    networkx.DiGraph
        The bipartite graph.
    """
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
            directions = [(f"{r.id}_fwd", stoich, (0, r.upper_bound), r.objective_coefficient),
                      (f"{r.id}_rev", {m: -c for m, c in stoich.items()}, (0, -r.lower_bound), 0)]
        else:
            directions = [(r.id, stoich, r.bounds, r.objective_coefficient)]

        for node, st, (lb, ub), obj in directions:
            G.add_node(node, bipartite=1, kind=kind, source=r.id, name=r.name,
                       lb=lb, ub=ub, objective=obj)
            for met, c in st.items():
                edge = (met, node) if c < 0 else (node, met)
                G.add_edge(*edge, coef=abs(c))
    return G


def reaction_nodes(G: nx.DiGraph, kind: str | None = None) -> list[str]:
    """Reaction node ids in graph order, optionally only those of one kind.

    Parameters
    ----------
    G : networkx.DiGraph
        Graph from `model_to_graph`.
    kind : {"exchange", "objective", "internal"}, optional
        Keep only reaction nodes of this kind. Defaults to every reaction node.

    Returns
    -------
    list of str
        Reaction node ids (R, or R_fwd / R_rev for reversible reactions).
    """
    return [n for n, attrs in G.nodes(data=True)
            if attrs["bipartite"] == 1 and (kind is None or attrs["kind"] == kind)]


def _download_bigg(model_id: str, timeout: float = 120, retries: int = 3,
                   log: Callable[[str], None] = print):
    """Download a model from BiGG, retrying after network errors (10 s apart)."""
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


def load(model_id: str, timeout: float = 120, retries: int = 3,
         log: Callable[[str], None] = print) -> ModelSetup:
    """Load a model and put it on the complete medium (notebook cell B0). Runs no FBA.

    Parameters
    ----------
    model_id : str
        "textbook" (cobra's bundled E. coli core) or a BiGG id such as "iML1515".
    timeout : float, default 120
        Seconds per BiGG download attempt.
    retries : int, default 3
        BiGG download attempts.
    log : callable, default print
        Where download errors are reported.

    Returns
    -------
    ModelSetup
        The model on the complete medium, with its reaction classes.
    """
    import cobra

    if model_id == "textbook":
        model = cobra.io.load_model("textbook")
    else:
        model = _download_bigg(model_id, timeout=timeout, retries=retries, log=log)

    model.solver.configuration.tolerances.feasibility = 1e-9   # as the cached sweeps used

    ref_medium = dict(model.medium)
    exchanges = [r.id for r in model.exchanges]
    objective_ids = {r.id for r in model.reactions if r.objective_coefficient != 0}
    protected = ({r.id for r in model.boundary} | objective_ids
                 | {r.id for r in model.reactions if r.id.startswith(("ATPM", "BIOMASS", "Biomass"))})
    internal = [r.id for r in model.reactions if r.id not in protected]

    set_complete_medium(model, exchanges)
    return ModelSetup(model=model, model_id=model_id, ref_medium=ref_medium,
                           exchanges=exchanges, objective_ids=objective_ids,
                           protected=protected, internal=internal)


def set_complete_medium(model, exchanges: Iterable[str]) -> None:
    """Richness f = 1: open every exchange for uptake (secretion is always allowed).

    Parameters
    ----------
    model : cobra.Model
        Changed in place: each exchange's lower bound becomes `UPTAKE`.
    exchanges : iterable of str
        Exchange reaction ids.
    """
    for rid in exchanges:
        model.reactions.get_by_id(rid).lower_bound = UPTAKE


def grows_without(model, removed: Iterable[str]) -> bool:
    """One FBA: does the model grow with the reactions in `removed` knocked out?

    Parameters
    ----------
    model : cobra.Model
        Model with its medium set; restored on return.
    removed : iterable of str
        Reaction ids to knock out.

    Returns
    -------
    bool
        True if the optimal growth exceeds `EPS`.
    """
    with model:
        for rid in removed:
            model.reactions.get_by_id(rid).bounds = (0, 0)
        return model.slim_optimize(error_value=0.0) > EPS


def grows_with_nutrients(model, open_ids: Iterable[str], exchanges: Iterable[str]) -> bool:
    """One FBA: does the model grow with only the exchanges in `open_ids` open for uptake?

    Parameters
    ----------
    model : cobra.Model
        Model; its bounds are restored on return.
    open_ids : iterable of str
        Exchanges open for uptake.
    exchanges : iterable of str
        All exchange ids; those not in `open_ids` are closed for uptake.

    Returns
    -------
    bool
        True if the optimal growth exceeds `EPS`.
    """
    open_ids = set(open_ids)
    with model:
        for rid in exchanges:
            model.reactions.get_by_id(rid).lower_bound = UPTAKE if rid in open_ids else 0.0
        return model.slim_optimize(error_value=0.0) > EPS
