"""Structure statistics of the metabolic network (paper §4.1 and Table 2), real or randomized.

All statistics are computed from the bipartite graph of `percfba.model.model_to_graph`,
built from the model with its bounds as loaded (no medium change: opening the exchanges
would split more reactions into _fwd/_rev halves and change the node counts).

Definitions (the ones that reproduce the paper's §4.1 numbers):
  nodes, metabolites, reaction nodes (reversible reactions count twice), edges
  density              E / (2 M R), the fraction of possible directed bipartite edges
  mean degree          2E / N over all nodes
  reversible share     reversible internal reactions / internal reactions, where internal
                       means neither exchange nor objective (kind == "internal")
  in/out               mean in- and out-degree of internal reaction nodes
                       (substrates and products per reaction direction)
  metabolite degree    mean and SD (ddof = 0) of metabolite in + out degree
  WCC                  share of nodes in the largest weakly connected component
  flow zones           percfba.randomize.flow_zones (SCC / source / sink / isolated)
  path length          mean shortest-path length and diameter of the undirected graph,
                       over all sources (exact, default) or `n_sources` sampled with
                       random.Random(seed).sample(list(G.nodes), n_sources)

`structure_row` adds step-by-step reachability; `python -m percfba.run random-structure` calls
it for every randomized network of the D3 ensemble.

No FBA is run. `load_graph` needs cobra (anaconda base has it); `stats` needs only networkx.

    python -m percfba.network_stats textbook            # writes <PERCFBA_DATA or data>/network_stats_textbook.json
    python -m percfba.network_stats iML1515 --sbml FILE # FILE: iML1515 SBML (.xml or .xml.gz)
"""
from __future__ import annotations

import argparse
import json
import random
from collections import Counter
from typing import Sequence

import networkx as nx
import numpy as np

from percfba.model import model_to_graph
from percfba.paths import DATA_DIR
from percfba.randomize import flow_zones, step_by_step_reachability

ZONES = ("scc", "source", "sink", "isolated")
MODEL_SOURCE = {"textbook": "cobra bundled textbook", "iML1515": "BiGG"}


def load_graph(model_id: str, sbml: str | None = None) -> nx.DiGraph:
    """Graph of the model with its bounds as loaded.

    `textbook` comes from cobra's bundled models; any other id from the SBML file `sbml` if
    given, else from BiGG (percfba.model._download_bigg).

    Parameters
    ----------
    model_id : str
        "textbook" or a BiGG id such as "iML1515".
    sbml : str, optional
        Path of an SBML file to load instead.

    Returns
    -------
    networkx.DiGraph
        Graph from `percfba.model.model_to_graph`.
    """
    import cobra

    if sbml is not None:
        model = cobra.io.read_sbml_model(str(sbml))
    elif model_id == "textbook":
        model = cobra.io.load_model("textbook")
    else:
        from percfba.model import _download_bigg
        model = _download_bigg(model_id)
    return model_to_graph(model)


def path_lengths(graph: nx.DiGraph, n_sources: int | None = None,
                 seed: int = 42) -> tuple[float, int]:
    """Mean shortest-path length and diameter of the undirected graph (reachable pairs only).

    Over all source nodes, or over `n_sources` of them drawn with random.Random(seed).

    Parameters
    ----------
    graph : networkx.DiGraph
        Graph, treated as undirected.
    n_sources : int, optional
        Number of sampled source nodes. Defaults to all nodes.
    seed : int, default 42
        Seed of the source sample.

    Returns
    -------
    mean_length : float
        Mean shortest-path length over reachable pairs (edges).
    diameter : int
        Longest shortest path found.
    """
    undirected = graph.to_undirected(as_view=True)
    nodes = list(graph.nodes)
    if n_sources is None or n_sources >= len(nodes):
        sources = nodes
    else:
        sources = random.Random(seed).sample(nodes, n_sources)
    total = n_pairs = diameter = 0
    for source in sources:
        lengths = np.fromiter(nx.single_source_shortest_path_length(undirected, source).values(), int)
        total += lengths.sum()
        n_pairs += len(lengths) - 1          # the source itself, at distance 0, is not a pair
        diameter = max(diameter, int(lengths.max()))
    return float(total / n_pairs), diameter


def stats(graph: nx.DiGraph, n_sources: int | None = None, seed: int = 42) -> dict:
    """The §4.1 / Table 2 statistics of `graph` (definitions in the module docstring; % in %).

    Parameters
    ----------
    graph : networkx.DiGraph
        Real or rewired network.
    n_sources : int, optional
        Sampled path sources, passed to `path_lengths`. Defaults to all nodes.
    seed : int, default 42
        Seed of the source sample.

    Returns
    -------
    dict
        Statistic name -> value, as saved in data/network_stats_<model>.json.
    """
    n_nodes, n_edges = graph.number_of_nodes(), graph.number_of_edges()
    metabolites = [n for n, attrs in graph.nodes(data=True) if attrs["bipartite"] == 0]
    reactions = [n for n, attrs in graph.nodes(data=True) if attrs["bipartite"] == 1]
    internal = [n for n in reactions if graph.nodes[n]["kind"] == "internal"]
    # directed nodes per internal reaction: 2 means reversible (R_fwd and R_rev)
    directed_reactions = Counter(graph.nodes[n]["source"] for n in internal)
    metabolite_degree = np.array([graph.degree(n) for n in metabolites])
    zones = flow_zones(graph)
    largest_wcc = max(nx.weakly_connected_components(graph), key=len)
    mean_path_length, diameter = path_lengths(graph, n_sources, seed)
    out = dict(
        n_nodes=n_nodes, n_metabolites=len(metabolites), n_reaction_nodes=len(reactions),
        n_edges=n_edges, n_internal_reactions=len(directed_reactions),
        pct_reversible=100 * sum(c == 2 for c in directed_reactions.values()) / len(directed_reactions),
        density=n_edges / (2 * len(metabolites) * len(reactions)),
        mean_degree=2 * n_edges / n_nodes,
        rxn_in=float(np.mean([graph.in_degree(n) for n in internal])),
        rxn_out=float(np.mean([graph.out_degree(n) for n in internal])),
        met_degree_mean=float(metabolite_degree.mean()),
        met_degree_sd=float(metabolite_degree.std()),
        met_degree_max=int(metabolite_degree.max()),
        pct_wcc=100 * len(largest_wcc) / n_nodes,
        mean_path_length=mean_path_length, diameter=diameter,
        path_sources="all" if n_sources is None else f"{n_sources} (random.Random({seed}))",
    )
    out.update({f"pct_{zone}": 100 * len(zones[zone]) / n_nodes for zone in ZONES})
    return out


def structure_row(graph: nx.DiGraph, protect: Sequence[str], n_sources: int | None = None,
                  seed: int = 42) -> dict:
    """One row of the randomized-structure ensemble (D3): the numeric `stats` of `graph`
    plus step-by-step reachability from the exchanges (reach_pct, stuck_mets). No FBA.

    Parameters
    ----------
    graph : networkx.DiGraph
        Rewired network.
    protect : sequence of str
        Protected reactions for the reachability expansion.
    n_sources : int, optional
        Sampled path sources, passed to `path_lengths`. Defaults to all nodes.
    seed : int, default 42
        Seed of the source sample.

    Returns
    -------
    dict
        Statistic name -> number.
    """
    row = {k: v for k, v in stats(graph, n_sources, seed).items() if not isinstance(v, str)}
    reach = step_by_step_reachability(graph, protect=protect)
    row.update(reach_pct=reach["reach_pct"], stuck_mets=reach["stuck_mets_count"])
    return row


def main(argv: list[str] | None = None) -> None:
    """Command line: compute `stats` for one model and write network_stats_<model>.json.

    Parameters
    ----------
    argv : list of str, optional
        Arguments (default: sys.argv[1:]); see ``python -m percfba.network_stats --help``.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("model", choices=["textbook", "iML1515"])
    parser.add_argument("--sbml", help="model SBML file (default: cobra bundle / BiGG download)")
    parser.add_argument("--n-sources", type=int, default=None,
                        help="sampled path sources (default: all)")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out", help="output JSON (default: $PERCFBA_DATA or data/, "
                                      "network_stats_<model>.json)")
    args = parser.parse_args(argv)
    result = stats(load_graph(args.model, args.sbml), args.n_sources, args.seed)
    result["source"] = str(args.sbml) if args.sbml else MODEL_SOURCE[args.model]
    result["networkx_version"] = nx.__version__
    out = args.out or DATA_DIR / f"network_stats_{args.model}.json"
    with open(out, "w") as f:
        json.dump(result, f, indent=1)
    for key, value in result.items():
        print(f"{key:22s} {value:.4g}" if isinstance(value, float) else f"{key:22s} {value}")
    print("wrote", out)


if __name__ == "__main__":
    main()
