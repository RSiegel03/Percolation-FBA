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

import networkx as nx
import numpy as np

from percfba.model import model_to_graph
from percfba.paths import DATA_DIR
from percfba.randomize import flow_zones, step_by_step_reachability

ZONES = ("scc", "source", "sink", "isolated")


def load_graph(model_id, sbml=None):
    """Graph of the model as loaded: `textbook` from cobra's bundled models, otherwise
    the SBML file `sbml` if given, else BiGG (percfba.model._download_bigg)."""
    import cobra

    if sbml is not None:
        model = cobra.io.read_sbml_model(str(sbml))
    elif model_id == "textbook":
        model = cobra.io.load_model("textbook")
    else:
        from percfba.model import _download_bigg
        model = _download_bigg(model_id)
    return model_to_graph(model)


def path_lengths(G, n_sources=None, seed=42):
    """Mean shortest-path length and diameter of the undirected graph (reachable pairs only)."""
    U = G.to_undirected(as_view=True)
    nodes = list(G.nodes)
    sources = nodes if n_sources is None or n_sources >= len(nodes) else \
        random.Random(seed).sample(nodes, n_sources)
    total = count = diam = 0
    for s in sources:
        d = np.fromiter(nx.single_source_shortest_path_length(U, s).values(), int)
        total, count, diam = total + d.sum(), count + len(d) - 1, max(diam, int(d.max()))
    return float(total / count), diam


def stats(G, n_sources=None, seed=42):
    """Dict of the §4.1 / Table 2 statistics of graph G (percentages in %)."""
    N, E = G.number_of_nodes(), G.number_of_edges()
    mets = [n for n, d in G.nodes(data=True) if d["bipartite"] == 0]
    rxns = [n for n, d in G.nodes(data=True) if d["bipartite"] == 1]
    internal = [n for n in rxns if G.nodes[n]["kind"] == "internal"]
    halves = Counter(G.nodes[n]["source"] for n in internal)   # 2 halves = reversible
    met_deg = np.array([G.degree(n) for n in mets])
    zones = flow_zones(G)
    wcc = max(nx.weakly_connected_components(G), key=len)
    mean_path, diameter = path_lengths(G, n_sources, seed)
    out = dict(
        n_nodes=N, n_metabolites=len(mets), n_reaction_nodes=len(rxns), n_edges=E,
        n_internal_reactions=len(halves),
        pct_reversible=100 * sum(c == 2 for c in halves.values()) / len(halves),
        density=E / (2 * len(mets) * len(rxns)),
        mean_degree=2 * E / N,
        rxn_in=float(np.mean([G.in_degree(n) for n in internal])),
        rxn_out=float(np.mean([G.out_degree(n) for n in internal])),
        met_degree_mean=float(met_deg.mean()), met_degree_sd=float(met_deg.std()),
        met_degree_max=int(met_deg.max()),
        pct_wcc=100 * len(wcc) / N,
        mean_path_length=mean_path, diameter=diameter,
        path_sources="all" if n_sources is None else f"{n_sources} (random.Random({seed}))",
    )
    out.update({f"pct_{z}": 100 * len(zones[z]) / N for z in ZONES})
    return out


def structure_row(G, protect, n_sources=None, seed=42):
    """One row of the randomized-structure ensemble (D3): the numeric `stats` of G plus
    step-by-step reachability from the exchanges (reach_pct, stuck_mets). Graph only, no FBA."""
    row = {k: v for k, v in stats(G, n_sources, seed).items() if not isinstance(v, str)}
    r = step_by_step_reachability(G, protect=protect)
    row.update(reach_pct=r["reach_pct"], stuck_mets=r["stuck_mets_count"])
    return row


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("model", choices=["textbook", "iML1515"])
    p.add_argument("--sbml", help="model SBML file (default: cobra bundle / BiGG download)")
    p.add_argument("--n-sources", type=int, default=None, help="sampled path sources (default: all)")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--out", help="output JSON (default: $PERCFBA_DATA or data/, network_stats_<model>.json)")
    a = p.parse_args(argv)
    s = stats(load_graph(a.model, a.sbml), a.n_sources, a.seed)
    s["source"] = a.sbml and str(a.sbml) or ("cobra bundled textbook" if a.model == "textbook" else "BiGG")
    s["networkx_version"] = nx.__version__
    out = a.out or DATA_DIR / f"network_stats_{a.model}.json"
    with open(out, "w") as f:
        json.dump(s, f, indent=1)
    for k, v in s.items():
        print(f"{k:22s} {v:.4g}" if isinstance(v, float) else f"{k:22s} {v}")
    print("wrote", out)


if __name__ == "__main__":
    main()
