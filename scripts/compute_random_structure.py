"""Structure of real vs one randomized iML1515 network -> random_structure_iML1515.npz.

Input for fig07_random_structure (was Random_Network_Comparisons nb cell 2,
results/random_vs_real_structure.png). That cell never saved its numbers or its
graph layout, so this script recomputes them once and saves everything the figure
draws: node positions, edges, and each node's class in every panel.

Same code and seeds as the notebook (percfba.randomize is copied from cells 0 and 2):
  randomized network  randomize_graph(G, protect=PROTECT_IML, seed=0)
  layout              distributed_spring_layout(G, seed=42, iterations=50), per network
  model               iML1515.xml from SysBioChalmers/ecModels (the notebook's source)

Rows 1-2 (flow zones, step-by-step reachability) are graph statistics only.
Row 3 (biomass precursor check) is small FBA: per network, one optimize() plus one
demand LP per biomass precursor (66), so 2 x 67 LPs. Skip it with --no-biomass.

Run in a fresh M3 process (Gurobi), e.g.
    env -i HOME=$HOME LANG=C.UTF-8 PATH=$HOME/anaconda3/envs/M3/bin:/usr/bin:/bin \\
        $HOME/anaconda3/envs/M3/bin/python -I -u scripts/compute_random_structure.py \\
        > scripts/compute_random_structure.log 2>&1
"""
from __future__ import annotations

import io
import sys
import time
from pathlib import Path

import numpy as np
import networkx as nx

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from percfba import randomize as rz  # noqa: E402

OUT = ROOT / "random_structure_iML1515.npz"   # repo root, like the other caches
MODEL_URL = ("https://raw.githubusercontent.com/SysBioChalmers/ecModels/main/"
             "eciML1515/model/iML1515.xml")
RAND_SEED, LAYOUT_SEED, LAYOUT_ITERS = 0, 42, 50
ZONES = ["scc", "source", "sink", "isolated"]

# Numbers printed in the panel titles of results/random_vs_real_structure.png.
EXPECTED = {
    "real": dict(scc=77.5, source=11.6, sink=7.7, isolated=3.2, reach_pct=73.1, stuck=505,
                 made=66, growth=74.9, missing=[]),
    "rand": dict(scc=89.8, source=2.0, sink=7.8, isolated=0.4, reach_pct=96.3, stuck=70,
                 made=65, growth=0.0, missing=["2ohph_c"]),
}

T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:7.1f}s] {msg}", flush=True)


def load_iml():
    import cobra
    import httpx
    text = httpx.get(MODEL_URL, follow_redirects=True, timeout=60.0).text
    return cobra.io.read_sbml_model(io.StringIO(text))


def describe(G, pos, nodes, biomass=True):
    """Every per-node class and summary number the three panels use."""
    idx = {n: i for i, n in enumerate(nodes)}

    def mask(members):
        a = np.zeros(len(nodes), dtype=bool)
        a[[idx[n] for n in members]] = True
        return a

    U = G.to_undirected()
    edges = np.array([(idx[u], idx[v]) for u, v in U.edges()], dtype=np.int32)
    d = {"pos": np.array([pos[n] for n in nodes]), "edges": edges}

    z = rz.flow_zones(G)
    n_tot = G.number_of_nodes()
    for k in ZONES:
        d[f"zone_{k}"] = mask(z[k])
        d[f"pct_{k}"] = 100 * len(z[k]) / n_tot

    r = rz.step_by_step_reachability(G)
    for k in ("inputs", "reachable", "stuck"):
        d[f"reach_{k}"] = mask(r[k])
    d["reach_pct"], d["stuck_mets"] = r["reach_pct"], r["stuck_mets_count"]

    bio = [n for n, dd in G.nodes(data=True) if dd["bipartite"] == 1 and dd["kind"] == "objective"]
    d["objective"] = mask(bio)
    if biomass:
        info = rz.check_needed_biomass_metabolites(G)
        blocked = {rp for m in info["missing"] for rp in G.predecessors(m)}
        d.update(bio_made=mask(info["made"]), bio_missing=mask(info["missing"]),
                 bio_needed=mask(info["needed"]), bio_active=mask(info["active_rxns"]),
                 bio_blocked=mask(blocked), growth=info["growth"])
    return d


def check(name, d, biomass):
    e, bad = EXPECTED[name], []
    got = {k: round(d[f"pct_{k}"], 1) for k in ZONES}
    got.update(reach_pct=round(d["reach_pct"], 1), stuck=int(d["stuck_mets"]))
    if biomass:
        got.update(made=int(d["bio_made"].sum()), growth=round(float(d["growth"]), 1),
                   missing=sorted(d["missing_ids"]))
    for k, v in got.items():
        flag = "" if v == e[k] else "   <-- old figure: " + str(e[k])
        if flag:
            bad.append(k)
        log(f"  {name:4s} {k:10s} {v}{flag}")
    return bad


def main():
    biomass = "--no-biomass" not in sys.argv
    import cobra
    log(f"cobra {cobra.__version__}, networkx {nx.__version__}, numpy {np.__version__}")
    model = load_iml()
    log(f"loaded {model.id}: {len(model.reactions)} reactions, solver {model.solver.interface.__name__}")

    G_real = rz.model_to_graph(model)
    log("randomizing (seed 0) ...")
    G_rand = rz.randomize_graph(G_real, protect=rz.PROTECT_IML, seed=RAND_SEED)
    assert set(G_rand.nodes) == set(G_real.nodes)
    assert sorted(d for _, d in G_rand.in_degree()) == sorted(d for _, d in G_real.in_degree())

    nodes = list(G_real.nodes)
    out, mismatches = {}, []
    for name, G in [("real", G_real), ("rand", G_rand)]:
        log(f"layout {name} ...")
        pos = rz.distributed_spring_layout(G, seed=LAYOUT_SEED, iterations=LAYOUT_ITERS)
        log(f"structure {name} ...")
        d = describe(G, pos, nodes, biomass)
        if biomass:
            d["missing_ids"] = [nodes[i] for i in np.flatnonzero(d["bio_missing"])]
        mismatches += [f"{name}.{k}" for k in check(name, d, biomass)]
        for k, v in d.items():
            out[f"{name}_{k}"] = np.asarray(v)

    np.savez_compressed(
        OUT, nodes=np.array(nodes),
        is_reaction=np.array([G_real.nodes[n]["bipartite"] == 1 for n in nodes]),
        rand_seed=RAND_SEED, layout_seed=LAYOUT_SEED, layout_iterations=LAYOUT_ITERS,
        model_url=MODEL_URL, biomass_check=biomass, cobra_version=cobra.__version__,
        networkx_version=nx.__version__, numpy_version=np.__version__,
        solver=model.solver.interface.__name__, **out)
    log(f"wrote {OUT.name}")
    log("all numbers match the old figure" if not mismatches
        else f"differs from the old figure: {', '.join(mismatches)}")


if __name__ == "__main__":
    main()
