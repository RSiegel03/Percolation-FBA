# Percolation and the emergence of growth in metabolic networks

MOCS1 final project (UVM, Fall 2026). This site documents the code behind the paper: the
`percfba` package, the sweep command line, the notebooks and the data files.

We remove reactions from genome-scale metabolic models and ask when the cell can still grow. Two COBRA
models are used:

- *E. coli* core (`textbook`): 95 reactions, 73 of them internal.
- *i*ML1515: 2,712 reactions, 2,372 of them internal.

Growth under removal is measured with flux balance analysis (FBA). It is compared with two predictions:

1. **A mean-field AND-OR percolation model.** A reaction works if it is present AND all of its substrates
   are available. A metabolite is available if it is supplied by the medium OR any of its producers works.
   The model is solved on the networks' own degree distributions (`percfba.meanfield`).
2. **An essential-reaction null.** Growth survives only if all *E* essential reactions survive, so
   P_grow = φ^E.

The two control parameters are **complexity φ** (the fraction of internal reactions kept) and **richness
f** (the fraction of nutrient exchanges open). We also sweep both together (a phase diagram), remove
reactions in order of network centrality, and compare the real network with degree-preserving
randomized networks.

## Where to start

| You want to | Read |
|---|---|
| install the environments and redraw the figures | [Getting started](getting-started.md) |
| find the code and data behind a figure, table or number in the paper | [Reproduce the paper](reproduce.md) |
| know what φ, f, N, E, S, n* … are called in code and in the data files | [Concepts](VARIABLES.md) |
| rerun an FBA sweep | [Sweep CLI](sweeps.md) |
| read or change a function | [API reference](api/index.md) (every function links to its source) |
| follow the analysis step by step | [Notebooks](notebooks/00_setup.ipynb) |
| add a figure or a sweep | [Contributing](contributing.md) |

## How the pieces fit together

```
COBRA model (cobra "textbook" / BiGG iML1515)
   │
   ├── python -m percfba.run <sweep>   (FBA, minutes to hours) ──► data/complexity_*, richness_*, joint_*,
   │                                                              mu_*, targeted_*, random_*, model_summary_*
   ├── scripts/compute_meanfield_inputs.py (no FBA) ─────────────► data/meanfield_inputs_*
   └── python -m percfba.network_stats (no FBA) ─────────────────► data/network_stats_*
                                   │
          percfba/figures/figNN_*.py  (read data/ only, seconds) ──► out/paper/*.pdf, *.png
          python -m percfba.values    (read data/ only, ~2 min)  ──► out/paper/values.json, values.tex
                                   │
                     notebooks/00 … 07 call the same functions and print the same numbers
```

`data/` is the source of truth: every figure and every number in the paper is computed from it,
without a metabolic model or a solver.
