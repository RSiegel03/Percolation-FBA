# Percolation and the emergence of growth in metabolic networks

MOCS1 final project (UVM, Fall 2026).

We remove reactions from genome-scale metabolic models and ask when the cell can still grow. Two COBRA models are used:

- *E. coli* core (`textbook`): 95 reactions, 73 of them internal.
- *i*ML1515: 2,712 reactions, 2,372 of them internal.

Growth under removal is measured with flux balance analysis (FBA). It is compared with two predictions:

1. **A mean-field AND-OR percolation model.** A reaction works if it is present AND all of its substrates are available. A metabolite is available if it is supplied by the medium OR any of its producers works. The model is solved on the networks' own degree distributions.
2. **An essential-reaction null.** Growth survives only if all *E* essential reactions survive, so P_grow = φ^E.

We sweep two control parameters:

- **complexity φ**: the fraction of internal reactions kept.
- **richness f**: the fraction of nutrient exchanges open.

We also sweep both together (a phase diagram), remove reactions in order of network centrality, and compare the real network with degree-preserving randomized networks.

---

## Install

There is nothing to build or install from this repository: scripts and notebooks put the repo root on
`sys.path` and `import percfba`. Two Python environments are used.

| Environment | Used for | Packages |
|---|---|---|
| **anaconda base** (Python ≥ 3.10) | figures, paper values, notebooks, tests | numpy, scipy, pandas, matplotlib, networkx, pytest |
| **M3** conda env | FBA sweeps (`python -m percfba.run`) and `scripts/compute_meanfield_inputs.py` | cobra, gurobipy (Gurobi license), powerlaw |

The figures and every paper number are computed from the cached results in `data/`, so the first
environment is all you need to reproduce the paper.

## Quick start

```bash
for f in figures/fig*.py; do python "$f"; done   # all paper figures, ~3 min → out/paper/
python -m percfba.values                         # every paper number → out/paper/values.{json,tex}, ~2 min
python -m pytest -q tests                        # data checks + values.json regression test, ~2 min
```

Each figure script prints the numbers its caption quotes. Full-resolution figures (`out/paper/*.{pdf,png}`)
are git-ignored; small copies in `out/paper/lowres/` are tracked. Re-running a script rewrites those copies
even when nothing changed (they store the git hash); discard that with `git checkout -- out/paper/lowres`.

## Figures and tables → code, notebook, data

| Paper item | Figure module (`percfba/figures/`) | Notebook (`notebooks/`) | Data (`data/`) |
|---|---|---|---|
| Fig. base structure (`fig:base_structure`) | `fig00_base_structure` | `01_network_structure` | `random_structure_*.npz` |
| Fig. mean-field, synthetic (`fig:analytical_mdl`) | `fig01_meanfield_synthetic` | `02_mean_field` | none |
| Fig. mean-field, fitted (`fig:analytical_fitted`) | `fig02_meanfield_fitted` | `02_mean_field` | `meanfield_inputs_*.npz` |
| Fig. complexity (`fig:complexity`) | `fig03_complexity` | `03_complexity` | `complexity_*.npz` |
| Fig. richness (`fig:richness`) | `fig04_richness` | `04_richness_phase` | `richness_*.npz` |
| Fig. phase diagram (`fig:phase`) | `fig05_phase` | `04_richness_phase` | `joint_textbook.npz`, `joint_iML1515_zoomed.npz` |
| Fig. randomized outcomes (`fig:random`) | `fig06_random_outcomes` | `05_randomized` | `random_ensemble_1000.npz` |
| Fig. randomized structure (`fig:random_structure`) | `fig07_random_structure` | `05_randomized` | `random_structure_iML1515.npz` |
| Fig. targeted removal (`fig:targeted`) | `fig08_targeted` | `06_targeted` | `targeted_iML1515.npz`, `complexity_iML1515.npz` |
| Appendix: degree distributions (`fig:degrees`) | `figA1_degree_distributions` | `01_network_structure` | `meanfield_inputs_*.npz` |
| Appendix: Zipf fit (`fig:zipf`) | `figA2_zipf_fit` | `02_mean_field` | `meanfield_inputs_*.npz` |
| Appendix: growth rate (`fig:growth_rate`) | `figA3_growth_rate` | `03_complexity`, `04_richness_phase` | `mu_*.npz` |
| Model sizes, growth rates, E, E_m | `percfba.values.model_summary` | `00_setup` | `model_summary_*.json` |
| Table 1 (`tab:summary`) | `percfba.tables.table1` | `07_paper_values` | all of the above |
| Table 2 (real vs randomized) | `percfba.tables.table2` | `01`, `05`, `07_paper_values` | `network_stats_*.json`, `random_structure_ensemble_*.npz` |

`python figures/<module>.py` renders one figure. `figures.yaml` holds the same mapping in machine-readable
form. `notebooks/00_setup.ipynb` lists every data file with the command that made it.

## Sweep CLI

Every FBA sweep has one entry point. Sweeps take minutes to hours and the files in `data/` are the
authoritative results, so rerun one only on purpose. Run sweeps in the M3 environment (see the
`percfba/run.py` docstring for the exact `env -i` line), and test with `--n-reps 2` and
`PERCFBA_DATA=data/smoke` first.

```bash
python -m percfba.run --help                                          # every option
python -m percfba.run essentiality     --model textbook               # growth rates, E, E_m → model_summary_textbook.json
python -m percfba.run complexity       --model textbook               # thresholds n*_phi → complexity_textbook.npz
python -m percfba.run richness         --model iML1515                # thresholds n*_f → richness_iML1515.npz
python -m percfba.run joint            --model iML1515                # P_grow on (f, phi) → joint_iML1515_zoomed.npz
python -m percfba.run mu --along complexity --model textbook          # growth rate along phi → mu_textbook.npz
python -m percfba.run mu --along richness   --model textbook          # ... along f → mu_richness_textbook.npz
python -m percfba.run mu --along joint      --model textbook          # ... on the joint grid → mu_joint_textbook.npz
python -m percfba.run targeted         --model iML1515                # centrality-biased removal → targeted_iML1515.npz
python -m percfba.run random-ensemble  --model both                   # 1000 rewired networks → random_ensemble_1000.npz
python -m percfba.run random-structure --model iML1515                # graph stats of 1000 rewired networks (no FBA)
python -m percfba.run random-structure --model iML1515 --layout       # Fig. 7 layouts → random_structure_iML1515.npz
```

An existing file is never overwritten without `--force`; `--check` recomputes and compares without
writing; `--dry-run` only prints the settings. `scripts/run_full_sweeps.sh` holds the exact
100-replicate commands used for the paper.

## Repository layout

```
.
├── percfba/             the package: meanfield, sweeps, model, randomize, targeted, network_stats,
│   │                    run (sweep CLI), values, tables, provenance, style, paths, progress
│   └── figures/         one module per paper figure
├── figures/             thin wrappers: python figures/figNN_*.py
├── notebooks/           00_setup … 07_paper_values, one per paper section
├── data/                cached sweep results: the source of truth
├── scripts/             run_full_sweeps.sh, compute_meanfield_inputs.py, extract_random_ensemble.py
├── tests/               pytest -q tests
├── docs/                documentation site sources (mkdocs.yml at the root)
├── out/paper/           figures (lowres/ tracked) and values.{json,tex}
└── figures.yaml         figure manifest
```

The original analysis notebooks (`MOCS1_Project_*.ipynb`) and the old figure PNGs are on the
**`archive`** branch; their written notes are in `docs/notebook_notes.md`.

## Documentation site

The docs (getting started, reproducing the paper, the glossary of symbols, the sweep CLI, an API
reference generated from the docstrings with source links, the rendered notebooks, and how to add a
figure or sweep) are built with MkDocs:

```bash
python -m venv .venv-docs && .venv-docs/bin/pip install -r docs/requirements.txt
.venv-docs/bin/mkdocs serve          # http://127.0.0.1:8000
```
