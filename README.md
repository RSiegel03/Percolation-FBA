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

## Quick start: reproduce the paper figures

The figures are drawn only from cached results in `data/`. You need no metabolic model, no solver and no FBA.

```bash
# Python ≥ 3.10 with numpy, scipy, matplotlib (anaconda base works as is)
for f in figures/fig*.py; do python "$f"; done    # about 3 min in total
```

Each script prints the summary numbers used in its caption. It writes:

- `out/paper/<name>.pdf` and `.png`: full resolution, 300 dpi. These are git-ignored, so a fresh clone must run the scripts.
- `out/paper/lowres/<name>.{pdf,png}`: small copies, tracked in git, for viewing on GitHub.

Re-running a script rewrites the tracked low-res files even when the figure has not changed, because the files store the current git hash. If nothing really changed, discard this churn:

```bash
git checkout -- out/paper/lowres
```

---

## Repository layout

```
.
├── README.md
├── CLAUDE.md                     notes for the AI coding assistant (conventions, cleanup status)
├── figures.yaml                  manifest: script → inputs → outputs → where each figure is used
│
├── MOCS1_Project_Percolation_Sims_ECcore.ipynb      main analysis, E. coli core
├── MOCS1_Project_Percolation_Sims_iML.ipynb         main analysis, iML1515 (+ targeted removal, C1)
├── MOCS1_Project_Random_Network_Comparisons.ipynb   real vs degree-preserving randomized networks
│
├── percfba/                      shared Python package (imported by figures/ and scripts/)
├── scripts/                      one-off compute/extract scripts that produced some data/*.npz (+ logs)
├── figures/                      one script per paper figure (figNN_<topic>.py)
├── data/                         cached results: the source of truth for every figure
└── out/paper/                    rendered figures (full-res git-ignored; lowres/ tracked)
```

The old figure PNGs (`results/`, `old_results/`) and older notebooks were removed from `main`. They are kept on the **`archive`** branch. To view one:

```bash
git show archive:results/complexity_both.png > /tmp/complexity_both.png
```

---

## How the pieces fit together

```
COBRA model (cobra "textbook" / BiGG iML1515)
        │
        ├── notebooks (FBA sweeps, hours) ──────────────► data/complexity_*, richness_*, joint_*, mu_*
        ├── scripts/compute_meanfield_inputs.py (no FBA) ► data/meanfield_inputs_*
        ├── scripts/compute_targeted_iML1515.py (FBA)  ──► data/targeted_iML1515
        ├── scripts/compute_random_structure.py ────────► data/random_structure_iML1515
        └── data/random_ensemble_1000_lists.json ───────► scripts/extract_random_ensemble.py ► data/random_ensemble_1000
            (rerun the sweep itself with scripts/compute_random_ensemble.py, FBA, hours)
                                                                    │
                                    figures/figNN_*.py (reads .npz only, seconds to ~40 s)
                                                                    │
                                                         out/paper/*.pdf → Overleaf
```

### The notebooks

`MOCS1_Project_Percolation_Sims_ECcore.ipynb` and `..._iML.ipynb` hold the same code. They differ only in `MODEL_ID` (`"textbook"` or `"iML1515"`), and C1 runs only in the iML notebook. Markdown headers tag the cells:

| Cell | What it does | Output |
|---|---|---|
| A2 | Mean-field AND-OR percolation via generating functions (now `percfba/meanfield.py`) | none |
| A3 | Theory on synthetic degree distributions | fig01 |
| B0/B1 | Load the model; classify reactions as exchange, objective/protected or internal; set the complete medium | none |
| B2 | Empirical degree pmfs (substrates per reaction, producers per metabolite), with currency metabolites removed | none |
| B2b | Degree distributions with power-law/lognormal fits | `degree_fits_*.csv`, figA1 |
| B2c | Zipf fit (α, n, p₀) to producers per metabolite | figA2 |
| B2d | A3 again with the fitted parameters | fig02 |
| B3 | Essentiality: *E* (essential reactions) and *E_m* (essential exchanges) for the null | none |
| B4 | **Complexity sweep**: 100 random reaction orders; bisection gives each replicate's threshold n*ᵢ | `complexity_<model>.npz` |
| B5 | Conditional growth rate μ̄(φ) (iML only) | superseded by `scripts/compute_mu.py` → `mu_*.npz`, figA3 |
| B6/B6b | Complexity figure | fig03 |
| B7 | **Richness sweep**: random exchange orders, bisection on f | `richness_<model>.npz` |
| B8 | **Joint (φ, f) phase diagram**: 20 replicates on a 25 × 50 grid | `joint_<model>.npz` |
| C1 | Centrality-targeted removal (degree, excess degree, betweenness, closeness) | thresholds never saved; see `scripts/compute_targeted_iML1515.py` |

`MOCS1_Project_Random_Network_Comparisons.ipynb` rewires each network with degree-preserving swaps, keeping ATPM and biomass fixed. It then checks whether the rewired network can still grow.

- Cell 2 compares the structure of the real network with one randomized network (fig07).
- Cell 6 holds the per-seed results of a 1,000-run ensemble, typed in as Python lists (fig06).

> **The notebooks are frozen.** They still read and write `.npz` at the repo root, not in `data/`. If you re-run a sweep, check the output and then move it into `data/` under the name listed below. `percfba.paths.data()` reads only `data/`, so a stray root file is never picked up by accident.

### Why the sweeps use bisection

Keeping the first *n* reactions of a random order is monotone: if the network grows with *n* reactions, it grows with *n* + 1. Each replicate therefore needs only about log₂ N FBA solves to find its threshold n*ᵢ.

The exact P_grow on any φ grid follows from the thresholds: replicate *i* grows at φ if ⌊φN⌋ ≥ n*ᵢ (`percfba.sweeps.p_grow`). Confidence bands are 95 % Wilson intervals (`percfba.sweeps.wilson`). Growth means biomass flux > `EPS = 1e-6`, and open exchanges have an uptake bound of −10.

---

## `percfba/`: the shared package

| Module | Contents | Dependencies |
|---|---|---|
| `meanfield.py` | `pgf`, `mean_field` (fixed point S, y), `mean_field_curve`, `mean_field_f_curve`, `degree_pmfs`, Zipf fit (`fit_zipf`, `zipf_prod_pmf`), `CURRENCY`, `SYNTHETIC_SUB_PMF`, `K_PRECURSORS = {"textbook": 12, "iML1515": 61}` | numpy, scipy |
| `sweeps.py` | `bisect_threshold`, `p_grow`, `wilson`, `logistic_fit`; the FBA sweeps `essentiality`, `complexity_sweep`, `richness_sweep`, `joint_sweep` and μ̄ sweeps `mu_sweep`, `mu_richness_sweep`, `mu_joint_sweep` | numpy; cobra for the sweeps |
| `model.py` | COBRA model → bipartite networkx graph (reversible reactions split into `_fwd`/`_rev`), `load(model_id)` (no FBA), `set_complete_medium`, `grows_without`, `grows_with_nutrients` | networkx; cobra imported lazily |
| `randomize.py` | Degree-preserving rewiring, graph → cobra model, flow zones, step-by-step reachability, biomass-precursor check, `load_iml` (ecModels SBML), `OUTCOME_CATS`, `classify_randomized_runs` (ensemble failure modes) | networkx, cobra (lazy) |
| `targeted.py` | `get_internal_centrality_scores`, `heavy_tail_removal_order` (notebook C1) | networkx, numpy |
| `style.py` | Figure sizes, rcParams, the color map `C`, axis labels `LABEL`, `MODEL_LABEL`, `panel_labels`, `legend_below`, `save_fig` | matplotlib |
| `paths.py` | `data(name)` → `data/<name>`; raises if the file is missing | none |

The code was copied from the notebooks with minimal changes. Each module's docstring names its source cell.

---

## `data/`: cached results

| File | Made by | Keys |
|---|---|---|
| `complexity_{textbook,iML1515}.npz` | notebook B4 | `phis, orders, nstar_fba, S_mf, N, E` |
| `mu_{textbook,iML1515_zoomed}.npz` | `scripts/compute_mu.py` (complexity, B4 orders) | `phis_mu, mu, mu_bar, mu_std, n_viable, mu_full, N, n_reps`, version stamps |
| `mu_richness_{textbook,iML1515}.npz` | `scripts/compute_mu.py --sweep richness` (B7 orders replayed from seed) | `fs, mu, mu_bar, mu_std, n_viable, P_check, P_cached, mu_full, M, ...` |
| `mu_joint_{textbook,iML1515_zoomed}.npz` | `scripts/compute_mu.py --sweep joint` (B8 grid replayed from seed) | `f_vals, phi_vals, mu, mu_bar, mu_std, n_viable, viable_check, viable_cached, ...` |
| `richness_{ec_core,iML1515}.npz` | notebook B7 | `fs, nstar_f, S_mf_f, M, E_m` |
| `joint_{ec_core,iML1515,iML1515_zoomed}.npz` | notebook B8 | `f_vals, phi_vals, viable, mf` |
| `meanfield_inputs_{textbook,iML1515}.npz` | `scripts/compute_meanfield_inputs.py` | degree pmfs, `f_supplied`, `k`, Zipf fit, degree-fit tables, counts, version stamps |
| `degree_fits_{textbook,iML1515}.csv` | notebook B2b | power-law/lognormal fit tables, used to check the script above |
| `targeted_iML1515.npz` | `scripts/compute_targeted_iML1515.py` | `metrics, nstar, N, n_reps, alpha, pareto_shape, seed`, versions |
| `random_ensemble_1000.npz` | `scripts/extract_random_ensemble.py` | `seeds, categories, {iml,core}_{cat,missing_sv0,missing_paths,n_prec}` |
| `random_structure_iML1515.npz` | `scripts/compute_random_structure.py` | node positions, edges, zone and reachability classes, biomass checks, `growth` for real and randomized |

Naming quirk: the richness and joint files use `ec_core` for the core model, while the complexity and meanfield files use `textbook`.

---

## `figures/`: one script per paper figure

| Script | Paper label | Shows | Inputs |
|---|---|---|---|
| `fig01_meanfield_synthetic.py` | `fig:analytical_mdl` | Mean-field S(φ), S^k and S(φ, f) on synthetic Zipf producer distributions | none (~30 s) |
| `fig02_meanfield_fitted.py` | `fig:analytical_fitted` | The same, with each model's fitted degree distributions | `meanfield_inputs_*` (~40 s/model) |
| `fig03_complexity.py` | `fig:complexity` | FBA P_grow(φ) vs the null φ^E vs mean-field S^k; threshold histograms; susceptibility | `complexity_*` |
| `fig04_richness.py` | `fig:richness` | P_grow(f) vs the null f^{E_m} vs mean-field | `richness_*` |
| `fig05_phase.py` | `fig:phase` | Joint (φ, f) phase diagram, FBA vs mean-field (`--full` adds the full-range iML row) | `joint_ec_core`, `joint_iML1515_zoomed` |
| `fig06_random_outcomes.py` | `fig:random` | Outcomes of 1,000 randomized networks | `random_ensemble_1000` |
| `fig07_random_structure.py` | `fig:random_structure` | Real vs randomized iML1515: flow zones, reachability, biomass precursors | `random_structure_iML1515` |
| `fig08_targeted.py` | `fig:targeted` | Centrality-targeted vs uniform removal (Mann–Whitney tests) | `targeted_iML1515`, `complexity_iML1515` |
| `figA1_degree_distributions.py` | appendix | Degree CCDFs with power-law tail fits | `meanfield_inputs_*` |
| `figA2_zipf_fit.py` | appendix | Zipf fit of producers per metabolite, and its effect on S(φ) | `meanfield_inputs_*` |
| `figA3_growth_rate.py` | not in the paper yet | Conditional growth rate μ̄ (viable only) along the complexity, richness and joint sweeps | `mu_*` |

`figures.yaml` lists the same information in machine-readable form, including the old `archive:results/` PNG that each figure replaces.

### Adding or changing a figure

Copy the structure of `figures/fig03_complexity.py`:

- Add the repo root to `sys.path`, then `from percfba import style, paths`.
- Define `inputs()`, `load(model)`, one `panel_*(ax, r, legend=...)` function per panel, `plot(axes)` and `make(target)`. `__main__` calls `make("paper")`, then `style.save_fig(fig, name, target, inputs=inputs())`.
- **Never call `plt.savefig` directly.** `save_fig` writes the PDF, the PNG and the low-res copies, and stores the git hash and input files in the metadata.
- Read data only through `paths.data(...)`. Put shared helpers in `percfba/`, not in a figure script.
- Add an entry to `figures.yaml`.

Style conventions:

- Size: `style.size("paper_full", aspect)` (7.0 in wide), 8 pt DejaVu Sans, `layout="constrained"`.
- No titles. Label panels with bold (a), (b), … via `style.panel_labels`, and use the model name as a row header.
- In multi-panel grids, put one legend under each column with `style.legend_below`.
- Each color has one meaning, from `style.C`:
  - FBA: C0, with a CI band at alpha 0.25
  - null: black dashed
  - mean-field S^k: C3 dotted
  - mean-field S: C3 solid
  - μ: C2
- Heatmaps use `style.SEQ_CMAP` with `style.pgrow_norm()` (LogNorm 1e-4 to 1) and a single colorbar.

---

## `scripts/`: regenerating the cached inputs

These scripts were each run once. Their `.log` files are committed, and each script checks its numbers against the original notebook printouts (it exits 1 on a mismatch). The model-loading scripts need **cobra, httpx and Gurobi**; `compute_meanfield_inputs.py` also needs **powerlaw**. The original runs used a conda env (`M3`: cobra 0.29.1, numpy 1.23.3, networkx 3.3, powerlaw 1.4.4, Gurobi academic license). Other solvers (GLPK) or numpy versions can change viability calls or random draws, and with them the exact numbers.

| Script | FBA? | Runtime | Notes |
|---|---|---|---|
| `compute_meanfield_inputs.py [textbook] [iML1515]` | no | ~1 min | Degree pmfs, Zipf and power-law fits. Downloads iML1515 from BiGG. |
| `compute_targeted_iML1515.py` | yes (Gurobi) | long | Recomputes notebook C1 with seed 42 and 20 replicates per rule, because C1 never saved its thresholds. |
| `compute_random_structure.py [--no-biomass]` | small (2 × 67 LPs) | ~2 min | Randomize seed 0, spring-layout seed 42. Loads iML1515 from SysBioChalmers/ecModels. |
| `extract_random_ensemble.py` | no | seconds | Turns `data/random_ensemble_1000_lists.json` (the per-seed lists from Random_Network_Comparisons cell 6) into `random_ensemble_1000.npz`. Needs only numpy. |
| `compute_random_ensemble.py [--models] [--n-runs] [--check]` | yes | hours (iML1515) | Reruns the 1,000-seed ensemble (`classify_randomized_runs`, cell 4) for both models. Not run yet; the original solver was not recorded, so `--check` reports per-seed agreement. |
| `compute_sweeps.py <model> {essentiality,complexity,richness,joint} [--check]` | yes | seconds to hours | Notebook cells B3/B4/B7/B8 with the notebooks' seeds, keys and file names. Not run yet. |
| `compute_mu.py <model> [--sweep complexity,richness,joint]` | yes | minutes to hours | μ̄ (viable replicates only) along each sweep → `data/mu_*.npz` (figA3). |

Run them in a fresh process of the solver environment so that no other Python packages leak in, for example:

```bash
env -i HOME=$HOME LANG=C.UTF-8 PATH=$HOME/anaconda3/envs/M3/bin:/usr/bin:/bin \
    $HOME/anaconda3/envs/M3/bin/python -I -u scripts/compute_random_structure.py \
    > scripts/compute_random_structure.log 2>&1
```

### Re-running the FBA sweeps (B4, B5, B7, B8, C1, random ensemble)

These take hours, especially for iML1515, and the cached `.npz` files are what the paper uses. Don't re-run them unless you mean to replace the results. To do so:

1. Open the notebook in an environment with cobra and a fast LP solver (Gurobi recommended).
2. Run B0–B3 (model, degree pmfs, essentiality), then the sweep cell. The seeds are fixed in each cell: B4 uses `default_rng(1)`, B7 `default_rng(2)`, B8 `default_rng(3)` and C1 seed 42.
3. Move the `.npz` the notebook wrote at the repo root into `data/`, renaming it if needed (`richness_textbook.npz` → `richness_ec_core.npz`, `joint_textbook.npz` → `joint_ec_core.npz`).
4. Re-run the matching figure script(s) from `figures.yaml`.

---

## Environment summary

| Task | Needs |
|---|---|
| Figures (`figures/`) | Python ≥ 3.10, numpy, scipy, matplotlib (tested with numpy 2.3, scipy 1.16, matplotlib 3.10) |
| `percfba.model` / `randomize` (graph only) | + networkx |
| Model loading, FBA, compute scripts | + cobra, httpx, an LP solver (Gurobi for the published numbers), powerlaw for the degree fits |

The repo has no build system, test suite or linter. As a regression check after a change, re-run the figure scripts and compare their printed summaries and PNGs with the previous ones.

## Paper

The paper is written in Overleaf and is not stored in this repo. Upload the full-resolution PDFs from `out/paper/` to the Overleaf folder `figures/` under the same file names, and include each one with `\includegraphics[width=\textwidth]{figures/figNN_<topic>.pdf}`.
