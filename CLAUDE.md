# CLAUDE.md

MOCS1 (UVM, Fall 2026) final project: **percolation and the emergence of growth in metabolic networks**. Reactions are removed from COBRA models (*E. coli* core = `textbook`, genome-scale `iML1515`). Flux balance analysis (FBA) growth is compared with a mean-field AND-OR percolation model and with an essential-reaction null.

The paper draft, slides and proposal are in the parent folder (`../`) and in a shared folder outside this repo. `pipeline/` and `draft/` paths mentioned in the plan are copies outside the repo, so ignore them.

## Layout

| Path | What it is |
|---|---|
| `MOCS1_Project_Percolation_Sims_{ECcore,iML}.ipynb` | Main analysis. The two notebooks are the same apart from `MODEL_ID` (`"textbook"` / `"iML1515"`). Cells are tagged A2–A3 (mean-field theory), B0–B8 (COBRA model, degree fits, essentiality, complexity sweep B4, μ B5, figures B6/B6b, richness B7, joint phase diagram B8) and C1 (centrality-targeted percolation, iML only). |
| `MOCS1_Project_Percolation_Sims_Including_Targeted_Perc.ipynb` | Older copy that includes C1. |
| `MOCS1_Project_Random_Network_Comparisons.ipynb` | Real network vs degree-preserving randomized networks (n = 1000 ensemble). |
| `percolation_sims.ipynb`, `prelim_view.ipynb`, `old_results/` | Early versions. Not used by the paper. |
| `*.npz` (repo root) | Cached sweep outputs and **the source of truth** for figures (keys below). |
| `results/*.png` | The figures that the Dec 4 draft and the slides use at present. |
| `percfba/` | Shared package: `style.py` (sizes, rcParams, colors, labels, `save_fig`) and `paths.py` (`data(name)` looks in `data/` first, then the repo root). |
| `figures/figNN_<topic>.py` | One script per paper figure. Each reads only `.npz` and writes `out/paper/<name>.{pdf,png}`. |
| `figures.yaml` | Manifest: script, inputs, outputs, the `results/` file it replaces, and where it is used (paper label, slide number). |
| `FIGURE_REFACTOR_PLAN.md` | Audit and the plan for the current work (§4 target structure, §7 migration map, §8 order). |

Cached data keys:
- `complexity_{textbook,iML1515}.npz`: `phis, orders, nstar_fba, S_mf, N, E`
- `mu_iML1515.npz`: `phis_mu, mu_bar`
- `richness_{ec_core,iML1515}.npz`: `fs, nstar_f, S_mf_f, M, E_m`. Note the `ec_core` name here; the complexity files use `textbook`.
- `joint_{ec_core,iML1515,iML1515_zoomed}.npz`: `f_vals, phi_vals, viable, mf`

## Commands

There is no build system, test suite or linter. Use the anaconda base Python (`python`, which has cobra 0.30, numpy, scipy and matplotlib):

```bash
python figures/fig03_complexity.py   # prints summary stats, writes out/paper/fig03_complexity.{pdf,png}
python figures/fig04_richness.py
```

Each figure script takes a few seconds. To view a result, open the PNG in `out/paper/` with the Read tool.

## Hard rules

- **Never run FBA sweeps** (notebook cells B4, B5, B7, B8, C1 or the random ensemble). They take hours, and the cached `.npz` files are authoritative. If a figure needs data that was never saved (for example the C1 thresholds or the random-ensemble DataFrames), ask before computing anything.
- **Don't edit or delete the notebooks or `results/`.** Cleanup is planned but needs explicit approval first. That covers moving `.npz` files to `data/`, pointing the tex at `out/paper`, and archiving old files.
- Figure scripts never call `plt.savefig`. Save only through `style.save_fig(fig, name, target, inputs=...)`, which records the git hash and the input files.
- Work one figure at a time. Render it, compare it with the matching `results/` PNG, show the user, and wait for approval before starting the next.
- `network_pipeline.ipynb` is not needed; its functions are in `percfba/model.py`. The user approved deleting the stray copy on 2026-12-07, and git history keeps the old version.
- Run cobra/Gurobi compute scripts in a fresh M3 conda process (anaconda base has only GLPK). See the progress memory for the exact `env -i` command.

## Writing a figure script

Copy the pattern in `figures/fig03_complexity.py`:
- Add the repo root to `sys.path`, then `from percfba import style, paths`.
- Define `inputs()`, `load(model)`, `panel_*(ax, r, legend=...)`, `plot(axes)` and `make(target)`. `__main__` calls `make("paper")` and then `save_fig`. Print the summary numbers that belong in the caption.
- Reuse helpers instead of copying them: `K_PRECURSORS`, `wilson`, `p_grow` (in fig03, imported by fig04).
- Add an entry to `figures.yaml`.

Style conventions:
- Paper figures are `style.size("paper_full", aspect)` (7.0 in wide) with 8 pt DejaVu Sans, use `layout="constrained"`, and are saved at 300 dpi as PDF and PNG.
- No titles. Use bold `(a)`, `(b)` panel letters from `style.panel_labels`, with the model name as a row header. Stats that used to sit in titles (mean ± SD, KS p) go in the caption or in a small in-panel note.
- Legends: in multi-panel grids, put one legend under each column with `style.legend_below`. `legend=True` places it inside the panel, which suits slides.
- Colors come from `style.C`, one meaning each: FBA C0 (CI band alpha 0.25), null black dashed, mean-field Sᵏ C3 dotted, mean-field S C3 solid, μ C2. For heatmaps use `style.SEQ_CMAP` with `style.pgrow_norm()` (LogNorm 1e-4..1) and a single colorbar.
- Labels: `style.MODEL_LABEL` ("*E. coli* core", "*i*ML1515") and `style.LABEL` for axes, in lowercase. File-name slugs are `core` and `iml1515` (`style.MODEL_SLUG`).

## Status

Branch `figure-refactor` (as of 2026-12-07). Done and committed: fig01, fig03, fig04, fig05, fig08, `percfba/{model,meanfield,sweeps}.py`, `scripts/compute_meanfield_inputs.py` and `meanfield_inputs_*.npz` (last commit e5ad51a).

Remaining steps, in order (one figure at a time, show each and wait for approval):
1. **fig02_meanfield_fitted**: rendered with the user's medium labels ("glc. min. medium" on the map, "Glucose Min. Medium" in the legend). Open questions: lower the symlog `linthresh` (the kink at 1e-5 is a scale artifact); the core `f_supplied` = 0.30 line sits on the top edge of panel (c); the caption must say k = 61 is the non-currency precursors (`k_all` = 66). Commit once approved.
2. **figA1_degree_distributions** (B2b, both models): reads `deg_*` and `pl_ccdf_*` from `meanfield_inputs_*.npz`. Plot only the power-law fits (user decision: the PL vs lognormal comparison is not significant). Replaces `results/degree_distributions_*.png`.
3. **figA2_zipf_fit** (B2c, both models): reads `prod_all`, `zipf_*` and `zipf_sens`. Replaces `results/zipf_fit_*.png`.
4. **fig06_random_outcomes**: the 1,000-run results are written out as lists in cell 6 of `MOCS1_Project_Random_Network_Comparisons.ipynb` (`SAVED_1000_CAT_IDX`, `SAVED_1000_MISSING_PATHS`, `SAVED_1000_MISSING_SV0`; core = all "grows", n_prec 16, iML n_prec 66). Write a small script that extracts them into `random_ensemble_1000.npz` (no FBA), and show it before running. Replaces `results/random_outcomes_1000.png`.
5. **fig07_random_structure** (notebook cell 2): the structure statistics and graph layout were never saved. This needs a compute script (graph statistics only, no FBA) with a fixed seed and saved positions. Ask before running it; run it in a fresh M3 process.
6. **Slides** → `out/slides/`: `s04_theory` (fig02 panel functions, `target="slides"`) and `s05_complexity` (fig03 panels a, b, e, f). `figures/slides/` is empty.
7. **Cleanup, which needs explicit approval**: move the `.npz` files to `data/`, point the tex at `out/paper/*.pdf`, rebuild slides 4–8 and archive the old `results/` copies and early notebooks.
8. **Tex captions**: fix the `analytical_mdl` caption to say Zipf α, not Poisson λ (already drafted). Add the caption numbers that the figure scripts print (fig03 mean ± SD, fig04 f*, fig05 thresholds, fig08 Mann–Whitney p, fig02 fit table).

Known content issues:
- The lognormal degree fits did not converge (μ ≈ −993). This no longer matters, because figA1 plots only the power-law fits.
- The full-range iML joint heatmap was nearly a single color, so fig05 drops it (`--full` renders it as a draft).
