# CLAUDE.md

MOCS1 (UVM, Fall 2026) final project: **percolation and the emergence of growth in metabolic networks**. Reactions are removed from COBRA models (*E. coli* core = `textbook`, genome-scale `iML1515`). Flux balance analysis (FBA) growth is compared with a mean-field AND-OR percolation model and with an essential-reaction null.

The paper draft, slides and proposal are in the parent folder (`../`) and in a shared folder outside this repo.
## Layout

| Path | What it is |
|---|---|
| `MOCS1_Project_Percolation_Sims_{ECcore,iML}.ipynb` | Main analysis. The two notebooks are the same apart from `MODEL_ID` (`"textbook"` / `"iML1515"`). Cells are tagged A2–A3 (mean-field theory), B0–B8 (COBRA model, degree fits, essentiality, complexity sweep B4, μ B5, figures B6/B6b, richness B7, joint phase diagram B8) and C1 (centrality-targeted percolation, iML only). |
| `MOCS1_Project_Random_Network_Comparisons.ipynb` | Real network vs degree-preserving randomized networks (n = 1000 ensemble). |
| `data/*.npz` | Cached sweep outputs and **the source of truth** for figures (keys below). 13 files, moved from the repo root in Stage A. |
| `data/degree_fits_{textbook,iML1515}.csv` | Notebook B2b's degree-fit tables; `scripts/compute_meanfield_inputs.py` checks against them. |
| `archive` branch | Copy of `main` before Stage D. Holds the removed old files: `results/` (the PNGs the Dec 4 draft and slides use), `old_results/`, `percolation_sims.ipynb`, `prelim_view.ipynb`, `MOCS1_Project_Percolation_Sims_Including_Targeted_Perc.ipynb`. View one with `git show archive:results/<name>.png`. `FIGURE_REFACTOR_PLAN.md` is not on it; it is in `figure-refactor` history (before Stage D). |
| `percfba/style.py` | Sizes, rcParams, colors, labels, `save_fig`. |
| `percfba/paths.py` | `data(name)` looks only in `data/`, with no root fallback, so it raises if a file is missing. |
| `percfba/model.py` | COBRA model → bipartite graph, reaction classes, media; `load()` (no FBA). Replaces `network_pipeline.ipynb`. |
| `percfba/meanfield.py` | Mean-field AND-OR percolation, empirical degree pmfs, Zipf producer fit, `K_PRECURSORS`. |
| `percfba/sweeps.py` | `bisect_threshold`, `p_grow`, `wilson` (binomial CI). |
| `percfba/randomize.py` | Degree-preserving rewiring and structure checks, copied from the Random_Network_Comparisons notebook. |
| `scripts/` | Compute/extract scripts that wrote the newer `data/*.npz` (`compute_meanfield_inputs`, `compute_targeted_iML1515`, `compute_random_structure`, `extract_random_ensemble`), with their `.log` files. Cobra/Gurobi ones run in M3 (see Hard rules). |
| `figures/figNN_<topic>.py` | One script per paper figure. Each reads only `.npz` and writes `out/paper/<name>.{pdf,png}`. |
| `figures/slides/` | Empty; slide variants are out of scope. |
| `out/paper/*.{pdf,png}` | Full-resolution figures. Git-ignored (`.gitignore`), so a fresh clone must run the figure scripts. |
| `out/paper/lowres/` | Low-resolution copies, tracked in git. |
| `figures.yaml` | Manifest: script, inputs, outputs, the `archive:results/` file it replaces, and where it is used (paper label, slide number). |

Cached data keys (all in `data/`):
- `complexity_{textbook,iML1515}.npz`: `phis, orders, nstar_fba, S_mf, N, E`
- `mu_iML1515.npz`: `phis_mu, mu_bar`
- `richness_{ec_core,iML1515}.npz`: `fs, nstar_f, S_mf_f, M, E_m`. Note the `ec_core` name here; the complexity files use `textbook`.
- `joint_{ec_core,iML1515,iML1515_zoomed}.npz`: `f_vals, phi_vals, viable, mf`
- `meanfield_inputs_{textbook,iML1515}.npz` (from `scripts/compute_meanfield_inputs.py`): `sub_pmf, prod_pmf, f_supplied, k, k_all, zipf_alpha, zipf_alpha_se, zipf_n, zipf_p0, zipf_prod_pmf, zipf_sens`, degree fits (`deg_names, fit_modes, fit_cols, deg_fits, deg_0..3, pl_ccdf_0..3`), counts (`n_internal, n_exchanges, n_non_currency, n_halves`) and version stamps.
- `targeted_iML1515.npz` (from `scripts/compute_targeted_iML1515.py`): `metrics, nstar, N, n_reps, alpha, pareto_shape, seed` and version stamps.
- `random_ensemble_1000.npz` (from `scripts/extract_random_ensemble.py`): `seeds, categories, {iml,core}_{cat,missing_sv0,missing_paths,n_prec}, source`.
- `random_structure_iML1515.npz` (from `scripts/compute_random_structure.py`): `nodes, is_reaction`, seeds, and per network (`real_*` / `rand_*`) `pos, edges`, zone and reachability counts, `bio_*` precursor checks, `growth`.

## Commands

There is no build system, test suite or linter. Use the anaconda base Python (`python`, which has cobra 0.30, numpy, scipy and matplotlib):

```bash
python figures/fig03_complexity.py   # prints summary stats, writes out/paper/fig03_complexity.{pdf,png}
python figures/fig04_richness.py
```

To view a result, open the PNG in `out/paper/` with the Read tool.

Fresh clone: the full-resolution `out/paper/*.{pdf,png}` are not in git, and the paper (Overleaf `figures/`) uses those PDFs. Regenerate them first with `for f in figures/fig*.py; do python "$f"; done` (about 3 min), then discard the lowres churn (below).

Re-running a script also rewrites the tracked `out/paper/lowres/*`, which then differ only in metadata (the git hash `save_fig` stores). Discard that churn with `git checkout -- out/paper/lowres` unless a figure really changed.

## Hard rules

- **Never run FBA sweeps** (notebook cells B4, B5, B7, B8, C1 or the random ensemble). They take hours, and the cached `.npz` files are authoritative. If a figure needs data that was never saved (for example the C1 thresholds or the random-ensemble DataFrames), ask before computing anything.
- **Don't edit the notebooks.** They are frozen: they still read and write `.npz` at the repo root, so after Stage A they no longer find the files in `data/`. That is intended. Any root `.npz` a notebook writes is stray and is ignored by `paths.data()`.
- Figure scripts never call `plt.savefig`. Save only through `style.save_fig(fig, name, target, inputs=...)`, which records the git hash and the input files.
- Work one figure at a time. Render it, compare it with the matching `archive:results/` PNG (`git show archive:results/<name>.png > <scratchpad>/<name>.png`), show the user, and wait for approval before starting the next.
- Run cobra/Gurobi compute scripts in a fresh M3 conda process (anaconda base has only GLPK). See the progress memory for the exact `env -i` command.

## Writing a figure script

Copy the pattern in `figures/fig03_complexity.py`:
- Add the repo root to `sys.path`, then `from percfba import style, paths`.
- Define `inputs()`, `load(model)`, `panel_*(ax, r, legend=...)`, `plot(axes)` and `make(target)`. `__main__` calls `make("paper")` and then `save_fig`. Print the summary numbers that belong in the caption.
- Reuse helpers instead of copying them: import `K_PRECURSORS` from `percfba.meanfield` and `wilson`, `p_grow` from `percfba.sweeps`, as fig03 and fig04 do. Put any new shared helper in `percfba/`, not in a figure script.
- Add an entry to `figures.yaml`.

Style conventions:
- Paper figures are `style.size("paper_full", aspect)` (7.0 in wide) with 8 pt DejaVu Sans, use `layout="constrained"`, and are saved at 300 dpi as PDF and PNG.
- No titles. Use bold `(a)`, `(b)` panel letters from `style.panel_labels`, with the model name as a row header. Stats that used to sit in titles (mean ± SD, KS p) go in the caption or in a small in-panel note.
- Legends: in multi-panel grids, put one legend under each column with `style.legend_below`. `legend=True` places it inside the panel, which suits slides.
- Colors come from `style.C`, one meaning each: FBA C0 (CI band alpha 0.25), null black dashed, mean-field Sᵏ C3 dotted, mean-field S C3 solid, μ C2. For heatmaps use `style.SEQ_CMAP` with `style.pgrow_norm()` (LogNorm 1e-4..1) and a single colorbar.
- Labels: `style.MODEL_LABEL` ("*E. coli* core", "*i*ML1515") and `style.LABEL` for axes, in lowercase. File-name slugs are `core` and `iml1515` (`style.MODEL_SLUG`).

## CLEANUP STAGES

Cleanup continues on branch `figure-refactor` (merged into `main` once after Stage D; merge again when the cleanup is finished). All ten paper figures are committed. Work through the stages in order A (done) → D (done) → B (`paper_edits.md` written; waiting for the user to apply it in Overleaf and answer its FLAG items) → **E**. Do one stage per session, make one commit per stage, and show the user the diff summary before each commit. Slides (`out/slides/`, pptx) are out of scope.

User decisions (2026-12-07):
- Q1, old files: **delete them with `git rm`**, not an in-repo `archive/`. Before deleting, create a branch `archive` from the current `main` tip (`git branch archive main`), so `main`'s copy stays reachable as the archive. Check first that the files to delete exist on `main` (`git ls-tree -r --name-only main`). Anything that exists only on `figure-refactor` would be lost from the archive, so flag it. After cleanup, `figure-refactor` merges into `main`. Don't push or merge without asking.
- Q2, paper tex: it lives only in **Overleaf**; there is no local copy (`../Project.zip` holds a stale Dec 4 `project_draft.tex`). Do not edit tex locally. Stage B produces a list of edits for the user to apply (see the recommendation in Stage B).
- Q3, `paths.py` root fallback: **removed** (done in Stage A).


### Stage A: `.npz` files → `data/` (DONE)
Verified: all 10 figure summaries were identical before and after the move, and all 10 PNGs matched pixel for pixel.

1. `git mv` all 13 root `*.npz` files into `data/`.
2. Point the output path in each of these at `ROOT / "data"`:
   `scripts/compute_meanfield_inputs.py`, `scripts/compute_targeted_iML1515.py`,
   `scripts/compute_random_structure.py`, `scripts/extract_random_ensemble.py`.
   Grep for any other `ROOT / "*.npz"` or bare `.npz` path in `scripts/`, `percfba/` and `figures/`.
3. Add `data/` to every `inputs:` path in `figures.yaml`, and update its header comment and the
   `paths.py` docstring.
4. Check: re-run every `figures/fig*.py`. Their printed summaries must match the ones from
   before the move (save them to the scratchpad first). Compare each `out/paper/*.png` with
   its pre-move copy pixel by pixel using numpy. Bytes will differ because `save_fig` stores
   the git hash.

### Stage D: remove the old files (DONE)
Created `archive` from `main` (all removed files were identical there), then `git rm`'d `results/`, `old_results/`,
`percolation_sims.ipynb`, `prelim_view.ipynb`, `MOCS1_Project_Percolation_Sims_Including_Targeted_Perc.ipynb` and
`FIGURE_REFACTOR_PLAN.md` (kept only in `figure-refactor` history, by user choice). `git mv`'d the two
`degree_fits_*.csv` into `data/` and repointed `compute_meanfield_inputs.py` (not run). Docstrings and
`figures.yaml` `replaces:` now say `archive:results/...`.

### Stage B: point the paper at `out/paper/*.pdf`
Recommended workflow (the tex is only in Overleaf; the user still has to confirm it at the start of Stage B):
- Ask the user for the **current** tex. In Overleaf, Menu → Download → Source, saved to the scratchpad or `../`. Do not
  use the stale `project_draft.tex` in `../Project.zip`. Read it, never edit it.
- Write `paper_edits.md` at the repo root. For each figure give the exact old LaTeX block → the new block
  (`\includegraphics[width=\textwidth]{figures/figNN_<topic>.pdf}`), the new caption, and every flagged
  sentence that cites the old subfigure or panel letters. The user pastes these into Overleaf.
- The user uploads the 10 full-res PDFs from `out/paper/` into an Overleaf folder `figures/`, keeping
  the file names, so the names in the repo and in Overleaf match.
- Remove `paper_edits.md` in Stage E once the user confirms it has been applied (or keep it if asked).
- Use the `replaces:` fields in `figures.yaml` as the old → new map.
- Five figures merged two old PNGs into one: fig02, fig04, fig05, figA1 and figA2.
  - Collapse their subfigure blocks into one `\includegraphics`.
  - Flag any text that refers to the old subfigure or panel letters.
- Captions: fold in the numbers from the figure-refactor-progress memory and the scripts'
  printouts:
  - fig03 mean ± SD
  - fig04 f*
  - fig05 thresholds
  - fig08 Mann–Whitney p
  - fig02 fit table
  - fig07 panel stats
- Fix the `analytical_mdl` caption: Zipf α, not Poisson λ.
- The tex reads full-resolution PDFs, which are not in git. Note in CLAUDE.md that a fresh
  clone must run `for f in figures/fig*.py; do python "$f"; done` first (about 3 min).

### Stage E: docs
- **CLAUDE.md:** remove the "still at repo root" caveats.
- **Memory:** update `figure-refactor-progress.md`. It still says fig02 is awaiting approval;
  fig02 is committed.
- **figures.yaml:** replace the TODO paper labels and slide numbers for fig06 and fig07
  with the real ones once the user confirms them.
