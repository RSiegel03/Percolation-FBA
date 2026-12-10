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

## Graphify (local code graph)

A local graphify index lives in `graphify-out/` (git-ignored) and is served by the `graphify` MCP server
(local scope, stdio; tools such as `query_graph`, `get_neighbors`, `affected`, `list_prs`, `get_pr_impact`, `triage_prs`).
It covers the `.py`, `.md` and `.yaml` files, not the notebooks or `.npz`.
- Git hooks in `.git/hooks` (`post-merge`, `post-rewrite`, `pre-push` → `graphify-reindex.sh`) re-index in the background
  with no LLM on every local pull and push. Log: `~/.cache/graphify-rebuild.log`. Skip once with `GRAPHIFY_SKIP_HOOK=1`.
- Saved community labels survive re-indexing when a community is unchanged. To name new communities with Claude Haiku:
  `GRAPHIFY_BACKEND=claude-cli GRAPHIFY_CLAUDE_CLI_MODEL=haiku graphify label . --missing-only`.
- Repository memory: after a graph question whose answer turned out useful, wrong or a dead end, record it with
  `graphify save-result --question "..." --answer "..." --nodes <labels> --outcome useful|dead_end|corrected [--correction "..."]`.
  `graphify reflect --graph graphify-out/graph.json` summarizes these into `graphify-out/reflections/LESSONS.md`.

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

Cleanup continues on branch `figure-refactor` (merged into `main` once after Stage D; merge again when the cleanup is finished). All ten paper figures are committed. Work through the stages in order A (done) → D (done) → B (`paper_edits.md` written; waiting for the user to apply it in Overleaf and answer its FLAG items) → **E** → F (replace the notebooks; needs the user's go-ahead). Do one stage per session, make one commit per stage, and show the user the diff summary before each commit. Slides (`out/slides/`, pptx) are out of scope.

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

### Stage F: remove reliance on the three notebooks (TODO, not started)
Goal: every piece of code and knowledge in `MOCS1_Project_Percolation_Sims_{ECcore,iML}.ipynb` and
`MOCS1_Project_Random_Network_Comparisons.ipynb` lives in `percfba/`, `scripts/` or docs, so the
notebooks can be `git rm`'d. Review found (2026-12-10) that they are **not yet redundant**. Start by showing the
user this list and asking which tasks to do. Each task is a copy of code only: the Hard rules still apply, so
**never run a sweep** to test a port. Leave the notebooks unedited until F7.

Already ported (no work needed): cell 1 helpers → `percfba/sweeps.py`; A2, B2 → `percfba/meanfield.py`;
B0/B1 → `percfba/model.py`; A3 → fig01; B2b/B2c/B2d → `scripts/compute_meanfield_inputs.py` (checks against
hard-coded `EXPECTED` values and `data/degree_fits_*.csv`, not the notebook) + figA1/figA2/fig02; B6b → fig03;
B7/B8 plots → fig04/fig05; C1 → `scripts/compute_targeted_iML1515.py` + fig08; Random nb cells 0/2 →
`percfba/randomize.py` + `scripts/compute_random_structure.py` + fig07; Random nb cell 6 plot → fig06.

- [ ] **F1. FBA sweeps → `percfba/sweeps.py`** (the docstring already says "The sweeps themselves (B4-B8, C1) move
  here later"). Copy them as functions that take the `percfba.model.load()` namespace instead of notebook globals:
  - `essentiality(ns)` (B3): `E_complete`, `E_minimal`, `E_m`. Uses `single_reaction_deletion`.
  - `complexity_sweep(ns, n_reps=100, seed=1)` (B4): returns `orders, nstar_fba`.
  - `mu_sweep(ns, orders, nstar, phis_mu=linspace(0,1,51))` (B5). Needs `mu_full` (complete-medium `slim_optimize`).
  - `richness_sweep(ns, n_reps=100, seed=2)` (B7).
  - `joint_sweep(ns, n_reps=20, seed=3, n_phi=25, n_f=25)` (B8). The iML notebook used `n_phi=50`, so make it a parameter.
  - Optional: `logistic_fit` (cell 1). It is used only in B4's printout, not in any figure.
  - Keep the RNG call order exactly as in the notebook (e.g. B8 draws `order` before `ex_order` in each
    replicate), so a future rerun reproduces the cached `.npz`.
  - Check by diffing the function bodies against the notebook cell source (extract with `json` into the
    scratchpad), not by running them. A tiny smoke test (e.g. `textbook`, `n_reps=2`) still runs FBA: ask first.
- [ ] **F2. `scripts/compute_sweeps.py <model> <sweep>`**: a CLI wrapper around F1 that writes the same keys and file names as
  the notebooks (`complexity_*`, `mu_*`, `richness_*`, `joint_*` in `data/`). Note the inconsistent `ec_core` vs
  `textbook` slug in the richness and joint names. It must refuse to overwrite an existing `data/*.npz` without a
  `--force` flag. Do not run it. Add the M3 `env -i` run command to its docstring.
- [ ] **F3. C1 helpers.** Optionally move `get_internal_centrality_scores` and `heavy_tail_removal_order` from
  `scripts/compute_targeted_iML1515.py` into `percfba/` (e.g. `percfba/targeted.py`). They already live outside the
  notebook, so this task is only tidying.
- [ ] **F4. Random ensemble.**
  - Copy `classify_randomized_runs` (Random nb cell 4) into `percfba/randomize.py`, together with `OUTCOME_CATS`
    and the open-exchange bounds. Skip the plotting (fig06 replaces it).
  - Add `scripts/compute_random_ensemble.py` (seeds 0..999, not run).
  - **`scripts/extract_random_ensemble.py` reads the notebook JSON (cell 6) as its input.** Before F7, decouple it.
    Ask the user which way:
    - (a) save cell 6's lists to a plain data file (e.g. `data/random_ensemble_1000_lists.json`) and point
      the script at it;
    - (b) mark the script as historical and have it read `git show archive:MOCS1_Project_Random_Network_Comparisons.ipynb`.
  - `data/random_ensemble_1000.npz` already exists and stays the source of truth.
- [ ] **F5. Keep the notebooks' knowledge.** Copy the markdown "Notes" cells to a tracked doc (e.g.
  `docs/notebook_notes.md`): B2b, B2c and B2d for both models, plus Random nb cell 7 "Takeaways" (24.7% grow,
  64.1% have paths, source drop 11.6% → 1.9%, …). Add the key printed outputs too (B1 growth rates, B3 `E`/`E_m`,
  B4 φ* and the theory gap Δ, B7 f*), copied from the saved cell outputs, not recomputed. Cross-check against
  `paper_edits.md` and the captions.
- [ ] **F6. Provenance.** Docstrings in `percfba/*.py` and `scripts/*.py` cite notebook cells ("copied from
  ...ipynb cell N"). Keep them, but change them to `archive:<notebook>` once F7 is done.
- [ ] **F7. Delete** (only after the user approves, following the Q1 pattern):
  - Confirm that the `archive` branch already holds all three notebooks (`git ls-tree --name-only archive | grep ipynb`;
    true on 2026-12-10). The working ECcore copy differs from HEAD only in notebook metadata, with the same
    sources and outputs, so nothing is lost.
  - `git rm` the three notebooks.
  - Update `README.md` (untracked as of 2026-12-10; ask whether to commit it). Its layout tree and §§ on the
    notebooks need changing.
  - In this file, update the Layout table rows and the Hard rules: "Never run FBA sweeps (notebook cells B4 …)"
    → name the F1/F2 functions; drop "Don't edit the notebooks".
  - Show the diff summary, then make one commit.
