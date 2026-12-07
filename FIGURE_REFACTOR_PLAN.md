# Figure generation: audit and refactoring plan

_Reviewed 2026-12-07. Planning only: no notebook, draft or slide was changed._

Sources checked:

- Shared folder: `pipeline/` (all notebooks, `.py` files, `fits/`, `notebooks_with_fig/`, `preview_figs/`), `draft/report_draft.tex`, `draft/revised_dec4/` (tex, `results/`, `overleaf_update.zip`), `presentation/…_v2.pptx`, `proposal/presubmission_revised.tex`.
- Local `Final_Project/Code/` (read only): `results/*.png`, the cached `.npz` files, and two notebooks that are not in the shared folder: `MOCS1_Project_Random_Network_Comparisons.ipynb` and `MOCS1_Project_Percolation_Sims_Including_Targeted_Perc.ipynb`.

To decide which copies were the same, I compared pixels, not file sizes. Files that differed only in PNG compression count as identical.

---

## 1. Short version

1. **Local `Code/results/` is the real source of truth.** Every figure in the Dec 4 draft and in the slides matches a file there pixel for pixel. The PNGs in `pipeline/fits/` are an older Dec 2 render. Each one differs from the current version in about 7–8% of its pixels.
2. **Four figures in the draft come from no code that is in the repo as written.** `analytical_model.png`, `random_outcomes_1000.png` and `random_vs_real_structure.png` were renamed by hand from what the code saves. Slides 4–5 use cropped panels that no script produces.
3. **Styling is set separately in each cell.** Five different font scales, three DPIs (100/200/300), two colors for "mean-field", two capitalisations of axis labels, and the model shown as "textbook", "E. coli core" or "EC_Core" depending on the figure.
4. **The same plotting code is in four notebooks.** Two copies of B6b both write `complexity_both.png`, so whichever notebook ran last wins.
5. **One caption is wrong.** Fig. `analytical_mdl` says "Poisson … λ = 3, 4, 6". The figure (cell A3) shows Zipf producer distributions with α = 0.5, 1.0, 1.5, 2.0.

The fix: one style module, one figure script per paper figure that reads cached `.npz` results, one output folder, and one manifest that maps figures to the paper and slides.

---

## 2. Inventory: what produces what

### 2.1 Notebooks and scripts → files saved

| Source (cell) | Saves as (`results/…`) | In local `results/`? | Notes |
|---|---|---|---|
| ECcore nb, A3 | `EC_Core_mean_field_percolation.png` (dpi 300) | yes | The iML notebook has no A3 figure |
| both nbs, B2b | `degree_distributions_{MODEL_ID}.png` | yes (both models) | ECcore cell not re-run since the merge (no output in nb) |
| both nbs, B2c | `zipf_fit_{MODEL_ID}.png` | yes | same |
| both nbs, B2d | `analytical_model_fitted_{MODEL_ID}.png` | yes | same |
| both nbs, B6 | `complexity_{MODEL_ID}.png` | iML only | `complexity_textbook.png` has never been saved |
| **both** nbs, B6b | `complexity_both.png` | yes | Same code twice; the last run wins |
| both nbs, B7 | nothing saved (`plt.figure` only) | `richness_ec_core.png`, `richness_iML1515.png` | Saved by hand or by code not in the nb; names use `ec_core`, not `textbook` |
| both nbs, B8 | nothing saved | `joint_ec_core.png`, `joint_iML1515.png`, `joint_iML1515_zoomed.png` | same; the zoomed grid has no cell of its own |
| iML nb / Targeted_Perc nb, C1 | nothing saved | `ordered_percolation_iML1515.png` | legend says "Uniform Random (B4)" (a notebook cell reference) |
| Random_Network_Comparisons nb, cell 2 | `network_comparison_iML1515.png` (dpi 150) | **no**; `random_vs_real_structure.png` (dpi 100) is used instead | renamed and re-rendered outside this code |
| Random_Network_Comparisons nb, cell 6 | `failure_modes_n1000.png` (dpi 150) | **no**; `random_outcomes_1000.png` (dpi 100) | same |
| ? | — | `analytical_model.png` (1490×461, about 100 dpi) | same plot as `EC_Core_mean_field_percolation.png` but low-res; no `savefig` writes this name |
| `percolation_sims.py` | nothing saved | — | `preview_figs/A3…B8` (Nov 30) are from this older version; unused |
| `network_pipeline.py/.ipynb`, `random_network_review/*.py`, `prelim_view.ipynb` | no figures (prelim_view: an inline scatter only) | — | `ecoli_core_prelim.png` in the proposal comes from `old_results/` |

Notebook copies: `pipeline/notebooks_with_fig/*.ipynb` = local `Code/*.ipynb` (same size). `pipeline/fits/*.ipynb` are Dec 2 snapshots. `fits/backup/*_before_merge.ipynb` = local `old_results/`. `fits/MOCS1_…_iML_fits.ipynb` has the long-comment version of B2b–B2d and no outputs. The saved outputs in the ECcore notebook are from **before** the B2b–B2d merge (same execution counts as the backup), so the notebook does not show the figures it claims to make.

### 2.2 Where each figure is used

| Figure | Dec 4 draft (`project_draft_revised.tex`) | `report_draft.tex` | Slides (v2) | Copies in shared folder |
|---|---|---|---|---|
| `analytical_model.png` | Fig. analytical_mdl (**wrong caption**) | same | — | none (local only) |
| `analytical_model_fitted_textbook/iML1515` | Fig. analytical_fitted | same | slide 4 = **crop** of iML panels 1–2 | `fits/` (stale) |
| `complexity_both.png` | Fig. complexity | `\figtodo` | slide 5 = **two crops** (rows a–b, e–f) | `revised_dec4/results`, `notebooks_with_fig`, zip (all current) |
| `richness_ec_core/iML1515` | Fig. richness | `\figtodo` | slide 6 (both) | none (local only) |
| `joint_ec_core/iML1515/iML1515_zoomed` | Fig. phase | `\figtodo` | — | none |
| `random_outcomes_1000.png` | Fig. random | `\figtodo` | slide 7 | `revised_dec4/results`, zip |
| `random_vs_real_structure.png` | Fig. random_structure | — | — | `revised_dec4/results`, zip |
| `ordered_percolation_iML1515.png` | Fig. targeted | `\figtodo` | slide 8 | none |
| `degree_distributions_iML1515.png` | Appendix fig. degrees | — | — | `revised_dec4/results` (current), `fits/` (stale) |
| `zipf_fit_textbook/iML1515` | Appendix fig. zipf | — | — | `revised_dec4/results` (current), `fits/` (stale) |

**Made but never used:** `EC_Core_mean_field_percolation.png` (the hi-res copy of `analytical_model.png`), `complexity_iML1515.png`, `degree_distributions_textbook.png`, `preview_figs/*` (5), and all of `pipeline/fits/*.png`.

**Used, with no code that writes the file:** `analytical_model.png`, `richness_*`, `joint_*`, `ordered_percolation_iML1515.png`, `random_outcomes_1000.png`, `random_vs_real_structure.png`, and slide images 1–3.

`overleaf_update.zip` holds only 6 of the 17 PNGs the Dec 4 tex needs. The other 11 must already be in Overleaf, so Overleaf is a fourth place figures are stored and it can't be checked from here.

---

## 3. Inconsistencies found

**Style**

- Font scale: `complexity_both` uses figsize 17×7.5 with size-8 legends, so it is barely readable at `\textwidth`. `richness_*` draws text about 3× larger than its neighbours, from a larger rcParam set somewhere. The `random_*` figures use their own explicit sizes 8.5–11.5 and bold titles.
- DPI: 300 (A3), 200 (most), 150 in code but 100 in the files used (random network), about 100 (`analytical_model.png`).
- Colorbars: horizontal below the axes (A3) or vertical at the side (B2d, B8). Linear 0–1 in `percolation_sims.py` B8 and LogNorm 1e-4–1 in the notebooks.
- Grid on (C1) vs off (everything else). Matplotlib default boxplot with orange medians (C1).

**Color meaning**

- Mean-field Sᵏ: red dotted in `complexity_both`, orange dotted in `complexity_iML1515` and `richness_*`.
- Red also means "Fails missing path" and "Strict mass balance" in the random figures, and "closeness" in C1.
- tab10 C0–C3 mean α values in A3, f values are line styles in B2d, and centrality metrics in C1. No mapping is shared.

**Labels and naming**

- The model is called `textbook` (titles of zipf/degree/B2d), "E. coli core" (B6–B8; not italic, though the tex uses `\emph{E.\ coli}`), `EC_Core` / `ec_core` (file names), and `iML1515` vs `$i\it{ML1515}$` (iML B6 title).
- Axis label case: "complexity φ" vs "Complexity φ" vs "Complexity φ (fraction of internal reactions kept)". The bare "φ" is also used.
- The same quantity f is called "richness f", "Richness fraction f" and "supplied fraction f".
- Some titles inside figures repeat the caption (e.g. "E. coli core: growth probability vs nulls"). Others are notebook-speak ("A3 substrate pmf", "Uniform Random (B4)").
- File names mix `{MODEL_ID}` (`textbook`) with hand names (`ec_core`, `EC_Core`), and topic names (`random_outcomes_1000`) with the code's names (`failure_modes_n1000`).

**Content (outside the refactor itself, but found along the way)**

- The Fig. analytical_mdl caption describes Poisson λ = 3, 4, 6. The plot is Zipf α = 0.5–2.0 with f = 0.05/0.1/0.15. The code comment in A3 still says Poisson too.
- `degree_distributions_*`: the lognormal fits report μ ≈ −993, σ ≈ 26, which looks like a fit that didn't converge. Worth a look before the appendix is final.
- `joint_iML1515.png` is almost all one color at full range. The zoomed version is the informative one.

---

## 4. Target structure

```
Code/
  percfba/                    # importable package (code moved out of notebooks)
    model.py                  # model_to_graph, reaction classes, media (B0–B1)
    meanfield.py              # mean_field_curve, pmfs, Zipf fit (A2, B2, B2c)
    sweeps.py                 # complexity / richness / joint / targeted sweeps (B4–B8, C1)
    randomize.py              # degree-preserving rewiring + failure classification
    style.py                  # ONE place for rcParams, palette, labels, save_fig()
  compute/                    # slow, run rarely; write data/*.npz (+ a meta json)
    run_sweeps.py  --model textbook|iML1515
    run_random_ensemble.py --n 1000
  data/                       # cached results (the .npz files already present)
  figures/
    fig01_meanfield_synthetic.py
    fig02_meanfield_fitted.py
    fig03_complexity.py
    fig04_richness.py
    fig05_phase.py
    fig06_random_outcomes.py
    fig07_random_structure.py
    fig08_targeted.py
    figA1_degree_distributions.py
    figA2_zipf_fit.py
    slides/                   # slide-specific layouts, built from the same functions
      s04_theory.py  s05_complexity.py  ...
    make_all.py               # or a Makefile: runs every fig script
  out/
    paper/   fig03_complexity.pdf  (+ .png)
    slides/  s05_complexity.png
  figures.yaml                # manifest (see §6)
  notebooks/                  # exploration only: import percfba, never savefig
```

Rules:

1. **Compute and plot are separate.** Sweeps (hours of FBA) write `data/*.npz`. Figure scripts only read `data/` and finish in seconds, so restyling never re-runs FBA. B6b already works this way, so this extends what you already do.
2. **One script per paper figure.** It writes exactly the file the tex includes. No renaming or cropping by hand.
3. **Every save goes through `style.save_fig(fig, name, target="paper"|"slides")`.** It fixes the folder, format, DPI and metadata (git hash, input `.npz`). No direct `plt.savefig` calls.
4. **Notebooks don't save figures.** They may call `figures.fig03_complexity.plot(ax=…)` to preview.
5. **One output folder** (`out/`) that Overleaf syncs from. Delete or archive `pipeline/fits/*.png`, `notebooks_with_fig/complexity_both.png`, `preview_figs/` and `revised_dec4/results/` after the switch.

---

## 5. `style.py` contents

```python
# sizes: paper = single column 3.4 in / full width 7.0 in; slides = 13.33 x 7.5 in canvas
WIDTH = {"paper_full": 7.0, "paper_half": 3.4, "slide_full": 12.0, "slide_half": 5.8}
RC = {"paper": {"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7, ...},
      "slides": {"font.size": 16, "axes.labelsize": 16, "legend.fontsize": 13, ...}}

# one meaning per color, used everywhere
C = {"fba": "C0", "ci": "C0 @ alpha .25", "null": "black --", "meanfield": "C3 :",
     "mu": "C1", "grow": "#2ca25f", "fail_sv": "#ff9f1c", "fail_path": "#d62728",
     "targeting": {"uniform": "black", "degree": ..., "excess": ..., "betweenness": ..., "closeness": ...}}
SEQ_CMAP = "viridis";  PGROW_NORM = LogNorm(1e-4, 1)   # all phase maps

# one name per model and quantity
MODEL_LABEL = {"textbook": r"$E.\ coli$ core", "iML1515": r"$i$ML1515"}
MODEL_SLUG  = {"textbook": "core", "iML1515": "iml1515"}     # for file names
LABEL = {"phi": r"complexity $\phi$", "f": r"richness $f$", "S": r"producible fraction $S$",
         "pgrow": r"$P_{\rm grow}$", "phistar": r"threshold $\phi^*_i$"}

def use(target): ...          # apply RC[target]
def panel_labels(axes): ...   # (a), (b), … in one position and font
def save_fig(fig, name, target): ...   # out/<target>/<name>.pdf + .png @ 300 dpi, embed metadata
```

Decisions behind it:

- Paper figures are vector PDF (PNG at 300 dpi only for the network drawings, which are too heavy as vectors). Slides use PNG at 200 dpi.
- No titles inside paper figures; the caption carries them. Panel letters only. Slide versions may keep short titles.
- Mean-field is always red dotted and null is always black dashed, matching `complexity_both`, the main result figure.
- The random-network failure colors (green/orange/red) stay, but red then means "fails" only in that figure. Mean-field moves to C3 and is never used in the same figure.

---

## 6. Naming scheme and manifest

File names: `fig<NN>_<topic>[_<model>]` for the paper, `figA<N>_…` for the appendix, `s<slide>_<topic>` for slides. Model slugs are only `core` and `iml1515`.

`figures.yaml` is the single answer to "where is this used and how is it made":

```yaml
fig03_complexity:
  script: figures/fig03_complexity.py
  inputs: [data/complexity_textbook.npz, data/complexity_iML1515.npz, data/mu_iML1515.npz]
  used_in: [paper: fig:complexity, slides: 5]
  size: paper_full
```

`make_all.py` reads this file and runs any script whose inputs or code are newer than its output. A short check can list tex `\includegraphics` and pptx media that are not in the manifest. That would have caught every "no source" row above.

---

## 7. Migration map (current → new)

| Current | New script / output | Change while porting |
|---|---|---|
| ECcore A3 → `EC_Core_mean_field_percolation.png` / `analytical_model.png` | `fig01_meanfield_synthetic` | Fix the caption (Zipf α, not Poisson λ) and the A3 comment; one colorbar orientation |
| B2d ×2 | `fig02_meanfield_fitted` (core + iML stacked in one figure) | Model labels; "A3 substrate pmf" → "synthetic substrate pmf" |
| B6b ×2 (+ B6 single-model) | `fig03_complexity`; slide crops → `s05_complexity` (panels a,b,e,f, slide fonts) | Remove the duplicate B6b; drop single-model B6 or keep as a notebook preview |
| B7 ×2 (no save) | `fig04_richness` (two panels, shared y) | Same legend for both models (k shown for both) |
| B8 ×2 + zoomed (no save) | `fig05_phase` | Consider dropping the full-range iML panel and keeping the zoomed one |
| Random_Network nb cell 6 | `fig06_random_outcomes` from `data/random_ensemble_1000.npz` | Need to save the 1,000-run results to data/ (they currently exist only as the plotted DataFrames) |
| Random_Network nb cell 2 | `fig07_random_structure` | Fix the layout seed; save positions to data/ so the drawing is reproducible |
| C1 (iML nb / Targeted_Perc nb) | `fig08_targeted` | Drop "(B4)"; targeting colors from `style.C`; lowercase labels |
| B2b | `figA1_degree_distributions` (both models) | Check the lognormal fit first |
| B2c | `figA2_zipf_fit` (both models) | Model labels |
| slide 4 crop | `s04_theory` | Calls the fig02 plotting function with `target="slides"` |

## 8. Suggested order of work

1. Add `percfba/style.py` and `figures.yaml`. Port `fig03_complexity` first (inputs are already cached as `.npz`, and it is the most-cited figure). Check the output against the current PNG.
2. Port fig04, fig05 and fig08. B7, B8 and C1 already have `.npz` caches for the richness and joint sweeps. C1 needs its thresholds saved.
3. Move model/mean-field code into `percfba/`, then port fig01, fig02 and the appendix figures.
4. Save the random-network ensemble to `data/`, then port fig06 and fig07.
5. Point the tex at `out/paper/*.pdf`, rebuild slides 4–8 from `out/slides/`, and archive the old `results/` copies.
6. Fix the Fig. analytical_mdl caption (this can happen right away, without waiting for the refactor).
