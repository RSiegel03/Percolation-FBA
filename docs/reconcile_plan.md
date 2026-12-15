# Paper vs codebase reconciliation plan

Dec 11, 2026 · @Ryan

I audited project\_draft.tex (Project.zip, Dec 10) against the Code repo by re-running all 11 figure scripts and reading every data/\*.npz and notebook printout. 18 groups of values disagree with the code or figures (M1–M18), 10 groups have no code in the repo that produces them (U1–U10), and 20 groups match. Ryan approved this plan on Dec 11, 2026, with the decisions recorded below. Implementation follows the session rules in the last section.

## Mismatches between paper and code

Each row is a value the paper states that the current code or cached data contradicts. "Code" values come from re-running `figures/*.py` on `data/*.npz` today. The proposed fix says which side changes: the paper, the code, or both.

| # | Paper location | Paper says | Code / data says | Source of code value | Proposed fix |
| --- | --- | --- | --- | --- | --- |
| M1 | Table 1, row "Reference media f" | 0.300 / 0.176, labelled as glucose minimal medium | `f_supplied`: fraction of non-currency metabolites that have an exchange, i.e. the complete medium mapped to mean-field f | `meanfield.degree_pmfs`, `meanfield_inputs_*.npz` | Paper: relabel "Mean-field supplied fraction at richness f = 1" and define it in Methods. Define this according to how the Code/Data column describes.&#32; |
| M2 | Table 1, §3.2, §3.3: mean-field φ\_c core 0.440, Δ 0.452 | 0.440 / 0.452 | Notebook rule (largest step on 0.01 grid) gives 0.440. `fig03` prints a different rule: 0.434 (core) and 0.9505 (iML, the left edge of its zoom window, so a bug) | `meanfield.mean_field_curve` vs `fig03._chi` | Code: one `phi_c()` helper in `percfba/meanfield.py`, used by every script. Paper: keep 0.440 if that rule is chosen.<br>Re-run all sweeps using 100 parameter-sweep-steps (50 if zooming) and 100 replicates.&#32; |
| M3 | Table 1, §3.2: iML φ\_c 0.890 | 0.890 | 0.890 is from the empirical producer pmf. Fig. 2 plots the Zipf-fitted pmf, where S still rises at φ = 1 (φ\_c = 1.00). Core Zipf φ\_c = 0.31 | `mean_field_curve` with `prod_pmf` vs `zipf_prod_pmf` | Paper: say φ\_c uses the empirical pmf. Fig. 2: add the empirical curve so the reader can see 0.890 |
| M4 | §3.2: "S ≈ 0.92 in both models, S^12 ≈ 0.38, S^61 ≈ 0.006" | mixes two pmfs | Empirical: S(1) = 0.923 / 0.930, S^k = 0.380 / 0.0121 (used in Fig. 3a and Fig. 5). Zipf: 0.912 / 0.918, S^k = 0.329 / 0.0056 (Fig. 2) | `fig02`, `fig03`, `fig05` printouts | Paper: use the empirical values (0.92 / 0.93; 0.38; 0.012) to match Figs. 3 and 5, and say Fig. 2 uses the fit |
| M5 | Table 1 row "Mean-field φ\_c (max χ)", §2.3 second bullet | empty | χ = S^k(1 − S^k) peaks at φ = 1 in both models because S^k < 0.5 everywhere, so this definition gives no threshold | computed from `complexity_*.npz` | Paper: drop the row and bullet. Ensure no figures calculate susceptibility wrt S or S^k. Ensure phi\_c is always calculated with the steepness/gradient of S.&#32; |
| M6 | Table 1 "Mean-field f\_c: none" | none | Scripts print f\_c = 0.010 (largest-step rule picks the first grid step). S(f) only spans 0.867–0.923 (core) and 0.873–0.930 (iML) | `fig04`, notebook B7, `richness_*.npz` | Code: return "none" when S has no interior jump. Paper unchanged.&#32; |
| M7 | Table 1 caption: "over 100 replicates for both models" | 100 | iML richness has 20 replicates | `richness_iML1515.npz` | Paper: "100 (complexity) and 100 / 20 (richness)" See M2, I want to correct all parameter sweeps.&#32; |
| M8 | §3.4 Joint sweep: "100 replicates" | 100 | Core and iML zoomed joint grids have 20 replicates (values in steps of 0.05). The μ̄ joint grid for iML has 50 | `joint_*.npz`, `mu_joint_*.npz` | Paper: 20. Also contradicts §5.5 Limitations, which already says 20. See M2 - all sweeps will use 100 replicates. |
| M9 | §5.5: "51-point φ grid resolved μ̄ at only a few points above the iML threshold" | stale | `mu_iML1515_zoomed.npz` has 51 points over φ ∈ \[0.95, 1\], 41 of them viable | `scripts/compute_mu.py` | Paper: delete the sentence |
| M10 | §4.2: iML μ̄ "between 0.87 and 1 at every grid point above threshold" | 0.87–1 | 0.62–1 (minimum 0.62 at φ = 0.965, few viable replicates) | `mu_iML1515_zoomed.npz` (figA3) | Paper: update to the new data, or quote μ̄ only where n\_viable ≥ 10 |
| M11&#32; (IGNORE -&#32; work from teammate) | §4.4 Targeted: "distributions overlap heavily" + TODO rank test | no test | fig08 already runs Mann–Whitney vs uniform: betweenness p = 0.008 (Bonferroni 0.032); degree 0.95, excess degree 0.07, closeness 0.25 | `fig08_targeted.py` | Paper: report the test; betweenness is the one significant shift (lower φ\*).&#32; |
| M12 (IGNORE -&#32; work from teammate) | §4.4: excess degree mean "0.991" | 0.991 | 0.9905 | `fig08` | Paper: 0.990 or 0.9905 |
| M13 | §4.6 text, Fig. 7 caption: randomized iML "seed 1", SCC 90.0%, source 1.8%, reach 96.0%, 76 stuck, missing precursor murein5px4p\_p | seed 1 values | Data is seed 0: SCC 89.8%, source 2.0%, sink 7.8%, isolated 0.4%, reach 96.3%, 70 stuck, missing 2ohph\_c. Notebook "Takeaways" cell gives a third set (1.9%, 90.0%, 96.1%, 73 stuck) | `random_structure_iML1515.npz`, `fig07` printout | Paper: use the seed-0 values everywhere (the paper text currently says "seed 1" in §4.6 and the Fig. 7 caption), and change any seed references to match code.&#32; |
| M14 | Table 2 Rand. iML column: 89.9 / 2.0 / 0.4 / 4.15 / 96.0; caption "about 73 stuck" | ensemble-like numbers | No saved ensemble structure stats exist. Seed 0 gives 89.8 / 2.0 / 0.4 / — / 96.3 / 70 stuck | none for the ensemble | Decision D3: new ensemble script (write a new ensemble script, but note -for  now- in the paper that the numbers are from one seed=0) |
| M15 | §4.5 Phase: iML "φ ≥ 0.96"; core "f ≥ 0.7 down to φ ≈ 0.78" | 0.96, 0.78 | φ ≥ 0.968; core φ ≥ 0.792 (grid point) | `fig05` printout | Paper: 0.97 and 0.79 |
| M16 | §4.2 text: KS p "≈ 10^-33" | 1e-33 | 7.6 × 10^-34 (Table 1 already says 8 × 10^-34) | `fig03` | Paper: 8 × 10^-34 |
| M17 | Table 1 row "Randomized networks that grow (relaxed)" | empty; typo "netwroks" | 100% core, 64.1% iML | `fig06` printout | Paper: fill and fix typo |
| M18 | §3.2 Fig. 1 text: "means α = 0.5, 1.0, 1.5, 2.0"; "S stays low and then rises sharply" | α called a mean | α is the Zipf exponent (mean K = 18.7, 11.1, 5.5, 2.8). For α = 1.5 and 2.0 there is no interior rise (fig01 φ\_c = 1.00) | `fig01` printout | Paper: "Zipf exponents α = …"; state k = 20 and n = 50 in the caption |

## Values with no code in the repo

These numbers may be right, but no script or cached file in the repo produces them, so a reviewer cannot check them. Most come from the base-structure analysis (Table 2 is wrapped in `\ashton{}`) or exist only as frozen notebook printouts.

| # | Paper location | Values | Where they live now | Proposed new code |
| --- | --- | --- | --- | --- |
| U1 | §4.1 Base network structure, both paragraphs | 213 / 5,252 nodes; 72 / 1,877 metabolites; 141 / 3,375 reaction nodes; 513 / 12,458 edges; 52.7% / 26.9% reversible; density 0.0253 / 0.00098; mean degree 4.82 / 4.74; in/out 2.02/2.08 and 1.92/2.07; metabolite degree 7.12 ± 7.30 and 6.64 ± 36.67; WCC 100% / 99.6%; core flow zones 83.1 / 7.5 / 6.6 / 2.8% | Not in repo (likely Ashton's code). Only the iML flow zones and the 213 / 5,252 node counts are reproducible | `scripts/compute_network_stats.py` → `data/network_stats.json` for both models. Ensuring the new script matches these values/results. |
| U2 | §4.1, Table 2 | Mean shortest path 4.17 / 5.04; diameter 10 / 16 (200-source sampling on iML) | Not in repo | Same script, with a fixed sampling seed |
| U3 | Table 2 Rand. core column | 84.6 / 6.0 / 2.4% / 3.68 / 99.5% | Not in repo; `random_structure` covers iML only | Extend `compute_random_structure.py` to the core model. Decided (S3, 2026-12-10): 99.5 % is not reproducible (reach_pct is 100 % on every rewired core network); report the D3 ensemble mean, 100.0 %, from `random_structure_ensemble_textbook.npz` |
| U4 | §4.6 | Randomized path length 5.04 → 4.15, diameter 16 → 10.9 (a mean, so an ensemble); core 4.17 → 3.68 | Not in repo | Ensemble structure script (D3) |
| U5 | §3.3 Media | Growth rates 1.264 / 0.874 and 20.727 / 0.877 h⁻¹ | Notebook B1 printout only | `compute_sweeps.py <model> essentiality` also writes `data/model_summary_<model>.json` |
| U6 | Table 1 | E (minimal medium) 13 / 252 | Notebook B3 printout only (E complete and E\_m are in `data/`) | Same JSON (`compute_sweeps.py` essentiality, not yet run; \~2,400 LPs for iML) |
| U7 | Base-structure figure | `figures/base_network_structure.png` is in the paper | No script; not in `figures.yaml` | `figures/fig00_base_structure.py` from the U1 data, or mark as external with provenance |
| U8 | §4.2 | "About 8 essential reactions would match the mean; null width 0.097" | Hand calculation (E = 8.26 gives 0.097; E = 8 gives 0.099) | Print in `fig03` summary |
| U9 | §4.4 TODO | Centrality ranks of the 111 essential reactions vs the rest | Not computed; needs the list of essential reaction IDs | Save the IDs in U6, then `scripts/essential_centrality.py` (no FBA once IDs are saved) |
| U10 | §4.6, Fig. 6 caption | 74.0% of strict failures and 97.8% of path failures miss 1–2 precursors | Correct (I recomputed both), but not printed by any script | Add to the `fig06` summary |

## Figure and caption mismatches

Captions were compared with what each script actually draws. The paper includes the PNGs, while the README says to include the PDFs, but should be changed to PNGs.

| Figure | Caption or text says | Script draws | Proposed fix |
| --- | --- | --- | --- |
| Fig. 1 | "various Zipf producer distributions" (no k, n or f given) | k = 20, Zipf n = 50, substrate pmf \[0, .3, .5, .2\], f = 0.05 / 0.10 / 0.15 | Caption: state these parameters |
| Fig. 2 | "Zipf-fitted producer distributions" | Correct, but Table 1 φ\_c and §3.2 S^k numbers come from the empirical pmf (M3, M4) | Add the empirical S(φ) as a thin line, or add a sentence saying the table uses the empirical pmf |
| Fig. 3 (c, g) | Susceptibility for "Null, Mean-Field and FBA" | Null and FBA only; no mean-field χ is drawn | Caption: drop "Mean-Field" (its χ has no interior peak, M5) |
| Fig. 3 (d, h) | "R and the conditional growth rate μ̄" | R only; μ̄ moved to figA3, which is not in the paper | Add figA3 to the appendix and cite it in §4.2; caption (d, h) = R only |
| Fig. 4 | "Richness sweep" only | P\_grow with Wilson band, null f^E\_m, mean-field S^k; iML has 20 replicates | Caption: list the curves and replicate counts |
| Fig. 5 | Four panels described | Matches. Grids: core 25 × 25, iML zoomed 25 f × 50 φ, 20 replicates | Caption: add grid and replicate count |
| Fig. 6 | 74.0% and 97.8% | Matches (U10) | none |
| Fig. 7 | "seed 1", missing precursor murein5px4p\_p, 65/66 | seed 0, missing 2ohph\_c, 65/66 | Caption: seed 0 and 2ohph\_c (M13) |
| Fig. 8 | "20 replicates per metric" | Matches; also prints Mann–Whitney p-values | Caption: add the test (M11) |
| Base structure figure | in §4.1 | No script | U7 |
| figA3 | not in paper | μ̄ along all three sweeps | Add as Appendix figure |

The PNGs in Project.zip differ slightly in pixel size from the ones I regenerated here (fonts differ between machines), so I could not prove they are byte-identical to the current scripts' output. Step R1 below checks this on your machine.

## Values that already match

These agree with the code to the stated precision. They still need to be printed in one place (step R3) so a reviewer can find them.

| Value group | Paper | Code | Printed by |
| --- | --- | --- | --- |
| N / M | 73 / 20; 2,372 / 331 | same | `complexity_*.npz`, `richness_*.npz` |
| Mean substrates / producers | 1.13 / 2.25; 1.23 / 2.35 | 1.134 / 2.250; 1.228 / 2.347 | nowhere (computed from `meanfield_inputs_*`) |
| k (non-currency, all) | 12, 61; 16, 66 | same | `meanfield_inputs_*` |
| E complete, E\_m | 2 / 1; 111 / 9 | same | `complexity_*`, `richness_*` |
| FBA φ\* mean ± SD | 0.892 ± 0.060; 0.992 ± 0.008 | 0.8919 ± 0.0601; 0.9923 ± 0.0081 | `fig03` |
| Null Beta(E,1); KS p | 0.667 ± 0.236, 8e-34; 0.991 ± 0.009, 0.26 | same | `fig03` |
| Reactions removed, width in reactions | \~8 and \~4 (core); \~18 and \~19 (iML); range 2,276–2,372 | 7.9, 4.4; 18.2, 19.1; 2,276–2,372 | nowhere |
| iML mean-field φ\_c, Δ (empirical pmf) | 0.890, 0.102 | same | notebook B4 only |
| FBA f\* mean ± SD, null, KS | 0.555 ± 0.232; 0.914 ± 0.076; 0.500 / 0.900 | same (KS p for richness not printed) | `fig04` |
| Mean-field S(f) range | 0.87–0.93 | 0.867–0.923; 0.873–0.930 | nowhere |
| Zipf fit α, n, p0; S error 0.025 / 0.028, no-p0 0.077 / 0.070 | as stated | same | `figA2` |
| Degree fits: PL α 2.3–2.5, PL vs exp p < 0.005, PL vs LN p 0.09–0.68, max degree 1,076, reaction degree ≤ 13 | as stated | same | `figA1` |
| Single-substrate share | 74% / 76% | 74.1% / 76.1% | nowhere |
| Random ensemble: 1000 / 247 / 394 / 359; missing 2.0 and 0.58 of 66; 64.1% have paths | as stated | same | `fig06` |
| Real iML flow zones 77.5 / 11.6 / 7.7 / 3.2%; reach 73.1%, 505 stuck, 53 of 66 inputs reached | as stated | same | `fig07` (53 of 66 not printed) |
| Targeted means: degree 0.991, betweenness 0.988, closeness 0.994, uniform 0.992 | as stated | 0.9912, 0.9875, 0.9942, 0.9923 | `fig08` |
| Core phase: grows down to f ≈ 0.2 at φ = 1 | 0.2 | 0.208 | `fig05` |
| Core μ̄ falls to \~0.04 | 0.04 | 0.041 at φ = 0.70 | `figA3` |
| Swaps = 10 × internal edges, seeds 0–999 | as stated | `randomize_graph` default | code only |

## Repo work plan

The goal is that a reviewer can clone the repo and get every figure and value from running associated .ipynb files. Parameter sweeps should not be included in .ipynb's and instead have a clean, simple CLI function call. Notebooks will live in a set notebook file and will call functions as needed from the percfba notebook.

Work happens on a new branch (`reconcile`), one commit per step, with the diff shown to you before each commit. The steps run in this order:

1. **R1. Baseline check.** Regenerate all figures on your machine and compare them with the PNGs in Overleaf, so we know the paper shows the current scripts' output before changing anything.
2. **R2. Package layout.** `percfba/` becomes the single package, with one helper module per topic. Notebooks import from it; nothing is computed inside a notebook that a reviewer would need to copy.
   - Existing: `model.py`, `meanfield.py`, `sweeps.py`, `randomize.py`, `targeted.py`, `style.py`, `paths.py`.
   - New `percfba/network_stats.py`: nodes, edges, density, degrees, reversible share, WCC, flow zones, path length and diameter (fixed seed for the 200-source sample), real and randomized, both models. Must reproduce the §4.1 values (U1–U4).
   - New `percfba/figures/`: the current `figures/figNN_*.py` become functions (`fig03.make()` returns the figure, `fig03.summary()` returns its numbers). Saving still goes through `style.save_fig`, PNG for the paper.
   - New `percfba/values.py`: collects every reported number into `out/paper/values.json` (value, source file, function) and `out/paper/values.tex` (LaTeX macros such as `\PhiStarCore`).
3. **R3. One threshold rule.** `meanfield.phi_c()` and `f_c()` use the steepest point of S (largest discrete dS/dφ on the sweep grid) and return `None` when S has no interior peak. No figure computes a susceptibility from S or S^k (fixes M2, M5, M6 and the fig03 edge bug).
4. **R4. Sweep CLI.** Every FBA parameter sweep keeps a command-line entry point, merged into one: `python -m percfba.run <sweep> --model {textbook,iML1515}` with sweeps `essentiality`, `complexity`, `richness`, `joint`, `mu`, `targeted`, `random-ensemble`, `random-structure`. Each writes one file in `data/` with fixed seeds, version stamps and the exact command in its metadata, and refuses to overwrite without `--force`. `--help` lists every option. The current `scripts/compute_*.py` are folded into it.
   - `essentiality` also saves growth rates, E (minimal medium) and the essential reaction IDs to `data/model_summary_<model>.json` (U5, U6).
   - Both iML1515 loaders use the same model file (D7).
5. **R5. Sweeps: smoke runs by sessions, full runs by Ryan.** Sessions run each sweep only at a small replicate count (`--n-reps 3`, textbook before iML) to check that files, keys, figures and notebooks work end to end. Smoke outputs go to `data/smoke/`, never `data/`; `paths.data()` reads the folder named by `PERCFBA_DATA` (default `data/`), so notebooks can be built against smoke files. The session also commits `scripts/run_full_sweeps.sh`: the exact 100-replicate commands on the D10 grids, run order (core first, then iML), M3 `env -i` launch, one log per sweep under `logs/`, and expected runtimes measured from the smoke runs. Ryan runs it; its outputs replace the sweep files in `data/` and fix M7 and M8.
6. **R6. New notebooks** (outline in the next section, D6). Each reads only `data/`, calls `percfba` functions, draws its figures and prints the values the paper quotes. The header cell of each one shows the sweep command that made its inputs.
7. **R7. Figure fixes.** fig02 adds the empirical S(φ) line; fig03 uses R3 and drops mean-field χ; fig06 and fig07 print U10 and "53 of 66"; new base-structure figure from `network_stats`; figA3 joins the paper (D8).
8. **R8. Documentation.**
   - NumPy-style docstrings (parameters, returns, units) on every public function in `percfba/`.
   - `docs/VARIABLES.md`: a glossary mapping each paper symbol (φ, f, N, M, E, E\_m, k, S, f\_supplied, φ\*, n\*, μ̄, R, Δ) to its code name and data key.
   - README: install, the sweep CLI with one example per sweep, and a table mapping each figure and table to its notebook.
   - Old notebooks retired to the `archive` branch after their notes move to `docs/notebook_notes.md`.
9. **R9. Regression test.** `tests/test_values.py` rebuilds `values.json` from `data/` and compares it with a committed copy, so any drift between code and paper fails loudly.
10. **R10. Paper edits.** `paper_edits.md` with old → new text for every M row and caption, using the re-run values, for you to apply in Overleaf. M11 and M12 are left to your teammate.

Two steps were added on Dec 11 after S1 started:

- **R11. Readability pass.** Rewrite `percfba/` and the sweep CLI for a human reader, without changing any number (acceptance: `values.json` identical before and after). Follows the readability rules at the end of this plan. Main targets found in the current code:
  - Verification `check()` / `assert` calls scattered through `scripts/` (14 in `compute_meanfield_inputs.py` alone) move into `tests/`; library code keeps only input validation that raises a clear `ValueError`.
  - Duplicate helpers: `compute_targeted_iML1515.py` re-defines `model_to_graph`, `reaction_nodes`, `set_complete_medium`, `grows_without` and `bisect_threshold`; five scripts each define `log()`; four figures each define `_legend()` / `_note()`. Each gets one home in the package.
  - Unclear names: `r` (476 uses) and `d` (191) as result dicts, `ns`, `mf`, `rz`, `nstar`, `f_sup`, `emp_*`, `halves`, and two slugs for one model (`ec_core` vs `textbook`). Renamed from the glossary in `docs/VARIABLES.md`; result dicts become small dataclasses.
- **R12. Documentation site.** MkDocs with the Material theme, `mkdocstrings[python]` for the API pages and `mkdocs-jupyter` to render the notebooks. Pages: Home, Getting started (install, environments), Reproduce the paper (each figure and table → its notebook and sweep command), Concepts (the glossary), Sweep CLI (every sweep with one example), API reference (one page per module, generated from docstrings, with source shown), Notebooks, Contributing (layout, conventions, how to add a figure or sweep). `mkdocs serve` previews it locally; `mkdocs gh-deploy` publishes it to GitHub Pages if you want. The API pages link each function to its source line, which is the navigation aid for editing without Claude Code.

Code changes (R2–R4, R6–R9) can go through folder access to your Code folder. Running sweeps and checking figures (R1, R5) needs a session on your machine for the Gurobi env.

## Proposed notebooks

One notebook per paper section, numbered in reading order. Edit names or merge them as you like.

| Notebook | Paper content | Data it reads | Sweep commands behind it |
| --- | --- | --- | --- |
| `00_setup.ipynb` | Environment check, data inventory, model summary (N, M, growth rates, E, E\_m) | `model_summary_*`, all `data/` | `essentiality` |
| `01_network_structure.ipynb` | §4.1, base-structure figure, Table 2 real columns, figA1 | `network_stats`, `meanfield_inputs_*` | none (graph only) |
| `02_mean_field.ipynb` | §3.2, Figs. 1, 2, A2; φ\_c and S values | `meanfield_inputs_*` | none |
| `03_complexity.ipynb` | §4.2, Fig. 3, μ̄ along φ | `complexity_*`, `mu_*` | `complexity`, `mu` |
| `04_richness_phase.ipynb` | §4.3–4.4, Figs. 4, 5, rest of figA3 | `richness_*`, `joint_*`, `mu_*` | `richness`, `joint`, `mu` |
| `05_randomized.ipynb` | §4.6, Figs. 6, 7, Table 2 randomized columns | `random_*` | `random-ensemble`, `random-structure` |
| `06_targeted.ipynb` | Targeted removal, Fig. 8 (teammate's section) | `targeted_*`, `complexity_iML1515` | `targeted` |
| `07_paper_values.ipynb` | Tables 1 and 2, writes `values.json` and `values.tex` | all of the above | none |

## Decisions needed before execution

All decisions are settled. Ryan's notes are kept inline after each recommendation and take precedence over it.

- [ ] **D1. Which producer pmf does the paper's mean-field use?** Recommend the empirical pmf for every number (φ\_c, S, S^k), matching Figs. 3 and 5, and keep the Zipf fit as the Fig. 2 and appendix illustration. Alternative: Zipf everywhere, which changes φ\_c to 0.31 / none. (refer to the code to see the pmf used)
- [ ] **D2. φ\_c definition.** Recommend the largest step in S on the 0.01 grid (gives the current 0.440 / 0.890) and drop the max-χ row, which has no interior peak. - I approve
- [ ] **D3. Randomized-network structure numbers (Table 2, §4.6).** Recommend reporting the single seed-0 network the figure shows (no new FBA). Alternative: a new ensemble script over seeds 0–999 for structure only (graph metrics, no FBA, roughly an hour for iML). - I approve
- [ ] **D4. Base-structure numbers (§4.1).** Recommend re-deriving them with a new script and updating any value that shifts. I approve - not sure where ashton's code is.
- [ ] **D5. Paper numbers as LaTeX macros (`values.tex`).** Recommend yes: the paper cannot drift from the code again - I approve very much.
- [ ] **D6. Notebooks.** Recommend retiring them to the `archive` branch after their notes move to `docs/` (CLAUDE.md stage F7), so reviewers see only the scripts. Old notebooks should be retired. I want to generate a new set of notebooks though that are more organized. This will require more planning before the full plan is ready to implement.
- [ ] **D7. Model source.** Sweeps load iML1515 from BiGG, but the randomization scripts load it from the SysBioChalmers ecModels copy. Recommend switching both to BiGG and checking that the node counts stay 5,252, or noting the difference in Methods. Use both models the same.
- [ ] **D8. figA3 (μ̄).** Recommend adding it to the appendix, since §4.2 discusses μ̄ and the main figure no longer shows it. I approve

### Open after your edits

- [ ] **D9. Which randomization seed?** M13 says to use seed 1 and match the code, but M14 says to note the numbers come from seed 0, and the cached data is seed 0. Decided: keep the cached seed-0 data, no re-run. The paper changes "seed 1" to "seed 0" and uses the seed-0 values (SCC 89.8%, source 2.0%, reach 96.3%, 70 stuck, missing 2ohph\_c) in §4.6, Table 2 and the Fig. 7 caption, until the ensemble script replaces them.
- [ ] **D10. Sweep grid sizes.** Decided: 101 φ points (0, 0.01, …, 1) and 101 f points for complexity, richness and μ̄; 51 points on the zoomed iML grids; joint grids 50 × 50 for both models (iML on the zoomed region φ ∈ \[0.95, 1\], f ∈ \[0.6, 1\]), 100 replicates everywhere. Thresholds are exact from bisection, so the grid only affects mean-field curves, μ̄ and the joint maps.
- [ ] **D11. Notebook outline.** Decided: approved as drafted.

## Implementation sessions

Work is split into seven agent sessions, each one stage with a clear end point and one commit per R step on branch `reconcile`. A session starts from the repo's CLAUDE.md and this plan, never from earlier chat history.

| Session | Steps | Runs where | Done when |
| --- | --- | --- | --- |
| S1 | R1, R3, R2 skeleton (`network_stats`, `figures/`, `values` modules) | Your machine (anaconda base) | Current figure summaries reproduce unchanged; U1–U4 values match §4.1 or each shift is listed |
| S2 | R4 sweep CLI | Folder access, no FBA | `python -m percfba.run --help` lists every sweep; a 2-replicate textbook smoke run passes (ask before running) |
| S3 | R5 smoke runs + `run_full_sweeps.sh` | Your machine (M3 + Gurobi), smoke runs only | Every sweep has a smoke output in `data/smoke/` that the figures load; `run_full_sweeps.sh` committed with runtime estimates. Ryan then runs it |
| S4 | R11 readability pass | Your machine (anaconda base, M3 for one smoke run) | `values.json` byte-identical before and after; no duplicate helpers; no `assert`/`check()` outside `tests/`; every rename listed in `docs/VARIABLES.md` |
| S5 | R6 notebooks, R7 figure fixes | Your machine | All eight notebooks run top to bottom from `data/` (or `data/smoke/`); PNGs written |
| S6 | R8 docstrings, R12 docs site, R9 regression test | Folder access; `mkdocs build --strict` on your machine | `mkdocs build --strict` has no warnings; every public function has a docstring; `tests/` passes |
| S7 | R10 paper edits | Folder access | `paper_edits.md` covers every M row and caption, using the full-run values |
| S8 | U9 essential-reaction centrality (added 2026-12-14, Ryan) | Your machine (anaconda base, graph only) | `scripts/compute_essential_centrality.py` writes `data/essential_centrality_iML1515.npz`; values.json group `essential`; §4.4 `\todo` replaced in `paper_edits.md` |

### Rules for every session

1. **Read narrowly.** Open only the plan rows and files the step names. Find code with `grep -n` and read line ranges. Never print an `.ipynb` or `.npz` whole; extract one cell's source or one array's shape with a short Python one-liner.
2. **Keep output small.** Pipe script output through `tail -n 40`. Write long results to a file in a scratch folder and print only the summary lines.
3. **Check numbers, not pictures.** The "match" and "mismatch" tables are the acceptance test: compare printed summaries (and, after R2, `values.json`) with them and with the previous run's saved output. Open a PNG only when a visual change is the goal, and use the low-res copy.
4. **Sessions run smoke sweeps only (3 replicates, textbook first, output to data/smoke/); the 100-replicate runs belong to Ryan via run\_full\_sweeps.sh.** Start sweeps with `nohup … > logs/<sweep>_<model>.log 2>&1 &` in the M3 env (`env -i` command in CLAUDE.md), then end the turn. Check `tail` of the log at growing intervals, about 30 min, then 1 h, then 2 h.
5. **Small diffs.** Change only what the step needs; no reformatting, renaming or refactoring outside it. Group edits per file. Show the diff summary (`git diff --stat` plus key hunks) before each commit.
6. **No subagents and no web search** unless a step genuinely needs a broad search; everything needed is in the repo and this plan.
7. **Ask only at the decision points listed here**, or when a value shifts by more than its last reported digit after R5. Everything else proceeds without asking.
8. **Hand off in CLAUDE.md.** At the end of each session, replace the old cleanup-stage section with a short status block: steps done, the commit hashes, open issues, and the next session's first command. Keep it under 30 lines.
9. **Never edit the paper.** The tex lives in Overleaf; changes go only into `paper_edits.md`. M11 and M12 are left to your teammate.
10. **Environments.** Figures, notebooks and tests use anaconda base; anything that imports cobra or calls Gurobi uses M3.

### Context management

The cheapest context is the one never loaded, so rules 1–2 above do most of the work. Compaction is for step boundaries only; a fresh start from CLAUDE.md is usually cheaper and more accurate than a summary of a long session.

| Context used (`/context`) | Where you are | Action |
| --- | --- | --- |
| Under \~40% | anywhere | Keep working |
| \~40–60% | at an R-step boundary (just committed) | `/compact` with a focus line (below) |
| \~40–60% | mid-step | Finish the step and commit first; never compact mid-edit or before a diff review |
| Over \~60%, or a second compaction would be needed in the same step | anywhere | Commit, write the CLAUDE.md status block, `/clear`, restart from the plan and CLAUDE.md |

The percentages are a rough guide, not a hard rule.

- **When to check.** Run `/context` after each commit and before any large read or long run. Not more often; checking is cheap, but acting on it mid-step is not.
- **Focus line for `/compact`.** "Keep: current session and R step, files changed and why, commit hashes, value diffs and open issues. Drop: file contents, tool output, finished steps' details."
- **After a compaction or clear,** re-read only the plan rows for the current step and the CLAUDE.md status block, not whole files.
- **At most one compaction per R step.** Needing two means the step is too big: split it in CLAUDE.md and hand off.
- **Sessions end by handing off, not by compacting.** The status block (rule 8) is the only state carried to the next session.

### Readability rules (S4 onward)

These apply to every file a session touches from S4 on. The test for each change is whether a biology student who knows Python could follow it without asking.

1. **One name per concept.** Use the glossary names in `docs/VARIABLES.md` everywhere, e.g. `complexity` (φ), `richness` (f), `n_internal` (N), `n_exchanges` (M), `n_essential` (E), `threshold_index` (n\*). Single letters are allowed only for loop indices and inside a formula that matches the paper's notation, with the formula cited in a comment.
2. **One model slug.** `textbook` and `iML1515` everywhere, including file names (`richness_textbook.npz`, not `ec_core`).
3. **Self-contained modules.** A function lives in exactly one module; scripts, figures and notebooks import it. A module's top docstring says what it does, what it reads and what it writes.
4. **No verification code in the library.** Checks against old notebook printouts go in `tests/`. Library functions validate inputs only, raising `ValueError` with a sentence that says what was wrong.
5. **Small, typed functions.** Type hints on every signature; functions under about 40 lines; return a dataclass with named fields instead of a dict with short keys.
6. **Docstrings say what, not how.** NumPy style: one-line summary, Parameters (with units and allowed values), Returns, and the paper section or equation it implements.
7. **Comments explain why.** Remove comments that restate the code and notebook-cell provenance notes (the history is in git); keep the reasons behind non-obvious choices (seeds, tolerances, protected reactions).
8. **Behaviour must not change.** Rebuild `values.json` and diff it after each module. Any difference stops the session and is reported.

A Markdown copy of this plan is saved in the repo as `docs/reconcile_plan.md` so local sessions can read it without the doc.
