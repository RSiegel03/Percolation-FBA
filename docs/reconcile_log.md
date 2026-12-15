# Reconcile log (S1–S5)

Session hand-off notes copied from the (git-ignored) CLAUDE.md at the end of S6, so the
history and the open decisions stay in the repository. Commit hashes are on branch `reconcile`.
References of the form `git show <hash>:CLAUDE.md` do not work: CLAUDE.md is not tracked.

Stages A–F, S1 (R1–R3), S2 (R4 CLI: dad9176, 4bc484c, 7a517fe) done; history in `git log` and `git show d90284c:CLAUDE.md`.

**S3 done (2026-12-10), R5**: d0d8d1a `scripts/run_full_sweeps.sh`; smoke runs of every sweep passed
(`logs/smoke_*.log`, `data/smoke/`; details in `git show 3a32341:CLAUDE.md`).

**Full run (Ryan, 2026-12-10/11), committed 27e40c6** (100 reps, D10 grids, M3/Gurobi; logs `logs/<sweep>_<model>.log`):
- Done: textbook and iML1515 blocks (essentiality → model_summary_*.json, complexity, richness, joint, mu, mu-richness,
  mu-joint, targeted incl. new targeted_textbook.npz), random-structure ensembles for both models (1000 seeds;
  core 99.994 ± 0.124 % reach). The 2026-12-11 rerun of the random block skipped both random-structure sweeps
  ("exists", no --force) and overwrote their logs; the committed .npz files hold the results.
- random-ensemble rerun done 2026-12-11 (bc2ef70) with the chunked, checkpointed runner (f4a90c2:
  child process per --chunk 25 seeds, `<out>.partial.json`, resume = same command). Every per-seed array equals
  the old ecModels file (core 1000/0/0, iML 247/394/359). Its stored `solver` stamp reads optlang.interface
  (bug fixed in 493d91f; the log shows Gurobi). random_structure_iML1515.npz (--layout) has the same bad stamp.

**Before S4: done (fee6518).** Figures and values.json regenerated (322 values, no NaN). Real changes: fig04,
fig05, fig08, figA3 and 36 values (fig04 iML f* 0.914 -> 0.895 +/- 0.090, KS p 0.50; fig05 phase-boundary minima on
the D10 grids; fig08 n 20 -> 100, MWU p: degree 0.95 -> 0.059, excess 0.067 -> 0.83, betweenness 0.008 -> 0.010,
closeness 0.25 -> 0.68; figA3 joint/richness mu minima and % viable cells). Pre-run baseline: `git show
493d91f:out/paper/values.json`. These numbers still have to go into the paper/captions.

**Open issues**
- U3 Table 2 "99.5 %" = "Network-expansion reachability", Rand. core column. Not reproducible by repo code (reach_pct
  per network is 100 or 98.6 %; node coverage 99.06 %). Decided (Ryan): Table 2 uses the D3 ensemble mean, 100.0 %
  (full run: 99.994 %); definitions unchanged. values.py does not read random_structure_ensemble_*.npz yet: wire it
  in (S5/S7) or quote it in paper_edits.md.
- D7 BiGG seed 0 (layout smoke): SCC 90.0, source 1.9, reach 96.1 %, 73 stuck, missing 5 incl. 2ohph_c; old ecModels
  file 89.8/2.0/96.3/70. Paper Table 2 Rand. iML (89.9/2.0/96.0, "about 73") sits closer to BiGG. Layout re-run is
  commented out in run_full_sweeps.sh (D9); decide in S7.
- joint_iML1515.npz (unzoomed, fig05 `--full` only) is not on the D10 grids and is not regenerated.
- Several data files shrank in 27e40c6 (complexity_iML1515 1.9 MB → 0.5 MB, mu_joint_iML1515_zoomed 555 → 59 KB),
  probably the CLI's leaner storage; step 2 above (values.py loads everything, no NaN) confirms nothing was lost.
- Layout table still calls `figures/*.py` scripts (wrappers to `percfba/figures/`); fix in R8. `CLAUDE.md` is git-ignored.

**S4a done (2026-12-11), R11 part 1** (values.json: all 322 values identical after each commit):
- 31eee15 `docs/VARIABLES.md`; data `{richness,joint}_ec_core.npz` → `*_textbook.npz`, run.py `slug()` gone.
  Kept on purpose: `.npz` keys (data format) and output slugs `core`/`iml1515` (Overleaf paths, macros).
- eb52bb0 `tests/` (13 pass); `meanfield.py` rewritten (`DegreeStats`, `solve`, `complexity_curve`,
  `supply_curve`, `p_grow_meanfield_grid`, `critical_complexity/richness`); `log()` in `progress.py`;
  `compute_meanfield_inputs.py` without checks (M3 rerun: arrays identical); `extract_random_ensemble.py`
  refuses to overwrite without `--force` (it had clobbered the bc2ef70 rerun once; restored from git).
- 0cf891a `model.py` (`ModelSetup` dataclass), `sweeps.py` (`MuSweep`, `Essentiality.as_record()`).
  M3 `--check` replay of every textbook smoke sweep: all arrays equal (only `source` string differs).
- Value diff helper: compare keys+values only; `source`/`function` fields change with renames.

**S4b part 1 done (2026-12-11)** (values.json 322 identical after each commit; tests 17 pass, 1 skip):
- af3223e `run.py`: `Settings` dataclass, glossary names, helpers < 40 lines; notebook-printout
  comparisons (mu_full, C1 targeted, old fig07 layout numbers) → `tests/test_notebook_printouts.py`
  (targeted skips: data has 100 reps). M3 `--check` replay of all textbook smoke sweeps: arrays equal
  (mu richness/joint differ only in `source`).
- df4d012 `randomize.py` (classifier split into `classify_one` + helpers), `targeted.py`,
  `network_stats.py`. Old-vs-new on same inputs in M3, both models: all outputs equal; classifier
  reproduces random_ensemble_1000.npz seeds 0-9 core / 0-2 iML.
- 42f7c64 `style.legend` / `style.note` replace the figures' `_legend`/`_note`; `values.py` pass.
  All 11 PNGs pixel-identical to a pre-change render; values.tex byte-identical.

**S4b part 2 done (2026-12-11) → S4 complete**: ed09397 (fig01-04), 2ea3fdc (fig05-A3). Every
`percfba/figures/*` module has a result dataclass (ComplexityResult, RichnessResult, PhaseGrid,
EnsembleOutcomes, NetworkLayout, TargetedResult, DegreeSet, ZipfFit, GrowthRateSweep, ...), `ax`, glossary
names, type hints, functions < 40 lines. Public interface unchanged (inputs/make/summary/main; values.json
keys unchanged). Verified: values.json byte-identical, all 11 renders pixel-identical (300 dpi
in-memory savefig, `np.array_equal`) and printed reports identical; tests 17 pass, 1 skip.


**S7 done (2026-12-14), R10**: 170f0ea `docs/paper_edits.md` (old → new paper text for M1–M18, captions,
Tables 1–2; M11/M12 listed for the teammate).

**S8 (2026-12-14), U9**: essential-reaction centrality (Ryan added the step). The 111 essential iML1515
reactions are not more central than the rest (mean percentile 0.53–0.55 vs 0.50; MWU p 0.07–0.35).
values.json +32 keys (group `essential`); text in `paper_edits.md` §12a.

**Docs site**: `mkdocs gh-deploy` done by Ryan (gh-pages deployed); no longer open.

**D7 resolved (2026-12-14, Ryan: "rerun the BiGG copy")**: 347d84a re-ran `random-structure --model iML1515
--layout --force` in M3/Gurobi. Real network unchanged; randomized seed 0 now SCC 90.0 %, source 1.9 %,
reach 96.1 %, 73 stuck, 61 of 66 precursors (5 missing; ecModels had 65 of 66). fig07, fig00 (iML layout)
and 9 fig07 values regenerated; the R9 baseline moved with them. Every iML1515 result now uses BiGG.
