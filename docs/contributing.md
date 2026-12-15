# Contributing

## Layout

| Path | What it is |
|---|---|
| `percfba/` | the package: one module per topic (see the [API reference](api/index.md)) |
| `percfba/figures/figNN_*.py` | one module per paper figure: `inputs`, `load`, `panel_*`, `plot`, `make`, `summary`, `main` |
| `figures/figNN_*.py` | thin wrappers, so `python figures/fig03_complexity.py` runs `percfba.figures.fig03_complexity.main()` |
| `notebooks/00`–`07` | one notebook per paper section; they read `data/` and call `percfba` |
| `data/` | cached sweep outputs, the source of truth for every figure and number |
| `scripts/` | `run_full_sweeps.sh`, `compute_meanfield_inputs.py`, `extract_random_ensemble.py` |
| `tests/` | `pytest -q tests`; all verification code lives here, none in the package |
| `out/paper/` | figures (full resolution git-ignored, `lowres/` tracked) and `values.{json,tex}` |
| `figures.yaml` | manifest: figure → script, inputs, outputs, paper label |
| `docs/` | this site (`mkdocs.yml` at the repo root) |

## Conventions

- **One name per concept.** Use the names in [Concepts](VARIABLES.md) (`complexity` for φ,
  `richness` for f, `n_internal` for N, `threshold_index` for n*). The model slugs are `textbook` and
  `iML1515` in code and data file names; output file slugs are `core` and `iml1515`.
- **Docstrings** are NumPy style: a one-line summary, then `Parameters` (with units and allowed values),
  `Returns`, and the paper section or equation the function implements. The API pages are built from them.
- **Type hints** on every signature. Functions under about 40 lines. Return a dataclass or a NamedTuple
  with named fields, not a dict with short keys.
- **Comments explain why**: seeds, tolerances, protected reactions. Leave out comments that only say what
  the next line does.
- **No verification code in the library.** Library functions raise `ValueError` with a sentence on bad
  input; comparisons with old results go in `tests/`.
- **Never run a full FBA sweep to test something.** Use a smoke run (`--n-reps 2`,
  `PERCFBA_DATA=data/smoke`).

## Add or change a figure

Copy the structure of `percfba/figures/fig03_complexity.py`:

1. Define `inputs()` (the data files, through `paths.data`), `load(model_id)` returning a small result
   dataclass, one `panel_*(ax, result, legend=...)` per panel, `plot(axes)`, `make(target)` and
   `summary()` (the numbers the caption quotes, which become `values.json` keys).
2. `main()` calls `make("paper")`, then `style.save_fig(fig, name, "paper", inputs=inputs())`.
   **Never call `plt.savefig`**: `save_fig` writes PDF, PNG and the low-res copies and stores the git
   hash and input files in the file metadata.
3. Reuse helpers (`K_PRECURSORS` from `percfba.meanfield`, `wilson` and `p_grow` from `percfba.sweeps`).
   A new shared helper goes in `percfba/`, not in a figure module.
4. Add the module name to `FIGURES` in `percfba/figures/__init__.py`, a wrapper in `figures/`, and an
   entry to `figures.yaml`.
5. Run `python -m percfba.values` and check the diff of `out/paper/values.json`. A new key must not
   change the existing macro names (two keys with the same last parts get their group prefixed);
   `tests/test_values.py` catches that.

Style: `style.size("paper_full", aspect)` (7.0 in wide), 8 pt DejaVu Sans, `layout="constrained"`; no
titles; bold (a), (b) panel letters from `style.panel_labels`; one legend under each column with
`style.legend`; colours from `style.C` with one meaning each (FBA C0 with a 0.25-alpha CI band, null
black dashed, mean-field S^k C3 dotted, mean-field S C3 solid, μ C2); heat maps use `style.SEQ_CMAP`
with `style.pgrow_norm()` and a single colorbar.

## Add a sweep

1. Put the computation in `percfba/sweeps.py` (or the topic module). It takes a
   `percfba.model.ModelSetup`, draws its random numbers from a seeded `numpy.random.default_rng`, and
   reads and writes no files.
2. Add a `run_<sweep>(settings, setup)` to `percfba/run.py` that returns the arrays to save, register
   its options in `build_parser`, and its defaults in `resolve`. `finish` writes the file with the
   provenance stamps and refuses to overwrite without `--force`.
3. Smoke-test it in the M3 environment into `data/smoke`, then add the full command to
   `scripts/run_full_sweeps.sh`.

## Before you commit

```bash
python -m pytest -q tests                 # includes the values.json regression test (~2 min)
.venv-docs/bin/mkdocs build --strict      # docs build without warnings
git checkout -- out/paper/lowres          # unless a figure really changed
```
