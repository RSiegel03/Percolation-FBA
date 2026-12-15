# Getting started

## Environments

Two Python environments are used, because the FBA sweeps need a commercial LP solver and everything
else does not.

| Environment | Used for | Packages |
|---|---|---|
| **anaconda base** (Python 3.13) | figures, `percfba.values`, notebooks, tests, graph-only `random-structure` | numpy, scipy, pandas, matplotlib, networkx, pytest; cobra 0.30 with GLPK only |
| **M3** conda env | every FBA sweep (`python -m percfba.run …`), `scripts/compute_meanfield_inputs.py` | cobra 0.29, gurobipy 12 (license in `~/gurobi.lic`), powerlaw |

There is no build step and nothing to install from this repository: scripts and notebooks put the repo
root on `sys.path` and `import percfba`.

## Redraw the paper figures

The figures are drawn only from the cached results in `data/`. They need no metabolic model, no
solver and no FBA.

```bash
for f in figures/fig*.py; do python "$f"; done    # about 3 min in total
```

Each script prints the numbers its caption uses and writes

- `out/paper/<name>.pdf` and `.png`: full resolution (300 dpi), git-ignored, so a fresh clone must run
  the scripts. The paper (Overleaf `figures/`) uses these PDFs.
- `out/paper/lowres/<name>.{pdf,png}`: small copies, tracked in git.

Re-running a script rewrites the tracked low-res files even when nothing changed, because they store
the current git hash. Discard that churn with `git checkout -- out/paper/lowres`.

## Rebuild the paper numbers

```bash
python -m percfba.values      # writes out/paper/values.json and values.tex (~2 min)
```

`values.tex` defines one LaTeX macro per number (for example `\PhiStarMeanCore`), so the paper quotes
numbers that come straight from the code.

## Run the tests

```bash
python -m pytest -q tests     # ~2 min; tests/test_values.py rebuilds every paper number
```

`tests/test_values.py` compares the rebuilt values (and their macro names) with the committed
`out/paper/values.json`, so any drift between code, data and paper fails. The other tests check the data
files against the printouts of the original notebooks.

## Build this site

```bash
python -m venv .venv-docs && .venv-docs/bin/pip install -r docs/requirements.txt
.venv-docs/bin/mkdocs serve           # preview at http://127.0.0.1:8000
.venv-docs/bin/mkdocs build --strict  # what the S6 acceptance check runs
```

The API pages are read from the source code without importing it, so the docs environment does
not need numpy, cobra or the data files.
