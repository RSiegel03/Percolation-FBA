# Sweep CLI

All FBA parameter sweeps and the randomized-network ensembles have one entry point:

```bash
python -m percfba.run <sweep> --model {textbook,iML1515} [options]
python -m percfba.run --help           # every option, with the sweeps it applies to
```

!!! warning "Sweeps take minutes to hours"
    The files in `data/` are the authoritative results. Rerun a sweep only to replace them on purpose,
    and test changes with a small smoke run (`--n-reps 2`, `PERCFBA_DATA=data/smoke`) first.

## Environment

Everything except graph-only `random-structure` imports cobra and solves LPs. Run it in a fresh M3
process (Gurobi via the gurobipy wheel; anaconda base has only GLPK). From the repo root:

```bash
env -i HOME=$HOME LANG=C.UTF-8 PATH=$HOME/anaconda3/envs/M3/bin:/usr/bin:/bin \
    PERCFBA_DATA=data/smoke \
    $HOME/anaconda3/envs/M3/bin/python -s -u -m percfba.run complexity --model textbook \
    --n-reps 2 > logs/complexity_textbook.log 2>&1
```

`-s`, not `-I`: `-I` would drop the repo root from `sys.path`, so `-m percfba` would not import.
`PERCFBA_DATA` sets the output folder (default `data/`).

## One example per sweep

The examples omit the `env -i …` prefix above. Defaults (decision D10): 100 replicates; 101-point φ and
f grids on [0, 1]; μ on iML1515 zoomed to 51 points on φ ∈ [0.95, 1]; joint 50 × 50, iML1515 zoomed to
φ ∈ [0.95, 1], f ∈ [0.6, 1].

| Sweep | Example | Writes | What it measures |
|---|---|---|---|
| `essentiality` | `python -m percfba.run essentiality --model textbook` | `model_summary_textbook.json` | growth rates; E, E_m and the essential reaction ids |
| `complexity` | `python -m percfba.run complexity --model textbook` | `complexity_textbook.npz` | per-replicate threshold n*_φ over random reaction orders (seed 1) |
| `richness` | `python -m percfba.run richness --model iML1515` | `richness_iML1515.npz` | per-replicate threshold n*_f over random nutrient orders (seed 2) |
| `joint` | `python -m percfba.run joint --model iML1515` | `joint_iML1515_zoomed.npz` | P_grow on the (f, φ) grid (seed 3) |
| `mu --along complexity` | `python -m percfba.run mu --along complexity --model textbook` | `mu_textbook.npz` | growth rate μ along φ, on the complexity orders |
| `mu --along richness` | `python -m percfba.run mu --along richness --model textbook` | `mu_richness_textbook.npz` | μ along f, replaying the richness orders |
| `mu --along joint` | `python -m percfba.run mu --along joint --model textbook` | `mu_joint_textbook.npz` | μ on the joint grid, replaying the joint orders |
| `targeted` | `python -m percfba.run targeted --model iML1515` | `targeted_iML1515.npz` | thresholds under centrality-biased removal (seed 42) |
| `random-ensemble` | `python -m percfba.run random-ensemble --model both` | `random_ensemble_1000.npz` | why each of 1000 rewired networks grows or fails |
| `random-structure` | `python -m percfba.run random-structure --model iML1515` | `random_structure_ensemble_iML1515.npz` | graph statistics of 1000 rewired networks (no FBA) |
| `random-structure --layout` | `python -m percfba.run random-structure --model iML1515 --layout` | `random_structure_iML1515.npz` | Fig. 7 / Fig. 0 layouts of the real and seed-0 network |

`mu --along richness` and `--along joint` read the seed and replicate count stored in their source file,
so they must run after that sweep.

## Safety options

| Option | Effect |
|---|---|
| `--force` | overwrite an existing output file (never done without it) |
| `--check` | recompute and compare with the existing file; writes nothing |
| `--dry-run` | print the resolved settings and output path; loads nothing |

`random-ensemble` runs its seeds in chunks (`--chunk`, default 25), each in a fresh child process, and
checkpoints finished records to `<out>.partial.json` after each chunk. Rerunning the same command
resumes from the checkpoint.

## The full run

`scripts/run_full_sweeps.sh` holds the exact 100-replicate commands, in order (core, then iML1515,
then the random ensembles), one log per sweep in `logs/`:

```bash
bash scripts/run_full_sweeps.sh              # everything (~2 h)
bash scripts/run_full_sweeps.sh textbook     # one block: textbook | iML1515 | random
DRY_RUN=1 bash scripts/run_full_sweeps.sh    # settings and paths only
watch -n 30 python -m percfba.progress       # progress of every running sweep
```

## Why the sweeps use bisection

Keeping the first *n* reactions of a random order is monotone: if the network grows with *n* reactions,
it grows with *n* + 1. Each replicate therefore needs only about log₂ N FBA solves to find its threshold
n*_i ([`bisect_threshold`](api/sweeps.md)). The exact P_grow on any φ grid follows from the thresholds:
replicate *i* grows at φ if ⌊φN⌋ ≥ n*_i ([`p_grow`](api/sweeps.md)). Confidence bands are 95 % Wilson
intervals ([`wilson`](api/sweeps.md)). Growth means biomass flux > `EPS = 1e-6`; open exchanges have an
uptake bound of −10 mmol/gDW/h.
