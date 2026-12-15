#!/usr/bin/env bash
# Full sweeps for the paper (plan R5, decision D10). Ryan runs this; agent sessions never do.
#
#   bash scripts/run_full_sweeps.sh              # everything, core first, then iML1515 (~2 h)
#   bash scripts/run_full_sweeps.sh textbook     # one model block only (textbook | iML1515 | random)
#   DRY_RUN=1 bash scripts/run_full_sweeps.sh    # print resolved settings and output paths; loads nothing
#   watch -n 30 python -m percfba.progress       # in a second terminal: replicate % and eta of every sweep
#
# Every command runs in a fresh M3 process (Gurobi; `env -i` line from the percfba/run.py docstring) and
# writes to data/ (PERCFBA_DATA unset -> data/). One log per sweep: logs/<sweep>_<model>.log; the block
# progress goes to stdout. Each block runs under `set -e`: the first failing sweep stops its block, the
# next block still starts, and the script exits non-zero at the end.
#
# Grids, seeds, replicates: run.py defaults (D10), nothing overridden. 100 replicates for every FBA sweep;
# phi and f grids 101 points on [0, 1]; mu on iML1515 51 points on phi in [0.95, 1]; joint 50 x 50, iML1515
# on phi in [0.95, 1], f in [0.6, 1]; random sweeps seeds 0..999. mu --along richness/joint replays the
# orders, seed and n_reps stored in its source file, so it must run after that sweep.
#
# Files replaced in data/ (--force): complexity_{textbook,iML1515}, richness_{textbook,iML1515},
#   joint_textbook, joint_iML1515_zoomed, mu_textbook, mu_iML1515_zoomed, mu_richness_{textbook,iML1515},
#   mu_joint_textbook, mu_joint_iML1515_zoomed, targeted_iML1515 (20 -> 100 reps), random_ensemble_1000
#   (ecModels -> BiGG, D7; .npz only, the _lists.json stays). New files: model_summary_{textbook,iML1515}.json,
#   targeted_textbook.npz, random_structure_ensemble_{textbook,iML1515}.npz.
# Not touched: joint_iML1515.npz (unzoomed; only fig05 --full reads it), random_structure_iML1515.npz (the
#   fig07 layout; D9 keeps the cached seed-0 file, see the commented line below), meanfield_inputs_*,
#   degree_fits_*, network_stats_*.
#
# Runtime estimates (wall time on the session machine, Gurobi, one thread per process), scaled from the
# 3-replicate smoke runs of 2026-12-10 (logs/smoke_*.log). Scaling rule: every sweep is linear in replicates
# (or network seeds), so  full = fixed + per_rep * n,  where fixed = model load (~1 s core, ~5 s iML) plus any
# rep-independent work (iML essentiality scan ~3 s, joint mean-field grid ~1 s core / ~29 s iML, targeted
# centralities ~78 s iML), and per_rep = (smoke time after the fixed part) / 3. LP counts per replicate:
# complexity ~log2(N)+1 (bisection; N = 73 / 2372), richness ~log2(M)+1 (M = 20 / 331), joint 50 * (log2(N)+1),
# mu <= n_phi, mu --along richness <= 101, mu --along joint <= 50 * 50 (stops at the first non-growing phi),
# targeted 4 metrics * (log2(N)+1); random-ensemble a few LPs per network (precursor checks).
#
#   sweep                      core smoke -> full      iML1515 smoke -> full
#   essentiality               1 s  -> 1 s             9 s   -> 10 s        (no replicates)
#   complexity                 2 s  -> 5 s             10 s  -> 1 min       (0.47 s/rep)
#   richness                   2 s  -> 5 s             10 s  -> 1 min       (0.53 s/rep)
#   joint                      3 s  -> 25 s            39 s  -> 2.5 min     (1.2 s/rep + 29 s grid)
#   mu --along complexity      2 s  -> 5 s             5 s   -> < 1 min
#   mu --along richness        1 s  -> 5 s             5 s   -> < 1 min
#   mu --along joint           1 s  -> 10 s            7 s   -> 40 s        (0.33 s/rep)
#   targeted                   2 s  -> 10 s            86 s  -> 3 min       (78 s centralities + 0.9 s/rep)
#   random-structure (1000)    2 s  -> 2 min           13 s  -> 30 min      (iML 1.7 s/network, graph only)
#   random-ensemble (1000)     core + iML: 19 s for 3 seeds -> ~75 min (iML 4.3 s/network, core 0.1 s)
#   Totals: core block ~1 min; iML1515 block ~10 min; random block ~1 h 45 min; all ~2 h.

cd "$(dirname "$0")/.." || exit 1
mkdir -p logs
DRY=${DRY_RUN:+--dry-run}

# Fresh M3 process per sweep (percfba/run.py docstring). PERCFBA_DATA is not passed, so output goes to data/.
run() {  # run <log name> <percfba.run arguments...>
    local name=$1; shift
    local t0=$SECONDS
    echo "$(date +%T) start $name: python -m percfba.run $* $DRY"
    env -i HOME="$HOME" LANG=C.UTF-8 PATH="$HOME/anaconda3/envs/M3/bin:/usr/bin:/bin" \
        "$HOME/anaconda3/envs/M3/bin/python" -s -u -m percfba.run "$@" $DRY > "logs/$name.log" 2>&1
    echo "$(date +%T) done  $name ($((SECONDS - t0)) s)"
}

core() (
    set -e
    run essentiality_textbook  essentiality --model textbook
    run complexity_textbook    complexity   --model textbook --force
    run richness_textbook      richness     --model textbook --force
    run joint_textbook         joint        --model textbook --force
    run mu_textbook            mu --along complexity --model textbook --force
    run mu_richness_textbook   mu --along richness   --model textbook --force
    run mu_joint_textbook      mu --along joint      --model textbook --force
    run targeted_textbook      targeted     --model textbook
)

iml() (
    set -e
    run essentiality_iML1515   essentiality --model iML1515
    run complexity_iML1515     complexity   --model iML1515 --force
    run richness_iML1515       richness     --model iML1515 --force
    run joint_iML1515          joint        --model iML1515 --force
    run mu_iML1515             mu --along complexity --model iML1515 --force
    run mu_richness_iML1515    mu --along richness   --model iML1515 --force
    run mu_joint_iML1515       mu --along joint      --model iML1515 --force
    run targeted_iML1515       targeted     --model iML1515 --force
)

random() (
    set -e
    run random-structure_textbook  random-structure --model textbook     # D3, exact path lengths
    run random-structure_iML1515   random-structure --model iML1515      # D3, 200 path sources
    run random-ensemble_both       random-ensemble  --model both --force # seeds 0..999 -> random_ensemble_1000.npz
    # fig07 layout (seed 0, ~2 min, FBA precursor check). Re-run from BiGG on 2026-12-14 (D7, 347d84a):
    # SCC 90.0 / source 1.9 / reach 96.1 % / 73 stuck / 61 of 66 precursors. Already in data/:
    # run random-structure-layout_iML1515 random-structure --model iML1515 --layout --force
)

status=0
for block in "${@:-core iml random}"; do
    for b in $block; do
        case $b in textbook) b=core ;; iML1515) b=iml ;; esac
        echo "== $b"
        $b || { echo "== $b FAILED (see the last log above)"; status=1; }
    done
done
exit $status
