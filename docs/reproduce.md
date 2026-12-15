# Reproduce the paper

Every figure and table comes from one figure module in `percfba/figures/` (run as
`python figures/<name>.py`), which reads only `data/`. The notebook in the last column draws the same
figure, step by step, and prints the numbers the paper quotes. The sweep command is what made the
data file (FBA unless marked; see [Sweep CLI](sweeps.md)).

## Figures

| Paper label | Figure module | Notebook | Data read | Made by |
|---|---|---|---|---|
| `fig:base_structure` | [fig00_base_structure](api/figures.md#percfba.figures.fig00_base_structure) | 01_network_structure | `random_structure_{textbook,iML1515}.npz` (real network only) | `random-structure --layout` |
| `fig:analytical_mdl` | [fig01_meanfield_synthetic](api/figures.md#percfba.figures.fig01_meanfield_synthetic) | 02_mean_field | none (synthetic pmfs) | none |
| `fig:analytical_fitted` | [fig02_meanfield_fitted](api/figures.md#percfba.figures.fig02_meanfield_fitted) | 02_mean_field | `meanfield_inputs_*.npz` | `scripts/compute_meanfield_inputs.py` (no FBA) |
| `fig:complexity` | [fig03_complexity](api/figures.md#percfba.figures.fig03_complexity) | 03_complexity (mean-field φ_c in 02) | `complexity_*.npz` | `complexity` |
| `fig:richness` | [fig04_richness](api/figures.md#percfba.figures.fig04_richness) | 04_richness_phase | `richness_*.npz` | `richness` |
| `fig:phase` | [fig05_phase](api/figures.md#percfba.figures.fig05_phase) | 04_richness_phase | `joint_textbook.npz`, `joint_iML1515_zoomed.npz` | `joint` |
| `fig:random` | [fig06_random_outcomes](api/figures.md#percfba.figures.fig06_random_outcomes) | 05_randomized | `random_ensemble_1000.npz` | `random-ensemble --model both` |
| `fig:random_structure` | [fig07_random_structure](api/figures.md#percfba.figures.fig07_random_structure) | 05_randomized | `random_structure_iML1515.npz` | `random-structure --model iML1515 --layout` |
| `fig:targeted` | [fig08_targeted](api/figures.md#percfba.figures.fig08_targeted) | 06_targeted | `targeted_iML1515.npz`, `complexity_iML1515.npz` | `targeted`, `complexity` |
| `fig:degrees` (appendix) | [figA1_degree_distributions](api/figures.md#percfba.figures.figA1_degree_distributions) | 01_network_structure | `meanfield_inputs_*.npz` | `scripts/compute_meanfield_inputs.py` |
| `fig:zipf` (appendix) | [figA2_zipf_fit](api/figures.md#percfba.figures.figA2_zipf_fit) | 02_mean_field | `meanfield_inputs_*.npz` | `scripts/compute_meanfield_inputs.py` |
| `fig:growth_rate` (appendix) | [figA3_growth_rate](api/figures.md#percfba.figures.figA3_growth_rate) | 03_complexity, 04_richness_phase | `mu_*.npz`, `mu_richness_*.npz`, `mu_joint_*.npz` | `mu --along complexity / richness / joint` |

`figures.yaml` holds the same mapping in machine-readable form, with the old `archive:results/` PNG that
each figure replaced.

## Tables and quoted numbers

| Paper item | Code | Notebook | Data read |
|---|---|---|---|
| Model sizes, growth rates, E, E_m | [`percfba.values.model_summary`](api/values.md) | 00_setup | `model_summary_*.json` (`essentiality`) |
| §4.1 network statistics | [`percfba.network_stats`](api/network_stats.md) | 01_network_structure | `network_stats_*.json` (`python -m percfba.network_stats <model>`, no FBA) |
| Table 1 (`tab:summary`) | [`percfba.tables.table1`](api/tables.md) | 07_paper_values | `values.collect()` |
| Table 2 (real vs randomized) | [`percfba.tables.table2`](api/tables.md) | 01 (real), 05 (randomized), 07 | `values.collect()`; randomized columns from `random_structure_ensemble_*.npz` (`random-structure`, no FBA) |
| Every number as a LaTeX macro | [`percfba.values`](api/values.md) | 07_paper_values | all of the above → `out/paper/values.{json,tex}` |

Each entry of `values.json` records its value, the data files it came from and the function that
computed it. `tests/test_values.py` fails when a rebuilt value differs from the committed file.

## Which data file came from which command

Every data file made by `percfba.run` stores the exact command, the git hash and the package
versions. Print them with

```python
from percfba import provenance
for row in provenance.inventory():
    print(row.name, row.command)
```

or open `notebooks/00_setup.ipynb`, which shows the same table. The 100-replicate files in `data/`
come from `scripts/run_full_sweeps.sh` (run 2026-12-10/11).
