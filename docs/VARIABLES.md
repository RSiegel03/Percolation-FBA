# Variables: paper symbol → code name → data key

One name per concept (readability rule 1 in `docs/reconcile_plan.md`). Python code uses the
**code name**. Cached files keep their original **data key**, because `data/*.npz` is the
source of truth and is not rewritten. Single letters appear in code only inside a formula
that matches the paper, with the equation cited in a comment.

## Model sizes and counts

| Paper | Meaning | Code name | Data key |
|---|---|---|---|
| N | internal reactions (no exchanges, no biomass, no ATPM) | `n_internal` | `N` |
| M | exchange reactions (nutrient uptakes) | `n_exchanges` | `M` |
| E | essential internal reactions, complete medium | `n_essential` (`n_essential_complete`) | `E`; `E_complete` in `model_summary_*.json` |
| | essential internal reactions, reference minimal medium | `n_essential_minimal` | `E_minimal` |
| E\_m | essential exchanges, complete medium | `n_essential_exchanges` | `E_m` |
| k | non-currency biomass precursors | `n_precursors` (`K_PRECURSORS`) | `k` |
| | all biomass precursors | `n_precursors_all` | `k_all` |
| | directed internal reaction nodes (R, or R\_fwd and R\_rev) | `directed_reactions` | `n_halves` (count) |

## Control parameters

| Paper | Meaning | Code name | Data key |
|---|---|---|---|
| φ | complexity: fraction of internal reactions kept | `complexity`; grid `complexity_grid` | `phis`, `phi_vals`, `phis_mu` |
| f | richness: fraction of exchanges open for uptake | `richness`; grid `richness_grid` | `fs`, `f_vals` |
| f\_supplied | fraction of non-currency metabolites with an exchange (supplied fraction at f = 1) | `f_supplied` | `f_supplied` |

## Thresholds

| Paper | Meaning | Code name | Data key |
|---|---|---|---|
| n\* | smallest number of kept reactions (or open exchanges) at which a replicate grows | `threshold_index` | `nstar` |
| n\*\_φ | per-replicate threshold, complexity sweep | `complexity_threshold_index` | `nstar_fba` |
| n\*\_f | per-replicate threshold, richness sweep | `richness_threshold_index` | `nstar_f` |
| φ\* | n\*\_φ / N | `complexity_threshold` | (derived) |
| f\* | n\*\_f / M | `richness_threshold` | (derived) |
| φ\_c | mean-field complexity threshold (largest step in S on the grid) | `critical_complexity()` | (derived) |
| f\_c | mean-field richness threshold | `critical_richness()` | (derived) |
| Δ | φ\* − φ\_c, gap between FBA and mean-field thresholds | `threshold_gap` | (derived) |

## Mean-field model (§3.2)

| Paper | Meaning | Code name | Data key |
|---|---|---|---|
| p\_R(k) | pmf of non-currency substrates per reaction | `substrate_pmf` | `sub_pmf` |
| p\_M(k) | pmf of internal producers per metabolite | `producer_pmf` | `prod_pmf` |
| G\_R, G\_M | generating functions of the two pmfs | `G_R`, `G_M` (formula) | |
| x, y | metabolite / reaction availability (fixed-point equations) | `x`, `y` (formula) | |
| S | producible fraction of metabolites (fixed point x) | `producible_fraction` | `S_mf`, `S_mf_f` |
| S^k | mean-field growth probability | `p_grow_meanfield` | `mf` (joint files) |
| α, n, p₀ | Zipf producer fit: exponent, cutoff, mass at zero producers | `zipf_alpha`, `zipf_n`, `zipf_p0` | same |

## Growth

| Paper | Meaning | Code name | Data key |
|---|---|---|---|
| P\_grow | fraction of replicates that grow | `p_grow` | `viable` (joint grids) |
| φ^E | essential-reaction null | `p_grow_null` | (derived) |
| R | P\_grow / φ^E, ratio to the null | `null_ratio` | (derived) |
| μ\_full | FBA growth rate of the intact model, complete medium (1/h) | `full_growth_rate` | `mu_full` |
| μ | growth rate of a damaged network, relative to μ\_full | `growth_rate` | `mu` |
| μ̄ | mean of μ over viable replicates | `mean_growth_rate` | `mu_bar` |
| | SD of μ over viable replicates | `growth_rate_sd` | `mu_std` |
| | replicates that grow at a grid point | `n_viable` | `n_viable` |

## Objects

| Old name | Code name | What it is |
|---|---|---|
| `ns` | `setup` | `percfba.model.ModelSetup`: the COBRA model on the complete medium, its graph, reaction classes and media |
| `r`, `d` (result dicts) | named dataclasses per module | e.g. `ComplexityResult`; fields use the code names above |
| `halves` | `directed_reactions` | see above |
| `emp_sub_pmf`, `emp_prod_pmf` | `substrate_pmf`, `producer_pmf` | see above |
| `mf` | `meanfield` (module) or `p_grow_meanfield` (array) | |

## Model slugs

| Where | textbook | iML1515 |
|---|---|---|
| model id, data file names, CLI `--model` | `textbook` | `iML1515` |
| paper output names (`out/paper/*`, `values.json` keys, `values.tex` macros) | `core` | `iml1515` |
| axis and legend labels (`style.MODEL_LABEL`) | *E. coli* core | *i*ML1515 |

The output slugs stay as they are because the Overleaf figure paths and the paper's
`\PhiStarMeanCore`-style macros depend on them. Data files named `*_ec_core.npz` were renamed
to `*_textbook.npz` in S4.
