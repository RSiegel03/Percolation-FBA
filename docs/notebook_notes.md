# Notes from the retired notebooks

The three original analysis notebooks were retired from `reconcile` in S6 (plan R8, decision D6):

| Old notebook | Replaced by |
|---|---|
| `MOCS1_Project_Percolation_Sims_ECcore.ipynb` | `percfba/` modules, `python -m percfba.run`, `notebooks/00`–`04`, `06` |
| `MOCS1_Project_Percolation_Sims_iML.ipynb` | the same (it differed only in `MODEL_ID = "iML1515"`) and C1 → `notebooks/06_targeted.ipynb` |
| `MOCS1_Project_Random_Network_Comparisons.ipynb` | `percfba/randomize.py`, `percfba run random-ensemble / random-structure`, `notebooks/05_randomized.ipynb` |

They are kept on the `archive` branch. Their only difference from the last `reconcile` copy is JSON key order, which doesn't affect behaviour. To open one:

```bash
git show archive:MOCS1_Project_Percolation_Sims_iML.ipynb > /tmp/old_iML.ipynb
```

This page keeps the notebooks' written notes so the reasoning is not lost. **The numbers below come from the
notebooks' own runs (20 replicates, older grids), not from the 100-replicate full run of 2026-12-10/11.** The
current values are in `out/paper/values.json`. Where a note gives a number the paper quotes, use
values.json.

## Cell map: old cell → new home

| Cell | What it did | Now |
|---|---|---|
| A2 | Mean-field AND-OR fixed point | `percfba.meanfield.solve`, `trajectory`, `complexity_curve` |
| A3 | Synthetic Zipf producers, three panels (ECcore only) | `percfba/figures/fig01_meanfield_synthetic.py` |
| B0 | COBRA model → bipartite graph | `percfba.model.model_to_graph` |
| B1 | Model, reaction classes, media | `percfba.model.load` (`ModelSetup`) |
| B2 | Empirical degree pmfs | `percfba.meanfield.degree_stats` → `scripts/compute_meanfield_inputs.py` |
| B2b | Power-law vs lognormal degree fits | `data/degree_fits_<model>.csv`, `figA1_degree_distributions` |
| B2c | Zero-inflated Zipf fit of producers per metabolite | `percfba.meanfield.fit_zipf`, `figA2_zipf_fit` |
| B2d | A3 with the fitted pmfs | `fig02_meanfield_fitted` |
| B3 | Essentiality (E, E_m) | `python -m percfba.run essentiality` |
| B4 | Complexity sweep | `percfba.run complexity`, `fig03_complexity` |
| B5 | Growth rate μ along φ | `percfba.run mu --along complexity`, `figA3_growth_rate` |
| B6, B6b | Complexity report figure, Beta(E, 1) null | `fig03_complexity` |
| B7 | Richness sweep | `percfba.run richness`, `fig04_richness` |
| B8 | Joint (φ, f) phase diagram | `percfba.run joint`, `fig05_phase` |
| C1 | Centrality-targeted removal (iML only) | `percfba.targeted`, `percfba.run targeted`, `fig08_targeted` |
| Random cells 0–2 | Rewiring, flow zones, reachability, biomass checks | `percfba.randomize`, `fig07_random_structure` |
| Random cells 3–6 | Strict (Sv = 0) vs paths-only failure classes, n = 1000 ensemble | `percfba.randomize.classify_one`, `fig06_random_outcomes` |

## B2b: degree distributions and fits

Method: fit a discrete power law and a lognormal to the tail k ≥ x_min (x_min by minimum KS distance, Clauset,
Shalizi & Newman 2009, via the `powerlaw` package of Alstott et al. 2014). Compare them with the log-likelihood
ratio R = ln L_PL − ln L_LN: R > 0 favours the power law, R < 0 the lognormal, and p > 0.05 means the two cannot be
told apart. The fits are repeated with x_min = 1, because the mean-field model uses the whole distribution and
not only the tail.

*i*ML1515:
- Tail fits (metabolite degree, producers): α ≈ 2.3–2.5, but power law vs lognormal is not significant
  (p = 0.09–0.68). The tail is heavy, but which heavy-tailed law fits it is undecided. The power law does beat the
  exponential (p < 0.005), which confirms the heavy tail.
- Whole distribution (x_min = 1): the lognormal wins for every distribution (p ≪ 0.01). The low-degree end bends
  away from a pure power law.
- Reaction degree: at most 13 metabolites, so not heavy-tailed. The whole-distribution fit is clearly lognormal. The
  tail fit picks x_min = 8 with only 37 reactions left, so ignore that row.
- Currency hubs (h, h2o, atp, pi) reach k = 1076. Removing currency metabolites mostly cuts the extreme tail.

*E. coli* core:
- Tail fits: metabolite degree α ≈ 2.1 (all) / 2.5 (no currency), producers α ≈ 2.9. Power law vs lognormal is
  not significant (p = 0.19–0.46), and the power law does not beat the exponential either (p > 0.3). With only
  55–72 metabolites, the data cannot show that the tail is heavy at all.
- Whole distribution: the lognormal wins every time (p < 0.002). Reaction degree (at most 7) is lognormal.
- Compared with *i*ML1515 the picture is the same (lognormal over the whole distribution, no power-law vs lognormal
  verdict on the tail). The core network is too small to show a heavy tail.

## B2c: Zipf fit of producers per metabolite

A3 drew producers per metabolite from `zipfian(alpha, n)` with α and n = 50 set by hand and no metabolites without
producers. B2c fits the law to the real network by maximum likelihood and adds p0 = P(K = 0):

P(K = 0) = p0,  P(K = j) = (1 − p0) j^−α / H(n, α),  j = 1..n.

The estimates are p̂0 = the fraction of zeros, n̂ = max K, and α̂ at the minimum of the negative log-likelihood. The check
is whether the mean-field S(φ) with the Zipf pmf matches S(φ) with the empirical pmf.

*i*ML1515:
- α̂ = 2.16 ± 0.03, n̂ = 303, p̂0 = 0.035 (65 of 1861 non-currency metabolites have no internal producer).
- n̂ is set by one hub (pi_c, 303 producers), but α barely moves with n capped at 10–50 (2.03–2.14), so that one
  metabolite does not drive the fit.
- The Zipf mean (2.78) is larger than the data mean (2.35): a pure power law from K = 1 under-counts K = 2 and
  over-counts the far tail (KS D = 0.066).
- In the theory the fit is good enough: max |S_fit − S_emp| = 0.028. Dropping p0 (A3's assumption) doubles the
  error (0.070), so p0 is kept.

*E. coli* core:
- α̂ = 1.36 ± 0.18, n̂ = 10, p̂0 = 0.083: flatter than *i*ML1515, and more metabolites without producers.
- n̂ = max K = 10, so there are no smaller-n refits (only n ≤ n̂ makes sense).
- The fit is rougher (KS D = 0.135; mean 2.52 vs 2.25) but fine in the theory: max |S_fit − S_emp| = 0.025, and
  0.077 without p0, so p0 is kept.

## B2d: mean-field curves with the fitted pmfs

These are the same three panels as A3, but with the fitted producer pmf, the model's own substrate pmf and its k. Grey curves use A3's
synthetic substrate pmf `[0, .3, .5, .2]` with the fitted producers, for comparison.

*i*ML1515:
- With the real degree distributions S(φ) rises smoothly, with **no jump** at any f. 76 % of reactions have only one
  non-currency substrate, so the AND rule rarely binds and the model behaves like plain OR percolation.
- So the mean-field φ_c = 0.890 is the *steepest point* of a smooth curve, not a sharp threshold (decision D2
  adopts exactly this definition). Keep this in mind when reporting the theory gap Δ.
- A3's substrate pmf (more multi-substrate reactions, grey) lowers S a lot but still gives no jump with these
  producers.
- S^k with k = 61 is tiny even at φ = 1 (S ≈ 0.92, so S^61 ≈ 0.006). S^k as P_grow therefore strongly
  under-predicts viability; the independence assumption behind P ≈ S^k is the weak point.

*E. coli* core:
- S(φ) is smooth again (74 % of reactions have one non-currency substrate). The kinks in the middle panel come from
  the symlog axis switching to log at 10^−5.
- So φ_c = 0.440 is again a steepest point, with the same caveat for Δ.
- With A3's substrate pmf (grey) and low f, S stays flat and then shoots up near φ ≈ 0.9–1. Multi-substrate
  reactions (the AND rule) are what make the theory sharp.
- S(1) ≈ 0.92, so S^12 ≈ 0.38, against FBA P_grow(1) = 1. S^k under-predicts, but less badly than for *i*ML1515
  because k is smaller.

## B6b: the essential-reaction null

If only the E essential reactions matter, φ*_i is the position of the last of them in a random order, so
φ* ~ Beta(E, 1). The complexity histogram (Fig. 3) overlays this null.

## Random-network comparison (iML1515)

Fig. 7 has three rows:
- **Connectivity**: the central strongly connected component (SCC), the one-way source inputs, the waste/sink
  outputs and the isolated nodes.
- **Step-by-step reachability**: metabolites reachable from the starting inputs (medium + ATP/water), against
  metabolites stuck in loops (a loop needs a starter molecule inside it).
- **Biomass precursors**: each of the 66 metabolites the biomass reaction needs is tested under Sv = 0, as made or
  missing.

The failure check solves each randomized network twice:
1. **Strict mass balance (Sv = 0)**: standard FBA, where nothing may pile up inside the cell.
2. **Paths only**: excess internal side-products may drain freely (the metabolite's constraint upper bound is
   removed). This checks only whether synthesis pathways exist to all 66 precursors.

Takeaways written with the 1000-network ensemble. The outcome shares (247 / 394 / 359 seeds) match the cached
`random_ensemble_1000.npz`, which the 2026-12-11 rerun reproduced exactly; the structure numbers are from one
randomized network (seed 0, see the open issue D7 in CLAUDE.md):
- Rewiring keeps the node and edge statistics but removes *E. coli*'s one-way nutrient-intake layer (sources fall
  from 11.6 % to 1.9 %) and merges it into a larger loop (SCC grows from 77.5 % to 90.0 %).
- Looking more connected does not make a network more likely to grow. Stuck metabolites drop from 505 to about 73
  and reachability rises from 73.1 % to 96.1 %, yet 75.3 % of randomized *i*ML1515 networks fail to grow.
- 24.7 % (247 / 1000) of the randomized networks have pathways to all 66 precursors and grow. The 753 that fail
  still make on average 64 of the 66 precursors (97 %).
- The steady-state requirement blocks more networks than missing pathways do. 64.1 % of the networks have working
  pathways from the medium to all 66 precursors, but 39.4 % of all runs (more than half of the failures) fail only
  because a needed reaction also makes a dead-end side-product that Sv = 0 cannot let accumulate. The other 35.9 %
  fail because at least one precursor has no input path.
- In the *E. coli* core network (16 precursors, more than half of its reactions reversible, almost no dead-end
  waste), 100 % of the randomized networks grow. The fragility comes from *i*ML1515's specialised one-way peripheral
  chemistry and its larger, 66-part biomass recipe.
