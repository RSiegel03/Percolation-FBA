# Paper edits for Overleaf (Stage B)

Source read: `project_draft.tex` from `../Project.zip` (Overleaf download, 2026-12-07). The tex was
not edited here. Apply these by hand in Overleaf.

## 0. Before pasting

1. In Overleaf, create a folder `figures/` and upload the 10 full-resolution PDFs from
   `out/paper/` with the same file names:
   `fig01_meanfield_synthetic.pdf`, `fig02_meanfield_fitted.pdf`, `fig03_complexity.pdf`,
   `fig04_richness.pdf`, `fig05_phase.pdf`, `fig06_random_outcomes.pdf`,
   `fig07_random_structure.pdf`, `fig08_targeted.pdf`, `figA1_degree_distributions.pdf`,
   `figA2_zipf_fit.pdf`.
2. The figures are drawn 7.0 in wide with 8 pt text. At `width=\textwidth` (6.5 in with 1 in
   margins) they scale to 93%, so the text prints at about 7.4 pt.
3. `\label`s are unchanged, so every `\ref` keeps working. `base_network_structure.png`
   (Fig. `base_structure`) is not part of the refactor; leave it as is.
4. After everything is applied, the `results/` folder in Overleaf is unused and can be deleted.

Items marked **FLAG** are text that disagrees with a figure or with the scripts' output. They
need your decision; each comes with a suggested replacement.

---

## Fig. `analytical_mdl` → `fig01_meanfield_synthetic.pdf`

Old:
```latex
\includegraphics[width=1\textwidth]{results/analytical_model.png}
\caption{Mean-field model on synthetic degree distributions: producible fraction $S(\phi)$, predicted viability $S^k$, and the $(\phi, f)$ map, for Poisson producer distributions with $\lambda = 3, 4, 6$.}
```
New:
```latex
\includegraphics[width=\textwidth]{figures/fig01_meanfield_synthetic.pdf}
\caption{Mean-field model on synthetic degree distributions. Producers per metabolite follow a Zipf law, $P(K=j) \propto j^{-\alpha}$ for $j = 1,\dots,50$, with no zero-producer spike ($\alpha = 0.5, 1, 1.5, 2$; mean $K = 18.7, 11.1, 5.5, 2.8$). Reactions have 1, 2 or 3 substrates with probabilities 0.3, 0.5 and 0.2, and $k = 20$. (\textbf{a}) Producible fraction $S(\phi)$ and (\textbf{b}) predicted viability $S^k$ at supplied fractions $f = 0.05$, 0.10 and 0.15. (\textbf{c}) $S$ over $(\phi, f)$ for $\alpha = 1.5$.}
```

Text (Results, "The analytical mean-field model", first paragraph). The producers were Zipf, not Poisson:
- Old: `with Poisson-distributed producers per metabolite (means $\lambda = 3, 4, 6$) and a substrate distribution`
- New: `with Zipf-distributed producers per metabolite ($\alpha = 0.5$ to 2, a mean of 18.7 to 2.8 producers) and a substrate distribution`

The rest of that paragraph still holds: a smaller $\alpha$ means more producers and moves the rise to lower $\phi$.

---

## Fig. `analytical_fitted` → `fig02_meanfield_fitted.pdf` (two images merged into one)

Old:
```latex
\includegraphics[width=1\textwidth]{results/analytical_model_fitted_textbook.png}
\includegraphics[width=1\textwidth]{results/analytical_model_fitted_iML1515.png}
\caption{Mean-field model with Zipf-fitted producer distributions and each model's own substrate distribution and $k$. Top: \emph{E.\ coli} core. Bottom: \emph{i}ML1515. Grey curves use the synthetic substrate distribution for comparison.}
```
New:
```latex
\includegraphics[width=\textwidth]{figures/fig02_meanfield_fitted.pdf}
\caption{Mean-field model with each model's Zipf-fitted producer distribution (Appendix Fig.~\ref{fig:zipf}), for the \emph{E.\ coli} core (\textbf{a}--\textbf{c}; $k = 12$) and \emph{i}ML1515 (\textbf{d}--\textbf{f}; $k = 61$). (\textbf{a}, \textbf{d}) Producible fraction $S(\phi)$ and (\textbf{b}, \textbf{e}) predicted viability $S^k$ (symmetric-log scale) at $f = 0.05$, $0.10$ and the glucose minimal medium's supplied fraction $f_{\rm supplied}$ (0.300 core, 0.176 \emph{i}ML1515). Red curves use the model's own substrate distribution; grey curves use the synthetic substrate distribution of Fig.~\ref{fig:analytical_mdl}. (\textbf{c}, \textbf{f}) $S$ over $(\phi, f)$ with the model's own substrate distribution; the dashed line marks $f_{\rm supplied}$.}
```

**FLAG** (Results, the paragraph starting "The step from $S$ to viability"): the text mixes two sources.
`At $\phi = 1$, $S \approx 0.92$ in both models, which gives $S^{12} \approx 0.38$ for the core and $S^{61} \approx 0.006$ for \emph{i}ML1515`
- The 0.38 comes from the **empirical** producer pmf ($0.923^{12}$). The 0.006 comes from the **Zipf fit** ($0.918^{61}$).
- Empirical pmf for both: 0.38 and 0.012. These match the mean-field maxima in Fig. `phase`.
- Zipf fit for both: 0.33 and 0.0056. These match Fig. `analytical_fitted`.
- Suggested replacement, using the empirical pmf: `At $\phi = 1$, $S \approx 0.92$--0.93 in both models, which gives $S^{12} \approx 0.38$ for the core and $S^{61} \approx 0.012$ for \emph{i}ML1515`

---

## Fig. `complexity` → `fig03_complexity.pdf`

The panel letters are unchanged (a–d core, e–h *i*ML1515), so the text citations `a,b`, `d` and `e,h` still match.

Old:
```latex
\includegraphics[width=1\textwidth]{results/complexity_both.png}
\caption{Complexity sweep for the \emph{E.\ coli} core (top, $\phi \in [0,1]$) and \emph{i}ML1515 (bottom, zoomed to $\phi \in [0.95,1]$), 100 replicates each. (a, e) $P_{\rm grow}$ with 95\% Wilson band, the essential-component null $\phi^E$ and the mean-field $S^k$. (b, f) Per-replicate thresholds $\phi^*_i$ with the null density $\mathrm{Beta}(E,1)$. (c, g) Mean-field $S$ and $\chi = P(1-P)$. (d, h) $R = P_{\rm grow}/\phi^E$ and, for \emph{i}ML1515, the conditional growth rate $\bar\mu$.}
```
New:
```latex
\includegraphics[width=\textwidth]{figures/fig03_complexity.pdf}
\caption{Complexity sweep, 100 replicates per model, for the \emph{E.\ coli} core (\textbf{a}--\textbf{d}; $\phi \in [0,1]$, $E = 2$, $k = 12$) and \emph{i}ML1515 (\textbf{e}--\textbf{h}; zoomed to $\phi \in [0.95,1]$, $E = 111$, $k = 61$). (\textbf{a}, \textbf{e}) $P_{\rm grow}$ with 95\% Wilson band, the essential-component null $\phi^E$ and the mean-field $S^k$. (\textbf{b}, \textbf{f}) Per-replicate thresholds $\phi^*_i$ with the null density $\mathrm{Beta}(E,1)$. (\textbf{c}, \textbf{g}) Mean-field $S$ and $\chi = P(1-P)$. (\textbf{d}, \textbf{h}) $R = P_{\rm grow}/\phi^E$ and, for \emph{i}ML1515, the conditional growth rate $\bar\mu(\phi)$ over viable replicates. Thresholds (mean $\pm$ SD): $\phi^* = 0.892 \pm 0.060$ (core) and $0.992 \pm 0.008$ (\emph{i}ML1515), against null $\mathrm{Beta}(E,1)$ means $0.667 \pm 0.236$ and $0.991 \pm 0.009$ (KS $p = 8\times10^{-34}$ and $0.26$).}
```

---

## Fig. `richness` → `fig04_richness.pdf` (two images merged into one)

Old:
```latex
\includegraphics[width=0.49\textwidth]{results/richness_ec_core.png}
\includegraphics[width=0.49\textwidth]{results/richness_iML1515.png}
\caption{Richness sweep for the \emph{E.\ coli} core (left, 100 replicates) and \emph{i}ML1515 (right, 20 replicates).}
```
New:
```latex
\includegraphics[width=\textwidth]{figures/fig04_richness.pdf}
\caption{Richness sweep with the full internal network: (\textbf{a}) \emph{E.\ coli} core ($M = 20$ exchanges, $E_m = 1$, 100 replicates) and (\textbf{b}) \emph{i}ML1515 ($M = 331$, $E_m = 9$, 20 replicates). $P_{\rm grow}(f)$ with 95\% Wilson band, the essential-nutrient null $f^{E_m}$ and the mean-field $S^k$. Thresholds (mean $\pm$ SD): $f^* = 0.555 \pm 0.232$ (core) and $0.914 \pm 0.076$ (\emph{i}ML1515); null means 0.500 and 0.900.}
```

The text cites only `Fig.~\ref{fig:richness}` with no panel letters, so no text change is needed.

---

## Fig. `phase` → `fig05_phase.pdf` (three images merged into one; full-range *i*ML1515 row dropped)

Old:
```latex
\includegraphics[width=0.7\textwidth]{results/joint_ec_core.png}\\
\includegraphics[width=0.85\textwidth]{results/joint_iML1515.png}\\
\includegraphics[width=0.85\textwidth]{results/joint_iML1515_zoomed.png}
\caption{Viability over complexity and richness: FBA (left) and mean-field $S^k$ (right), for the \emph{E.\ coli} core (top), \emph{i}ML1515 (middle), and \emph{i}ML1515 on the zoomed grid (bottom).}
```
New:
```latex
\includegraphics[width=\textwidth]{figures/fig05_phase.pdf}
\caption{Viability over complexity $\phi$ and richness $f$, 20 replicates per grid point, on a shared logarithmic color scale (values below $10^{-4}$ in the darkest color). (\textbf{a}) FBA $P_{\rm grow}$ and (\textbf{b}) mean-field $S^k$ for the \emph{E.\ coli} core on the full $25 \times 25$ grid. (\textbf{c}, \textbf{d}) The same for \emph{i}ML1515 on the zoomed $50 \times 25$ grid ($\phi \in [0.95, 1]$, $f \in [0.6, 1]$). FBA growth requires $f \ge 0.21$ and $\phi \ge 0.79$ in the core, and $f \ge 0.65$ and $\phi \ge 0.968$ in \emph{i}ML1515. The mean-field $S^k$ peaks at 0.38 and 0.012.}
```

**FLAG** (Results, "Joint phase diagram"). The middle row (full *i*ML1515 grid) no longer exists, and two numbers are slightly off:
- Old: `and with $f \ge 0.7$ it persisted down to $\phi \approx 0.78$.`
  New: `and with $f \ge 0.7$ it persisted down to $\phi \approx 0.79$.`
- Old: `In \emph{i}ML1515, growth occurred only at $\phi \ge 0.96$ and $f \ge 0.65$, so we repeated the sweep on a finer grid over that corner (Fig.~\ref{fig:phase}, bottom).`
  New: `In \emph{i}ML1515, the full grid showed growth only at $\phi \ge 0.96$ and $f \ge 0.65$ (not shown), so we repeated the sweep on a finer grid over that corner (Fig.~\ref{fig:phase}c,d), where growth required $\phi \ge 0.968$.`

---

## Fig. `random` → `fig06_random_outcomes.pdf`

Old:
```latex
\includegraphics[width=1\textwidth]{results/random_outcomes_1000.png}
\caption{FBA outcomes for 1{,}000 degree-preserving randomizations of each model. (\textbf{A}) Share of randomized networks that grow under $Sv = 0$, fail only under strict mass balance (waste buildup), or lack a path to some precursor. (\textbf{B}) Number of the 66 \emph{i}ML1515 biomass inputs that cannot be produced, under strict mass balance ($Sv = 0$) and with accumulation allowed; $74.0\%$ of strict failures and $97.8\%$ of path failures miss only 1 or 2 precursors.}
```
New:
```latex
\includegraphics[width=\textwidth]{figures/fig06_random_outcomes.pdf}
\caption{FBA outcomes for 1{,}000 degree-preserving randomizations of each model. (\textbf{a}) Share of randomized networks that grow under $Sv = 0$, fail only under strict mass balance (waste buildup), or lack a path to some precursor (\emph{i}ML1515: 24.7\%, 39.4\%, 35.9\%; every core network grows). (\textbf{b}) Number of the 66 \emph{i}ML1515 biomass inputs that each randomized network cannot produce, under strict mass balance ($Sv = 0$) and with accumulation allowed (paths only). $74.0\%$ of strict failures and $97.8\%$ of path failures miss only 1 or 2 precursors.}
```

Text (Results, "Randomized versus real networks", second paragraph): `(Appendix Fig.~\ref{fig:random}B)` → `(Appendix Fig.~\ref{fig:random}b)`

---

## Fig. `random_structure` → `fig07_random_structure.pdf`

The layout is unchanged (left column real network, right column randomized network). Only the panel letters move to lower case.

Old:
```latex
\includegraphics[width=0.85\textwidth]{results/random_vs_real_structure.png}
\caption{Real (\textbf{left: A, C, E}) and degree-preserving randomized (\textbf{right: B, D, F}; seed 1) \emph{i}ML1515. \textbf{Top (A--B):} flow zones relative to the largest strongly connected component (SCC). \textbf{Middle (C--D):} reachability by network expansion from the medium and ATP/water. \textbf{Bottom (E--F):} biomass inputs produced or missing under strict mass balance ($Sv = 0$), illustrating a representative failure where $65/66$ ($98.5\%$) precursors are synthesized yet growth is blocked ($\mu = 0.0$) by a single missing peripheral precursor (\texttt{murein5px4p\_p}).}
```
New:
```latex
\includegraphics[width=0.9\textwidth]{figures/fig07_random_structure.pdf}
\caption{Real (left: \textbf{a}, \textbf{c}, \textbf{e}) and one degree-preserving randomized (right: \textbf{b}, \textbf{d}, \textbf{f}; seed 0) \emph{i}ML1515. (\textbf{a}, \textbf{b}) Flow zones relative to the largest strongly connected component (SCC). (\textbf{c}, \textbf{d}) Reachability by network expansion from the medium and ATP/water. (\textbf{e}, \textbf{f}) Biomass inputs produced or missing under strict mass balance ($Sv = 0$). The randomized network makes $65/66$ ($98.5\%$) precursors yet cannot grow ($\mu = 0$) because a single peripheral precursor (\texttt{2ohph\_c}) is missing.}
```
(The figure is tall, so `0.9\textwidth` keeps it on one page. Use `\textwidth` if it fits.)

**FLAG: the seed-1 numbers in the text don't match any figure.** The figure in the current draft was made with **seed 0**, and `scripts/compute_random_structure.py` reproduced every number in it. The text cites "seed 1" with different values. Unless those come from a separate seed-1 run that you want to keep (in which case the figure should be seed 1), change them to match the figure:

| Where | Text now (seed 1) | Figure (seed 0) |
|---|---|---|
| Results ¶1: `(seed 1; Appendix Fig.~\ref{fig:random_structure})` | seed 1 | seed 0 |
| Results ¶1: source nodes | `11.6\% to 1.8\%` | `11.6\% to 2.0\%` |
| Results ¶1: largest SCC | `77.5\% to 90.0\%` | `77.5\% to 89.8\%` |
| Results ¶1: reachable, stuck | `reaches 96.0\%, with 76 stuck` | `reaches 96.3\%, with 70 stuck` |
| Results ¶2: `Appendix Fig.~\ref{fig:random_structure}F` | F | f |
| Results ¶3: `network expansion 96\% in the seed-1 network` | seed-1, 96% | `96\% in the seed-0 network` |

Table `rand_structure`, Rand. columns: for *i*ML1515 the table has SCC 89.9%, upstream 2.0%, isolated 0.4%, reachability 96.0%, and its caption says "about 73" stuck. Seed 0 gives 89.8%, 2.0%, 0.4%, 96.3% and 70. If the Rand. column is an average over several randomizations, say so in the caption. If it is one network, align it with seed 0. The Discussion repeats `89.9\% after rewiring`.

---

## Fig. `targeted` → `fig08_targeted.pdf`

Old:
```latex
\includegraphics[width=1\textwidth]{results/ordered_percolation_iML1515.png}
\caption{Targeted versus uniform random reaction removal in \emph{i}ML1515 (20 replicates per metric).}
```
New:
```latex
\includegraphics[width=\textwidth]{figures/fig08_targeted.pdf}
\caption{Targeted versus uniform random reaction removal in \emph{i}ML1515. (\textbf{a}) $P_{\rm grow}(\phi)$ for uniform random removal (100 replicates, with 95\% Wilson band) and for removal biased toward high degree, excess degree, betweenness or closeness (20 replicates each). (\textbf{b}) Per-replicate thresholds $\phi^*_i$ with mean $\pm$ SD. Mann--Whitney tests against uniform removal: betweenness $p = 0.008$ ($0.032$ after Bonferroni correction for four metrics); degree $p = 0.95$, excess degree $0.07$, closeness $0.25$.}
```

Text (Results, "Targeted removal"). This resolves the first `\todo`. **FLAG**: "widest spread" is wrong; degree-targeted removal has the largest SD (0.0100, against 0.0091 for betweenness).
- Old: `Betweenness-targeted removal gave the lowest median and the widest spread, but with 20 replicates per metric the distributions overlap heavily \todo{add a rank test of each metric against uniform removal}.`
- New: `Betweenness-targeted removal gave the lowest median (0.990, against 0.995 for uniform removal) and was the only metric that differed from uniform removal (Mann--Whitney $p = 0.008$; $0.032$ after Bonferroni correction for four metrics; $p \ge 0.07$ for the others). The shift is small, about 11 of 2{,}372 reactions.`

The second `\todo` (centrality ranks of the essential reactions) is not a figure issue and is left as is.

---

## Appendix Fig. `degrees` → `figA1_degree_distributions.pdf` (now both models; power-law fits only)

Old:
```latex
\includegraphics[width=0.9\textwidth]{results/degree_distributions_iML1515.png}
\caption{Degree distributions of \emph{i}ML1515 with power-law and lognormal fits.}
```
New:
```latex
\includegraphics[width=\textwidth]{figures/figA1_degree_distributions.pdf}
\caption{Degree distributions of the \emph{E.\ coli} core (\textbf{a}--\textbf{d}) and \emph{i}ML1515 (\textbf{e}--\textbf{h}): complementary CDF $P(K \ge k)$ of total metabolite degree, non-currency metabolite degree, producers per metabolite and reaction degree, with maximum-likelihood power-law fits above $k_{\min}$ (dotted line). Exponents $\alpha \pm$ SE are given in each panel. Likelihood-ratio tests (power law vs.\ lognormal and vs.\ exponential) are reported in the text.}
```

The text that cites this figure (the heavy-tail paragraph after Fig. `analytical_mdl`) still matches the script's table: *i*ML1515 power law over exponential $p < 0.005$, $\alpha \approx 2.3$–2.5, power law vs. lognormal $p = 0.09$–0.68. No change needed.

---

## Appendix Fig. `zipf` → `figA2_zipf_fit.pdf` (two images merged into one)

Old:
```latex
\includegraphics[width=0.49\textwidth]{results/zipf_fit_textbook.png}
\includegraphics[width=0.49\textwidth]{results/zipf_fit_iML1515.png}
\caption{Zipf fits with a zero-producer spike to the producers-per-metabolite distribution, \emph{E.\ coli} core (left) and \emph{i}ML1515 (right).}
```
New:
```latex
\includegraphics[width=\textwidth]{figures/figA2_zipf_fit.pdf}
\caption{Zipf fits with a zero-producer spike to the number of producers per metabolite $K$, for the \emph{E.\ coli} core (\textbf{a}, \textbf{b}; $\hat\alpha = 1.36 \pm 0.18$, $\hat n = 10$, $\hat p_0 = 0.083$) and \emph{i}ML1515 (\textbf{c}, \textbf{d}; $\hat\alpha = 2.16 \pm 0.03$, $\hat n = 303$, $\hat p_0 = 0.035$). (\textbf{a}, \textbf{c}) Empirical $P(K)$ for $K \ge 1$ and the fitted law. (\textbf{b}, \textbf{d}) Mean-field $S(\phi)$ at $f_{\rm supplied}$ from the empirical producer distribution, the Zipf fit and the Zipf fit with $p_0 = 0$. The fit stays within 0.025 (core) and 0.028 (\emph{i}ML1515) of the empirical curve; without $p_0$ the error is 0.077 and 0.070.}
```

---

## Not about figures (noticed while reading)

- **Compile risk:** the caption of Table `rand_structure` uses `\ashton{...}`, which the preamble never defines (only `\todo` is defined). Unless Overleaf defines it elsewhere, this is an "Undefined control sequence" error. Remove the wrapper or add `\newcommand{\ashton}[1]{#1}`.
- **Duplicate paragraph:** the Introduction has the "Metabolic networks are a natural place to test these ideas…" paragraph twice. The first copy (it ends with "…a cell needs to divide.") is a truncated duplicate of the second.
