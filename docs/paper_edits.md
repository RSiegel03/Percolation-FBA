# Paper edits (S7 / R10)

Old → new text for `project_draft.tex` (Project.zip, Dec 10), to apply by hand in Overleaf.
Every number comes from the full-run data (100 replicates, D10 grids; commit fee6518) through
`out/paper/values.json`. Where a LaTeX macro exists in `out/paper/values.tex` it is named in
brackets, e.g. [`\PhiStarMeanCore`]; numbers without a macro were computed from `data/` in this
session and say which file. M11 and M12 (targeted removal) belong to the teammate; their new
values are listed in the last section for reference only.

Row IDs (M1–M18, U1–U10, D1–D11) refer to `docs/reconcile_plan.md`.

## 0. Before editing

1. **Macros (D5).** Upload `out/paper/values.tex` to Overleaf and add `\input{values.tex}` to the
   preamble. The new text below can then use either the macro or the literal number. Large
   numbers and values in scientific notation are commented out in values.tex (their macro would
   need `\ensuremath`/`{,}` formatting); quote those literally.
2. **Figure files.** Replace every PNG in Overleaf `figures/` with the current
   `out/paper/*.png` (regenerate first: `for f in figures/fig*.py; do python "$f"; done`). Two
   file names change:
   - `figures/base_network_structure.png` → `figures/fig00_base_structure.png` (U7).
   - New `figures/figA3_growth_rate.png` (appendix, D8; label `fig:growth_rate`, §9 below).
3. **D7 resolved (Ryan, 2026-12-14): BiGG everywhere.** The fig07 layout file
   (`random_structure_iML1515.npz`, seed 0) was re-run from the BiGG model, like every other
   result. The real network is unchanged (77.5 / 11.6 / 7.7 / 3.2 %; 73.1 %; 505 stuck). The
   randomized seed-0 network changed: SCC 90.0 %, source 1.9 %, sink 7.7 %, isolated 0.4 %,
   reach 96.1 %, 73 stuck, and FBA makes **61 of 66** precursors (missing `kdo2lipid4_e`,
   `ca2_c`, `murein5px4p_p`, `pheme_c`, `2ohph_c`). The old ecModels network made 65 of 66
   (missing only `2ohph_c`), so the paper's "a single missing precursor" story for panel F no
   longer fits this network. Edits marked **[D7]** use the BiGG numbers.

## 1. Abstract

No change needed. All numbers still hold: 0.892 / 0.992 [`\PhiStarMeanCore`, `\PhiStarMeanIml`],
111 essential reactions, "about 75 %" single-substrate reactions (74.1 / 76.1 %), 96 % vs 73 %
reachability (ensemble 95.9 %, seed 0 96.1 %), 75 % of randomized networks do not grow.

## 2. Background §2.3 Mean-field (M5)

Old:
> We report the mean-field threshold $\phi_c$ in two manners:
> \begin{itemize} \item $\phi_c \approx \arg \max_\phi S'(\phi)$: The point where $S(\phi)$ rises most steeply. \item $\phi_c \approx \arg \max_\phi \left (\chi = S^k (1-S^k) \right )$: ... \end{itemize}

New:
> We report the mean-field threshold $\phi_c$ as the point where $S(\phi)$ rises most steeply,
> $\phi_c = \arg\max_\phi \Delta S/\Delta\phi$ on a grid of step 0.01 (right end of the steepest
> step). When the steepest step is at the end of the grid, $S$ has no interior jump and we
> report no threshold.

Why: $\chi = S^k(1-S^k)$ peaks at $\phi = 1$ in both models because $S^k < 0.5$ everywhere, so it
gives no threshold. No figure computes a susceptibility from $S$ or $S^k$.

## 3. Methods

### §3.3 Media (M1)

Old:
> In the reference medium, we used each model's default glucose minimal medium.

New (keep the sentence, and add after the growth-rate sentence):
> In the mean-field model, the medium enters through the supplied fraction $f$, the fraction of
> non-currency metabolites that have an exchange reaction open for uptake. In the complete
> medium (richness $f = 1$) this is $f_{\rm supplied} = 0.300$ for the core and $0.176$ for
> \emph{i}ML1515 [`\MeanfieldFSuppliedCore`, `\MeanfieldFSuppliedIml`]; at richness $f$ the
> mean-field supplied fraction is $f \cdot f_{\rm supplied}$.

Growth rates (U5) match `model_summary_*.json`: 1.264 / 0.874 and 20.727 / 0.877
[`\GrowthCompleteCore`, `\GrowthMinimalCore`, `\GrowthCompleteIml`, `\GrowthMinimalIml`; the macros
round to 4 significant digits, so 20.73 for iML].

### §3.4 Parameter sweeps (M8, M7, D10)

Old (Joint sweep):
> we used a $25 \times 25$ grid of $(\phi, f)$ with 100 replicates ... we repeated the sweep on a
> zoomed grid over $\phi \in [0.95, 1]$ and $f \in [0.6, 1]$ with a $50 \times 25$ grid.

New:
> we used a $50 \times 50$ grid of $(\phi, f)$ with 100 replicates ... we repeated the sweep on a
> zoomed $50 \times 50$ grid over $\phi \in [0.95, 1]$ and $f \in [0.6, 1]$.

Old (Replicates and uncertainty):
> We ran 100 replicates for each model in the individual complexity and richness sweeps.

New:
> We ran 100 replicates for every sweep and model (complexity, richness, joint, conditional
> growth rate and targeted removal). Thresholds are exact from bisection, so the grid only
> affects the plotted curves: 101 points on $[0, 1]$ for $\phi$ and $f$, and 51 points on
> $\phi \in [0.95, 1]$ for the \emph{i}ML1515 growth-rate sweep.

### §3.7 Randomized networks

No model-source note is needed (D7: every result uses the BiGG model). Add (D3), so Table 2's
randomized columns are defined:
> Structural metrics of the randomized networks (flow zones, path length, diameter and network
> expansion) are means over the same 1{,}000 seeds; path lengths on \emph{i}ML1515 use 200
> random sources per network.

### §3.8 Targeted removal

"(20 replicates per metric)" → "(100 replicates per metric)". Teammate's section; see §10.

## 4. Table 1 (`tab:summary`)

| Row | Old | New | Plan row |
| --- | --- | --- | --- |
| "Reference media $f$; precursors $k$" | label | relabel "Mean-field supplied fraction $f_{\rm supplied}$ (complete medium); precursors $k$", values unchanged 0.300; 12 / 0.176; 61 | M1 |
| Mean-field $\phi_c$ (steepest point); gap $\Delta$ | 0.440; 0.452 / 0.890; 0.102 | unchanged [`\PhiCMfCore`, `\DeltaCore`, `\PhiCMfIml`, `\DeltaIml`] | M2, D2 |
| Mean-field $\phi_c$ (max $\chi$) | empty row | **delete the row** | M5 |
| FBA $f^*$ mean ± width | $0.555 \pm 0.232$ / $0.914 \pm 0.076$ | $0.555 \pm 0.232$ / $0.895 \pm 0.090$ [`\FStarMeanIml`, `\FStarSdIml`] | full run |
| Null Beta($E_m$,1); KS $p$ | ...; $1\times10^{-4}$ / $0.900 \pm 0.090$; 0.64 | ...; $1\times10^{-4}$ / $0.900 \pm 0.090$; 0.50 [`\FigZeroFourKsPIml`] | full run |
| Mean-field $f_c$ | none / none | unchanged [`\FCMfCore`, `\FCMfIml` = none] | M6 |
| "Randomized netwroks that grow (relaxed)" | empty, typo | "Randomized networks that grow (relaxed)": 100\% / 64.1\% [`\PctPathsExistCore`, `\PctPathsExistIml`] | M17 |

Everything else in Table 1 matches the data. Core KS $p$ for richness is $9.9\times10^{-5}$, so
"$1\times10^{-4}$" stays. Caption (M7): "over 100 replicates for both models" is now correct for
every sweep; no change needed.

## 5. Results §4.1 Base network structure

All numbers match `percfba.network_stats` (U1, U2). One rounding: mean metabolite degree in the
core is exactly 7.125 (513 / 72); "7.12" is fine, or write "7.13" [`\MetDegreeMeanCore`].

Figure `fig:base_structure` (U7, follow-up from S5): change the file and caption.

Old:
> \includegraphics[width=\textwidth]{figures/base_network_structure.png}
> \caption{Base bipartite network structure of (\textbf{A}) ... (\textbf{B}) ... rendered with
> degree-normalized force-directed layouts (node area scaled with $\log(1+k)$). Metabolites (blue)
> and internal reactions (orange) form a dense central recycling core surrounded by peripheral
> exchange reactions (green) and biosynthetic branches feeding the biomass objective (red).}

New:
> \includegraphics[width=\textwidth]{figures/fig00_base_structure.png}
> \caption{Base bipartite network structure of (\textbf{a}) \emph{E.\ coli} core ($213$ nodes,
> $513$ directed edges) and (\textbf{b}) genome-scale \emph{i}ML1515 ($5{,}252$ nodes,
> $12{,}458$ directed edges), drawn with degree-normalized force-directed layouts (edge weight
> $1/\sqrt{k_u k_v}$; node area grows with $\log(1+k)$). Metabolites (blue) and internal reaction
> nodes (grey; the two halves of a reversible reaction are separate nodes) form a dense central
> recycling core, surrounded by exchange reactions (purple) and the biosynthetic branches that
> feed the biomass objective (yellow star).}

## 6. Results §4.2 Analytical mean-field model

### Fig. 1 text (M18)

Old:
> with Zipf-distributed producers per metabolite (means $\alpha = 0.5, 1.0, 1.5, 2.0$) and a
> substrate distribution in which 70\% of reactions have two or three substrates
> (Fig.~\ref{fig:analytical_mdl}). Under these conditions $S(\phi)$ stays low and then rises
> sharply, and more producers per metabolite ($\alpha$ inversely proportional to average number
> of producers) move the rise to lower $\phi$.

New:
> with Zipf-distributed producers per metabolite (Zipf exponents $\alpha = 0.5, 1.0, 1.5, 2.0$
> with at most $n = 50$ producers, i.e. mean numbers of producers 18.7, 11.1, 5.5 and 2.8) and a
> substrate distribution in which 70\% of reactions have two or three substrates
> (Fig.~\ref{fig:analytical_mdl}). For $\alpha = 0.5$ and 1.0, $S(\phi)$ stays low and then rises
> sharply, at $\phi_c \approx 0.11$--$0.13$ and $0.19$--$0.24$ depending on $f$. For
> $\alpha = 1.5$ and 2.0 the rise is smooth, with no interior jump. A smaller exponent means more
> producers per metabolite, which moves the rise to lower $\phi$.

Values: `fig01.alpha*_f*.phi_c` (0.1325 / 0.1175 / 0.1075; 0.24 / 0.21 / 0.185; none for 1.5, 2.0).
Mean producers from the plan's M18 row (Zipf(α, n = 50) mean).

### Fig. 1 caption (M18)

Old:
> ... and the $(\phi, f)$ map, for various Zipf producer distributions.}

New:
> ... and the $(\phi, f)$ map ($\alpha = 1.5$). Producers per metabolite follow a Zipf law with
> exponent $\alpha = 0.5$--2.0 (colour) and at most $n = 50$ producers; substrates per reaction
> follow $[0, 0.3, 0.5, 0.2]$ for 0--3 substrates; supplied fraction $f = 0.05, 0.10, 0.15$
> (line style); $k = 20$ independent precursors.}

### Zipf paragraph

Delete `\todo{verify numbers/update plot}`: all numbers match figA2 (α̂ 2.16 ± 0.03 / 1.36 ± 0.18;
p̂0 0.035 / 0.083; S error 0.028 / 0.025; without p0 0.070 / 0.077) [`\FigATwoAlphaIml`,
`\SErrFitIml`, `\SErrNopZeroIml`, ...].

### φ_c sentence (M3, D1)

Old:
> The mean-field $\phi_c$ we report for the real networks (0.440 for the core, 0.890 for
> \emph{i}ML1515) is the steepest point of a smooth curve, not a true threshold.

New:
> The mean-field $\phi_c$ we report for the real networks (0.44 for the core, 0.89 for
> \emph{i}ML1515; Table~\ref{tab:summary}) uses the empirical producer distribution, not the Zipf
> fit, and is the steepest point of a smooth curve, not a true threshold. With the Zipf fit the
> curve is smoother still: $\phi_c = 0.31$ for the core, and for \emph{i}ML1515 $S$ is still rising
> at $\phi = 1$.

Note: fig02 draws the empirical curve on a finer grid and marks its $\phi_c$ at 0.4325 / 0.8875
[`\PhiCCoreEmpirical`, `\PhiCImlEmpirical`]; Table 1 uses the 0.01 grid of the complexity sweep
(0.440 / 0.890). The two agree to two decimals, which is why the text quotes 0.44 / 0.89.

### S, S^k sentence (M4)

Old:
> At $\phi = 1$, $S \approx 0.92$ in both models, which gives $S^{12} \approx 0.38$ for the core and
> $S^{61} \approx 0.006$ for \emph{i}ML1515, whereas FBA finds that the complete networks always
> grow.

New:
> At $\phi = 1$, with the empirical producer distribution, $S = 0.92$ (core) and 0.93
> (\emph{i}ML1515), which gives $S^{12} \approx 0.38$ for the core and $S^{61} \approx 0.012$ for
> \emph{i}ML1515 (the values behind Figs.~\ref{fig:complexity} and~\ref{fig:phase}), whereas FBA
> finds that the complete networks always grow. The Zipf fit of Fig.~\ref{fig:analytical_fitted}
> gives slightly lower values (0.33 and 0.006).

[`\SAtOneCoreEmpirical` 0.9226, `\SAtOneImlEmpirical` 0.9302, `\SkAtOneCoreEmpirical` 0.3803,
`\SkAtOneImlEmpirical` 0.01214; Zipf `\SkAtOneCoreFZeroThree` 0.3292, `\SkAtOneImlFZeroOneSevenSix`
0.005565.]

### Fig. 2 caption (M3, S5 follow-up)

Old:
> \caption{Mean-field model with Zipf-fitted producer distributions and each model's own substrate
> distribution and $k$. Top: \emph{E.\ coli} core. Bottom: \emph{i}ML1515. Grey curves use the
> synthetic substrate distribution for comparison. }

New:
> \caption{Mean-field model with Zipf-fitted producer distributions and each model's own substrate
> distribution and $k$. Top: \emph{E.\ coli} core. Bottom: \emph{i}ML1515. (a) $S(\phi)$ for
> $f = 0.05$, $0.10$ and the complete medium $f_{\rm supplied}$; (b) predicted viability $S^k$;
> (c) $S$ over $(\phi, f)$, dashed white line = complete medium. Grey curves use the synthetic
> substrate distribution for comparison. The thin black curve uses the empirical producer
> distribution at $f_{\rm supplied}$; its dot marks the mean-field $\phi_c$ of
> Table~\ref{tab:summary}.}

## 7. Results §4.3 Complexity sweep

### Core paragraph (M16, U8)

Old: "(mean $0.667 \pm 0.236$; KS $p \approx 10^{-33}$)"
New: "(mean $0.667 \pm 0.236$; KS $p = 8 \times 10^{-34}$)" [`\FigZeroThreeNullMeanCore`,
`\FigZeroThreeNullSdCore`; KS $p = 7.59\times10^{-34}$].

Unchanged and correct: $\phi^* = 0.892 \pm 0.060$; about 8 of 73 removed (7.9); "about 8
essential reactions would match the mean ... width of 0.097" (U8: $E = 8.26$ gives SD 0.097);
$\chi$ peak near 0.89 [`\ChiPeakFbaCore`]; core $\bar\mu$ falls to 0.04 at $\phi = 0.70$
[`\MuFirstViableCoreComplexity`, `\FirstViableXCoreComplexity`].

Add the appendix reference to the $\bar\mu$ sentence (D8):
> ... fell gradually from 1 to about 0.04 at the lowest viable complexities (Appendix
> Fig.~\ref{fig:growth_rate}a), ...

### iML1515 paragraph (M10)

Old:
> Unlike in the core, $\bar\mu$ stayed between 0.87 and 1 at every grid point above the threshold,
> so in \emph{i}ML1515 growth is lost at a finite rate, as expected when a single essential
> reaction switches it off.

New:
> Unlike in the core, $\bar\mu$ stays high down to the threshold (Appendix
> Fig.~\ref{fig:growth_rate}a): it is between 0.89 and 1 wherever at least 10 of the 100
> replicates grow ($\phi \ge 0.983$), and between 0.62 and 0.94 closer to the threshold, where only
> 1--3 replicates grow (first viable $\phi = 0.96$, $\bar\mu = 0.93$). In \emph{i}ML1515 growth is
> therefore lost at a finite rate, as expected when a single essential reaction switches it off.

Source: `data/mu_iML1515_zoomed.npz` (41 of 51 grid points viable; minimum $\bar\mu = 0.62$ at
$\phi = 0.965$ with 2 viable replicates) [`\FirstViableXImlComplexity` 0.96,
`\MuFirstViableImlComplexity` 0.9296].

Unchanged and correct: $0.992 \pm 0.008$; about 18 removed; 2,276–2,372 kept; null
$0.991 \pm 0.009$, KS $p = 0.26$; widths about 4 and 19 reactions; $\Delta$ 0.452 / 0.102.

### Fig. 3 caption (Figure table, M5, D8)

Old:
> (c, g) Susceptibility ($\chi = P(1-P)$) using Null approximation, Mean-Field approximation, and
> FBA-observed values for $P_{grow}$. (d, h) $R = P_{\rm grow}/\phi^E$ and the conditional growth
> rate $\bar\mu$ w.r.t. complexity (calculated only with viable networks).}

New:
> (c, g) Outcome variability $\chi = P(1-P)$ for the FBA-observed $P_{\rm grow}$ and for the null
> $\phi^E$; no $\chi$ is computed for the mean-field model, whose $S^k$ stays below 0.5.
> (d, h) $R = P_{\rm grow}/\phi^E$. The conditional growth rate $\bar\mu$ is in Appendix
> Fig.~\ref{fig:growth_rate}.}

## 8. Results §4.4 Richness and §4.5 Joint phase diagram

### Richness text (full run)

Old:
> and \emph{i}ML1515 needed $f^* = 0.914 \pm 0.076$ ... consistent with $\mathrm{Beta}(9,1)$ (mean
> $0.900 \pm 0.090$; KS $p = 0.64$).

New:
> and \emph{i}ML1515 needed $f^* = 0.895 \pm 0.090$ ... consistent with $\mathrm{Beta}(9,1)$ (mean
> $0.900 \pm 0.090$; KS $p = 0.50$).

[`\FStarMeanIml`, `\FStarSdIml`, `\FigZeroFourNullMeanIml`, `\FigZeroFourNullSdIml`,
`\FigZeroFourKsPIml`.] Core unchanged (0.555 ± 0.232; KS $p = 10^{-4}$). "0.87 to 0.93" unchanged
[`\SMinCore` ... `\SMaxIml`].

### Fig. 4 caption (Figure table)

Old:
> \caption{Richness sweep for the \emph{E.\ coli} core (left) and \emph{i}ML1515 (right).}

New:
> \caption{Richness sweep on the complete network for the \emph{E.\ coli} core (left) and
> \emph{i}ML1515 (right), 100 replicates each: observed $P_{\rm grow}(f)$ with 95\% Wilson band,
> the essential-nutrient null $f^{E_m}$ ($E_m = 1$ and 9), and the mean-field $S^k$ at $\phi = 1$
> with supplied fraction $f \cdot f_{\rm supplied}$.}

### Joint phase text (M15)

Old:
> with every reaction present, growth persisted down to $f \approx 0.2$, and with $f \ge 0.7$ it
> persisted down to $\phi \approx 0.78$. The mean-field $S^k$ map is far wider, predicting some
> viability down to $\phi \approx 0.35$ at high $f$, and has no sharp boundary. In \emph{i}ML1515,
> growth occurred only at $\phi \ge 0.96$ and $f \ge 0.65$, so we repeated the sweep on a finer grid
> over that corner (Fig.~\ref{fig:phase}, bottom).

New:
> with every reaction present, growth persisted down to $f \approx 0.20$, and with every nutrient
> present it persisted down to $\phi \approx 0.73$. The mean-field $S^k$ map is far wider,
> predicting some viability ($S^k > 10^{-3}$) down to $\phi \approx 0.4$ at high $f$, and has no
> sharp boundary. In \emph{i}ML1515, growth occurred only in a small corner, so we swept a finer
> grid over $\phi \in [0.95, 1]$, $f \in [0.6, 1]$ (Fig.~\ref{fig:phase}, bottom). There, growth
> needed $\phi \ge 0.96$, and at $\phi = 1$ it persisted to the lower edge of the window,
> $f = 0.6$.

Values: `fig05.core.f_min` 0.204, `fig05.core.phi_min` 0.735 [`\FMinCore`, `\PhiMinCore`];
`fig05.iml_zoom.phi_min` 0.964, `f_min` 0.60 = grid edge [`\PhiMinImlZoom`, `\FMinImlZoom`]. The
core minimum $\phi$ is the same for every $f \ge 0.6$. Mean-field threshold from
`joint_textbook.npz` `mf` ($S^k > 10^{-3}$ from $\phi = 0.41$; $> 10^{-4}$ from 0.29). The plan's
M15 proposal (0.97 / 0.79) predates the full run; these replace it.

### Fig. 5 caption (Figure table)

Old:
> \caption{Viability over complexity and richness: (a) FBA-observed joint sweep on \emph{E. coli}
> core and (b) mean-field $S^k$ estimation. (c) \emph{i}ML1515 joint sweep (on a finer grid) for
> FBA and (d) the mean-field approximation.}

New:
> \caption{Viability over complexity and richness: (a) FBA-observed $P_{\rm grow}$ on the
> \emph{E.\ coli} core ($50 \times 50$ grid over $[0,1]^2$) and (b) the mean-field $S^k$.
> (c) \emph{i}ML1515 FBA $P_{\rm grow}$ on a $50 \times 50$ grid over $\phi \in [0.95, 1]$,
> $f \in [0.6, 1]$ and (d) the mean-field $S^k$ there. 100 replicates per grid point; one shared
> logarithmic colour scale.}

## 9. Results §4.6 Randomized versus real networks

### First paragraph (M13, U4, D9) **[D7]**

Old:
> In one representative randomization of \emph{i}ML1515 (seed 1; ...), the one-way input layer
> almost disappears (source nodes fall from 11.6\% to 1.8\% of nodes) and the recycling core grows
> (the largest SCC rises from 77.5\% to 90.0\%). ... whereas the randomized network reaches
> 96.0\%, with 76 stuck.

New:
> In one representative randomization of \emph{i}ML1515 (seed 0; ...), the one-way input layer
> almost disappears (source nodes fall from 11.6\% to 1.9\% of nodes) and the recycling core grows
> (the largest SCC rises from 77.5\% to 90.0\%). ... whereas the randomized network reaches
> 96.1\%, with 73 stuck.

[`\PctSourceRand` 1.904, `\PctSccRand` 90.00, `\ReachPctRand` 96.11, `\StuckRand` 73.]

Old (same paragraph):
> shortening mean path length from $5.04$ to $4.15$ (diameter $16 \to 10.9$) in \emph{i}ML1515 and
> from $4.17$ to $3.68$ in the core.

New (ensemble means over 1,000 seeds, D3):
> shortening mean path length from $5.04$ to $4.12$ (diameter $16 \to 10.5$) in \emph{i}ML1515 and
> from $4.17$ to $3.69$ (diameter $10 \to 8.3$) in the core (means over 1{,}000 randomizations).

[`\RandMeanPathLengthMeanIml` 4.116, `\RandDiameterMeanIml` 10.52, `\RandMeanPathLengthMeanCore`
3.688, `\RandDiameterMeanCore` 8.322.] "Isolated 3.2 % → 0.4 %; 2.8 % → 2.4 %" unchanged
[`\RandPctIsolatedMeanIml` 0.40, `\RandPctIsolatedMeanCore` 2.36].

### Second paragraph **[D7]**

The ensemble numbers match (1,000 / 247 / 394 / 359; 2.0 and 0.58 of 66). The last sentence,
about the seed-0 network of panel F, changes.

Old:
> Appendix Fig.~\ref{fig:random_structure}F illustrates this fragility directly: $65$ of $66$
> ($98.5\%$) biomass precursors are produced at steady state, yet losing synthesis of a single
> low-degree precursor reduces biomass growth to zero.

New:
> Fig.~\ref{fig:random_structure}F illustrates this fragility in the seed-0 network: $61$ of $66$
> ($92.4\%$) biomass precursors are produced at steady state, yet the five missing ones (four
> at the ends of peripheral pathways, the lipid A, murein, heme and ubiquinone precursors, plus
> cytosolic calcium) are enough to reduce biomass growth to zero.

[`\PrecMadeRand` 61, `\PrecNeededRand` 66.] Missing ids: `kdo2lipid4_e`, `murein5px4p_p`,
`pheme_c`, `2ohph_c` (ubiquinone pathway), `ca2_c`. If you prefer the "single precursor" example,
note that seed 0 misses 5 while the ensemble mean is 2.0; choosing another seed for the figure
would be a new decision.

### Table 2 (`tab:rand_structure`; M14, U3, D3)

The randomized columns become ensemble means over seeds 0–999 (`random_structure_ensemble_*.npz`
via values.json). Changed cells in bold:

| Metric | Core Real | Core Rand. (old → new) | iML Real | iML Rand. (old → new) |
| --- | --- | --- | --- | --- |
| Recycling core (SCC) | 83.1 % | 84.6 → **84.7 %** | 77.5 % | 89.9 % (unchanged) |
| Upstream of recycling core | 7.5 % | 6.0 → **5.9 %** | 11.6 % | 2.0 % (unchanged) |
| Isolated from recycling core | 2.8 % | 2.4 % (unchanged) | 3.2 % | 0.4 % (unchanged) |
| Mean shortest path length (LCC) | 4.17 | 3.68 → **3.69** | 5.04 | 4.15 → **4.12** |
| Network-expansion reachability | 100.0 % | 99.5 → **100.0 %** | 73.1 % | 96.0 → **95.9 %** |
| FBA viability ($Sv = 0$) | 100 % | 100 % | 100 % | 24.7 % |

Macros: `\RandPctSccMeanCore`, `\RandPctSourceMeanCore`, `\RandPctIsolatedMeanCore`,
`\RandMeanPathLengthMeanCore`, `\RandReachPctMeanCore` (99.99; ensemble SD 0.12) and the `...Iml`
versions. Real columns: `\PctSccCore`, ..., `\RealReachPctIml`.

Caption, old:
> Network expansion left $505$ metabolites unreached in curated \emph{i}ML1515 and about $73$ in
> the randomized \emph{i}ML1515 networks. FBA viability was evaluated with $n=1{,}000$ trials.

New:
> Randomized columns are means over 1{,}000 degree-preserving randomizations (seeds 0--999).
> Network expansion left $505$ metabolites unreached in curated \emph{i}ML1515 and $77 \pm 10$
> (mean $\pm$ SD) in the randomized \emph{i}ML1515 networks. FBA viability was evaluated on the
> same 1{,}000 networks.

[`\RandStuckMetsMeanIml` 76.78, `\RandStuckMetsSdIml` 10.24.] Also remove the `\ashton{...}` wrapper
around the caption: every number in the table is now produced by repo code (U1–U4).

### Third paragraph (M13) **[D7]**

Old: "(network expansion 96\% in the seed-1 network, mean-field $S \approx 0.92$ at $\phi = f = 1$)"
New: "(network expansion 96\% in the seed-0 network and on average over the ensemble, mean-field
$S = 0.92$--$0.93$ at $\phi = f = 1$)" (seed 0: 96.1 %; ensemble: 95.9 %).

### Fig. 6 caption

No change: 74.0 % and 97.8 % match [`\PctMissingFewStrictIml`, `\PctMissingFewPathsIml`] (U10).

### Fig. 7 caption (M13) **[D7]**

Old:
> (\textbf{right: B, D, F}; seed 1) ... by a single missing peripheral precursor
> (\texttt{murein5px4p\_p}).}

New:
> (\textbf{right: B, D, F}; seed 0) \emph{i}ML1515. ... \textbf{Bottom (E--F):} biomass inputs
> produced or missing under strict mass balance ($Sv = 0$), illustrating a representative
> failure where $61/66$ ($92.4\%$) precursors are synthesized yet growth is blocked
> ($\mu = 0$) by five missing peripheral precursors.}

Old caption phrase to replace: "where $65/66$ ($98.5\%$) precursors are synthesized yet growth is
blocked ($\mu = 0.0$) by a single missing peripheral precursor (\texttt{murein5px4p\_p})".

Also (label consistency): Fig. 7 is placed in the main text, but §4.6 calls it "Appendix
Fig.~\ref{fig:random_structure}" (twice) and Fig. 6 "Appendix Fig.~\ref{fig:random}". Either move
both figures to the appendix or drop "Appendix" from those references.

## 10. Discussion and Limitations

### §5.2 Limits of the mean-field approximation (ensemble values)

Old: "In randomized \emph{i}ML1515, network expansion reached $96.0\%$ of metabolites"
New: "In randomized \emph{i}ML1515, network expansion reached $95.9\%$ of metabolites on average"
[`\RandReachPctMeanIml`]. "64.1 %", "77.5 % versus 89.9 %", "66" unchanged.

### §5.5 Limitations (M8, M9)

Old:
> The \emph{i}ML1515 richness sweep, the joint sweeps and the targeted-removal runs used 20
> replicates, which leaves their confidence bands wide.

New: delete the sentence (every sweep now uses 100 replicates). If a replicate statement is
wanted: "All sweeps used 100 replicates; near the \emph{i}ML1515 threshold only a few replicates
grow, so $\bar\mu$ there rests on 1--3 networks per grid point."

Old:
> The 51-point $\phi$ grid resolved $\bar\mu$ at only a few points above the \emph{i}ML1515
> threshold.

New: delete (the 51-point grid on $[0.95, 1]$ has 41 viable points).

## 11. New appendix figure (D8)

Add after Fig. A2:

```latex
\begin{figure}[h]
\centering
\includegraphics[width=\textwidth]{figures/figA3_growth_rate.png}
\caption{Conditional growth rate $\bar\mu$ (FBA growth relative to the full network in the
complete medium, averaged over the replicates that grow; error bars are the standard error)
for the \emph{E.\ coli} core (top) and \emph{i}ML1515 (bottom). (a) Along complexity $\phi$
(\emph{i}ML1515 zoomed to $\phi \in [0.95, 1]$), (b) along richness $f$, with the FBA mean
threshold $\pm$ SD shaded, and (c) over the joint $(\phi, f)$ grid. 100 replicates.}
\label{fig:growth_rate}
\end{figure}
```

Numbers it supports: core $\bar\mu$ 0.04 at $\phi = 0.70$ and 0.18 at $f = 0.15$; iML 0.93 at
$\phi = 0.96$ and 0.73 at $f = 0.62$; joint minima 0.066 (core) and 0.25 (iML), with 16.7 % and
36.8 % of grid cells viable [`\MuFirstViable*`, `\MuMinCoreJoint`, `\MuMinImlJoint`,
`\PctCellsViable*`].

## 12. For the teammate (M11, M12, Fig. 8; not to apply here)

Targeted removal now has 100 replicates per metric (was 20). New values, from `fig08`:

| Metric | mean | SD | median | MWU p vs uniform |
| --- | --- | --- | --- | --- |
| uniform | 0.9923 | 0.0081 | 0.9945 | – |
| degree | 0.9907 | 0.0080 | 0.9928 | 0.059 |
| excess degree | 0.9925 | 0.0074 | 0.9945 | 0.83 |
| betweenness | 0.9911 | 0.0059 | 0.9916 | 0.010 (Bonferroni ×4: 0.042) |
| closeness | 0.9932 | 0.0062 | 0.9949 | 0.68 |

Consequences for §4.5: the old means (0.991 / 0.991 / 0.988 / 0.994) change to 0.991 / 0.993 /
0.991 / 0.993; betweenness still has the lowest median and is the one significant shift, but it no
longer has the widest spread (its SD is the smallest). Fig. 8 caption "(20 replicates per
metric)" → 100; Methods §3.8 likewise. The essential-reaction `\todo` (U9) is §12a.

## 12a. §4.4 essential-reaction centrality (U9, step S8)

Computed by `scripts/compute_essential_centrality.py` → `data/essential_centrality_iML1515.npz`
(graph only), compared by `percfba.targeted.essential_centrality`: the 111 reactions essential in
the complete medium against the other 2,261 internal reactions, with the four Fig. 8 centralities.

| Metric | mean percentile, essential | mean percentile, rest | essential in top 10 % (all reactions there) | MWU p |
| --- | --- | --- | --- | --- |
| degree | 0.528 | 0.499 | 8.1 % (9.0 %) | 0.28 |
| excess degree | 0.528 | 0.499 | 8.1 % (9.0 %) | 0.28 |
| betweenness | 0.549 | 0.498 | 8.1 % (10.0 %) | 0.065 |
| closeness | 0.525 | 0.499 | 5.4 % (10.1 %) | 0.35 |

Macros: `\MeanPercentileEssentialImlDegree`, `\MeanPercentileRestImlDegree`,
`\PctEssentialInTopImlDegree`, `\PctAllInTopImlDegree`, `\MwuPImlDegree`, and the same with
`ExcessDegree`→`Excess`, `Betweenness`, `Closeness` suffixes (see values.tex, group `essential`).
Degree and excess degree give identical ranks (excess = degree − 1).

Old (end of §4.4):
> In \emph{i}ML1515, what matters is whether one of the 111 essential reactions is hit, which
> suggests that these reactions are not concentrated among the most central ones \todo{test
> directly: centrality ranks of the 111 essential reactions vs the rest}.

New:
> In \emph{i}ML1515, what matters is whether one of the 111 essential reactions is hit, and these
> reactions are not concentrated among the most central ones. Their mean percentile rank is
> 0.53 for degree, 0.55 for betweenness and 0.53 for closeness, against 0.50 for the other 2{,}261
> internal reactions, and no metric separates the two groups (two-sided Mann--Whitney $p = 0.28$,
> 0.065 and 0.35). Only 8\% of essential reactions are among the 10\% most central by degree or
> betweenness, and 5\% by closeness. Centrality-targeted removal therefore hits essential reactions
> about as often as random removal does.

Also add to Methods §3.8 (end):
> To test whether essential reactions are central, we compared the centralities of the 111
> reactions essential in the complete medium with those of all other internal reactions
> (percentile ranks, two-sided Mann--Whitney test).


## 13. Coverage check

| Row | Where handled |
| --- | --- |
| M1 | §3 Media, §4 Table 1 |
| M2 | §4 Table 1 (unchanged values, one rule in code) |
| M3 | §6 φ_c sentence, Fig. 2 caption |
| M4 | §6 S, S^k sentence |
| M5 | §2, §4 Table 1, §7 Fig. 3 caption |
| M6 | §4 Table 1 (unchanged) |
| M7 | §4 Table 1 caption (now correct) |
| M8 | §3 sweeps, §10 Limitations |
| M9 | §10 Limitations |
| M10 | §7 iML paragraph |
| M11, M12 | §12 (teammate) |
| M13 | §9 paragraphs 1 and 3, Fig. 7 caption |
| M14 | §9 Table 2 (ensemble means) |
| M15 | §8 joint phase text |
| M16 | §7 core paragraph |
| M17 | §4 Table 1 |
| M18 | §6 Fig. 1 text and caption |
| Captions | Fig. 1, 2, 3, 4, 5, 7, base structure, Table 2: edited; Fig. 6, A1, A2: unchanged; Fig. 8: teammate; Fig. A3: new |
| U1–U4 | §5, §9 (all now from repo code) |
| U5, U6 | §3 Media; Table 1 E (minimal) 13 / 252 matches `\EMinimalCore`, `\EMinimalIml` |
| U7 | §5 base-structure figure |
| U8 | §7 core paragraph (unchanged) |
| U9 | §12a (step S8) |
| U10 | §9 Fig. 6 caption (unchanged) |
| Full-run changes (fee6518) | fig04 iML f*, KS (§4, §8); fig05 boundaries (§8); figA3 (§7, §11); fig08 (§12) |
