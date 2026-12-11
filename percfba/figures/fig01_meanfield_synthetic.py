"""Fig. 1 (fig:analytical_mdl): mean-field AND-OR model on synthetic degree distributions.

Ported from ECcore notebook cell A3 "# Theory on example degree distributions"
(was archive:results/EC_Core_mean_field_percolation.png = archive:results/analytical_model.png).

No model and no FBA: the inputs are the synthetic pmfs below, and the mean-field
fixed point (percfba.meanfield, cell A2) is cheap, so it is computed here instead of
being cached. Same parameters as A3:
  substrates per reaction  [0, .3, .5, .2]  (SYNTHETIC_SUB_PMF)
  producers per metabolite Zipf(alpha, n = 50), alpha = 0.5, 1.0, 1.5, 2.0, no p0 spike
  supplied fraction        f = 0.05, 0.10, 0.15;  k = 20 independent precursors

Panels:
  (a) fixed point S(phi)       colour = alpha, line style = f
  (b) P_grow ~ S^k, k = 20
  (c) S over (phi, f) for alpha = 1.5
"""
from __future__ import annotations


import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import zipfian

from percfba import style  # noqa: E402
from percfba.meanfield import SYNTHETIC_SUB_PMF, mean_field, mean_field_curve, pgf  # noqa: E402

K_TARGETS = 20                                 # A3: independent biomass precursors
N_ZIPF = 50                                    # A3: max producers per metabolite
ALPHAS = [0.5, 1.0, 1.5, 2.0]
F_STYLES = [(0.05, ":"), (0.10, "--"), (0.15, "-")]   # A3: small dotted, high solid
ALPHA_MAP = 1.5                                # alpha of the (phi, f) map
PHIS = np.linspace(0, 1, 401)
PHI_GRID, F_GRID = np.linspace(0, 1, 101), np.linspace(0, 0.3, 61)

# alpha is ordered, so an ordered ramp (dark -> light = flat -> steep Zipf tail).
# plasma, cut before its pale yellow end; no other figure uses it, so it never
# collides with FBA C0 / mean-field C3, and it is distinct from the viridis map in (c).
ALPHA_COLOR = dict(zip(ALPHAS, plt.cm.plasma(np.linspace(0.0, 0.78, len(ALPHAS)))))


def inputs():
    return []   # synthetic: nothing cached is read


def prod_pmf(alpha):
    """A3's producer pmf, indexed by K = 0..N_ZIPF (P(K=0) = 0)."""
    return zipfian.pmf(np.arange(N_ZIPF + 1), alpha, N_ZIPF)


def load():
    """All curves and the (phi, f) map, as in A3."""
    curves = {}
    for alpha in ALPHAS:
        for f, _ in F_STYLES:
            curves[alpha, f] = mean_field_curve(PHIS, f, SYNTHETIC_SUB_PMF, prod_pmf(alpha))
    G_R, G_M = pgf(SYNTHETIC_SUB_PMF), pgf(prod_pmf(ALPHA_MAP))
    S_pd = np.array([[mean_field(p, f, G_R, G_M)[0] for p in PHI_GRID] for f in F_GRID])
    return dict(curves=curves, S_pd=S_pd)


def report(r):
    lines = [f"substrate pmf {SYNTHETIC_SUB_PMF.tolist()}, Zipf n = {N_ZIPF}, k = {K_TARGETS}",
             "  alpha     f   mean K   S(phi=1)   S^k(phi=1)   phi_c (steepest S)"]
    for (alpha, f), (S, phi_c) in r["curves"].items():
        mK = np.dot(np.arange(N_ZIPF + 1), prod_pmf(alpha))
        lines.append(f"  {alpha:5.1f}  {f:4.2f}  {mK:7.2f}   {S[-1]:8.3f}   {S[-1] ** K_TARGETS:10.3g}"
                     f"   {'none' if phi_c is None else f'{phi_c:.3f}'}")
    return "\n".join(lines)


# ---------------------------------------------------------------- legends
def alpha_handles():
    return [Line2D([], [], color=ALPHA_COLOR[a], label=rf"$\alpha$ = {a}") for a in ALPHAS]


def f_handles():
    return [Line2D([], [], color="0.25", ls=ls, label=f"$f$ = {f:.2f}") for f, ls in F_STYLES]


def _legend(a, handles, legend, title, loc):
    if legend == "below":
        style.legend_below(a, handles=handles, title=title, ncol=2)
    elif legend:
        a.legend(handles=handles, title=title, loc=loc)


# ---------------------------------------------------------------- panels
def panel_S(a, r, legend=True):
    for (alpha, f), (S, _) in r["curves"].items():
        a.plot(PHIS, S, color=ALPHA_COLOR[alpha], ls=dict(F_STYLES)[f])
    a.set(xlim=(0, 1), ylim=(0, 1.02), xlabel=style.LABEL["phi"], ylabel=style.LABEL["S"])
    _legend(a, alpha_handles(), legend, r"producers $\sim$ Zipf($\alpha$)", "upper left")


def panel_viability(a, r, legend=True):
    for (alpha, f), (S, _) in r["curves"].items():
        a.plot(PHIS, S ** K_TARGETS, color=ALPHA_COLOR[alpha], ls=dict(F_STYLES)[f])
    a.set(xlim=(0, 1), ylim=(-0.02, 1.02), xlabel=style.LABEL["phi"],
          ylabel=r"$P_{\rm grow} \approx S^k$")
    a.text(0.04, 0.96, rf"$k$ = {K_TARGETS}", transform=a.transAxes, ha="left", va="top",
           fontsize="small")
    _legend(a, f_handles(), legend, "richness", "upper left")


def panel_map(a, r):
    im = a.pcolormesh(PHI_GRID, F_GRID, r["S_pd"], shading="auto", cmap=style.SEQ_CMAP,
                      vmin=0, vmax=1, rasterized=True)
    a.set(xlabel=style.LABEL["phi"], ylabel=style.LABEL["f"])
    a.text(0.04, 0.96, rf"$\alpha$ = {ALPHA_MAP}", transform=a.transAxes, ha="left", va="top",
           fontsize="small", color="w")
    return im


def plot(axes, legend="below"):
    r = load()
    panel_S(axes[0], r, legend)
    panel_viability(axes[1], r, legend)
    im = panel_map(axes[2], r)
    return r, im


def make(target="paper"):
    style.use(target)
    fig, axes = plt.subplots(1, 3, figsize=style.size("paper_full", aspect=0.36),
                             layout="constrained")
    r, im = plot(axes)
    print(report(r))
    style.panel_labels(axes, x=-0.22)
    fig.colorbar(im, ax=axes[2], label=style.LABEL["S"], aspect=25)
    return fig


def summary():
    """phi_c (steepest S, None = no interior jump) and S(phi=1) for each (alpha, f)."""
    out = {}
    for (alpha, f), (S, phi_c) in load()["curves"].items():
        key = f"alpha{alpha:g}_f{f:g}"
        out[f"{key}.phi_c"], out[f"{key}.S_at_1"] = phi_c, float(S[-1])
    return out


def main():
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for p in style.save_fig(fig, "fig01_meanfield_synthetic", "paper", inputs=inputs()):
        print("wrote", p)


if __name__ == "__main__":
    main()
