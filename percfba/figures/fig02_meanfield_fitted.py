"""Fig. 2 (fig:analytical_fitted): mean-field AND-OR model with fitted degree pmfs.

Ported from notebook cell B2d (iML nb cell 18, ECcore nb cell 19); was
archive:results/analytical_model_fitted_{textbook,iML1515}.png. A3 again, with the
model's own parameters instead of assumed ones:
  producer pmf   Zipf(alpha_hat, n_hat) + spike p0_hat at K = 0   (B2c fit)
  substrate pmf  the model's own (B2); grey = A3's synthetic [0, .3, .5, .2]
  k              the model's non-currency biomass precursors
  f              A3's 0.05 and 0.10, plus f_supplied (the model's complete medium)

Reads only meanfield_inputs_<model>.npz (scripts/compute_meanfield_inputs.py).
No cobra and no FBA: the mean-field fixed point is computed here (~30 s/model).

Rows: E. coli core, iML1515. Columns:
  (a) fixed point S(phi)       line style = f; grey = synthetic substrate pmf
  (b) P_grow ~ S^k (symlog)
  (c) S over (phi, f), dashed white line = complete medium
"""
from __future__ import annotations


import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from percfba import style, paths  # noqa: E402
from percfba.meanfield import SYNTHETIC_SUB_PMF, mean_field, mean_field_curve, pgf  # noqa: E402

MODELS = ["textbook", "iML1515"]
PHIS = np.linspace(0, 1, 401)
PHI_GRID, F_GRID = np.linspace(0, 1, 101), np.linspace(0, 0.3, 61)
F_LS = [":", "--", "-"]          # 0.05, 0.10, complete medium (as B2d)
MF = style.C["meanfield_S"]["color"]
SYN = "0.6"                      # B2d: grey = synthetic substrate pmf


def inputs():
    return [paths.data(f"meanfield_inputs_{m}.npz") for m in MODELS]


def load(m):
    d = np.load(paths.data(f"meanfield_inputs_{m}.npz"))
    sub, prod = d["sub_pmf"], d["zipf_prod_pmf"]
    f_sup = float(d["f_supplied"])
    r = dict(m=m, k=int(d["k"]), alpha=float(d["zipf_alpha"]), alpha_se=float(d["zipf_alpha_se"]),
             n=int(d["zipf_n"]), p0=float(d["zipf_p0"]), f_supplied=f_sup)
    r["f_styles"] = list(zip([0.05, 0.10, round(f_sup, 3)], F_LS))
    r["curves"] = {f: (mean_field_curve(PHIS, f, sub, prod)[0],
                       mean_field_curve(PHIS, f, SYNTHETIC_SUB_PMF, prod)[0])
                   for f, _ in r["f_styles"]}
    G_R, G_M = pgf(sub), pgf(prod)
    r["S_pd"] = np.array([[mean_field(p, f, G_R, G_M)[0] for p in PHI_GRID] for f in F_GRID])
    return r


def report(r):
    lines = [f"{r['m']}: alpha = {r['alpha']:.2f} +/- {r['alpha_se']:.2f} (SE), n = {r['n']}, "
             f"p0 = {r['p0']:.3f}, k = {r['k']}, f_supplied = {r['f_supplied']:.3f}",
             "      f   S(phi=1)   S^k(phi=1)   S_syn(phi=1)   S_syn^k(phi=1)"]
    for f, (S, S_syn) in r["curves"].items():
        lines.append(f"  {f:5.3f}   {S[-1]:8.3f}   {S[-1] ** r['k']:10.3g}   {S_syn[-1]:12.3f}"
                     f"   {S_syn[-1] ** r['k']:14.3g}")
    return "\n".join(lines)


# ---------------------------------------------------------------- legends
def pmf_handles():
    return [Line2D([], [], color=MF, label="model substrate pmf"),
            Line2D([], [], color=SYN, label="synthetic substrate pmf")]


def f_handles():
    labels = ["$f$ = 0.05", "$f$ = 0.10", r"Glucose Min. Medium ($f_{\rm supplied}$)"]
    return [Line2D([], [], color="0.25", ls=ls, label=lab) for ls, lab in zip(F_LS, labels)]


def _legend(a, handles, legend, loc):
    if legend == "below":
        style.legend_below(a, handles=handles)
    elif legend:
        a.legend(handles=handles, loc=loc)


def _note(a, text, **kw):
    a.text(0.04, 0.96, text, transform=a.transAxes, ha="left", va="top", fontsize="small", **kw)


# ---------------------------------------------------------------- panels
def panel_S(a, r, legend=True):
    for f, ls in r["f_styles"]:
        S, S_syn = r["curves"][f]
        a.plot(PHIS, S_syn, color=SYN, ls=ls)
        a.plot(PHIS, S, color=MF, ls=ls)
    a.set(xlim=(0, 1), ylim=(0, 1.02), xlabel=style.LABEL["phi"], ylabel=style.LABEL["S"])
    _note(a, rf"$\alpha$ = {r['alpha']:.2f} $\pm$ {r['alpha_se']:.2f}" "\n"
             rf"$n$ = {r['n']}, $p_0$ = {r['p0']:.3f}")
    _legend(a, pmf_handles(), legend, "center left")


def panel_viability(a, r, legend=True):
    for f, ls in r["f_styles"]:
        S, S_syn = r["curves"][f]
        a.plot(PHIS, S_syn ** r["k"], color=SYN, ls=ls)
        a.plot(PHIS, S ** r["k"], color=MF, ls=ls)
    a.set_yscale("symlog", linthresh=1e-5)   # B2d: S^k is tiny for k = 61
    a.set(xlim=(0, 1), ylim=(0, 1.5), xlabel=style.LABEL["phi"], ylabel=r"$P_{\rm grow} \approx S^k$")
    _note(a, rf"$k$ = {r['k']}")
    _legend(a, f_handles(), legend, "lower right")


def panel_map(a, r, legend=True):
    im = a.pcolormesh(PHI_GRID, F_GRID, r["S_pd"], shading="auto", cmap=style.SEQ_CMAP,
                      vmin=0, vmax=1, rasterized=True)
    a.axhline(r["f_supplied"], color="w", ls="--", lw=0.8)
    near_top = r["f_supplied"] > 0.9 * F_GRID[-1]   # core: f_supplied = 0.30 = top edge
    a.text(0.03, r["f_supplied"] - (0.006 if near_top else -0.003), "glc. min. medium",
           transform=a.get_yaxis_transform(), ha="left", va="top" if near_top else "bottom",
           color="w", fontsize="small")
    a.set(xlabel=style.LABEL["phi"], ylabel=style.LABEL["f"])
    return im


def plot(axes, models=MODELS, legend="below"):
    """Rows = models into a (len(models), 3) axes array. Returns (data, last mesh).

    legend="below": legends under columns (a), (b) on the bottom row only.
    legend=True: a legend inside each line panel.
    """
    rs, last = [], len(models) - 1
    for row, m in enumerate(models):
        r = load(m)
        rs.append(r)
        lg = legend if (legend is True or row == last) else False
        panel_S(axes[row, 0], r, lg)
        panel_viability(axes[row, 1], r, lg)
        im = panel_map(axes[row, 2], r)
    return rs, im


def make(target="paper"):
    style.use(target)
    fig, axes = plt.subplots(2, 3, figsize=style.size("paper_full", aspect=0.66),
                             layout="constrained")
    rs, im = plot(axes)
    for r in rs:
        print(report(r))
    style.panel_labels(axes.flat, x=-0.24)
    for row, m in enumerate(MODELS):
        axes[row, 0].text(-0.06, 1.02, style.MODEL_LABEL[m], transform=axes[row, 0].transAxes,
                          ha="left", va="bottom")
    fig.colorbar(im, ax=axes[:, 2], label=style.LABEL["S"], aspect=40)
    return fig


def summary():
    """Zipf fit and S, S^k at phi = 1 for each f, per model."""
    out = {}
    for m in MODELS:
        r, s = load(m), style.MODEL_SLUG[m]
        out.update({f"{s}.{k}": r[k] for k in ("alpha", "alpha_se", "n", "p0", "k", "f_supplied")})
        for f, (S, S_syn) in r["curves"].items():
            out[f"{s}.f{f:g}.S_at_1"], out[f"{s}.f{f:g}.Sk_at_1"] = float(S[-1]), float(S[-1] ** r["k"])
    return out


def main():
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for p in style.save_fig(fig, "fig02_meanfield_fitted", "paper", inputs=inputs()):
        print("wrote", p)


if __name__ == "__main__":
    main()
