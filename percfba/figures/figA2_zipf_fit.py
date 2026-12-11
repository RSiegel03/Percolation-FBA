"""Fig. A2 (appendix): Zipf fit of the producers-per-metabolite distribution.

Ported from notebook cell B2c (iML nb cell 15, ECcore nb); was
archive:results/zipf_fit_{textbook,iML1515}.png. Producer pmf model (A3's Zipf plus a
spike at K = 0):
  P(K=0) = p0,  P(K=j) = (1 - p0) j^-alpha / H(n, alpha),  j = 1..n
with p0 = fraction of metabolites with no internal producer, n = max K and the
alpha MLE (fit and SE come from the cache, made by percfba.meanfield.fit_zipf).

Reads only meanfield_inputs_<model>.npz (scripts/compute_meanfield_inputs.py).
No cobra and no FBA: the mean-field S(phi) curves are computed here (a few seconds).

Rows: E. coli core, iML1515. Columns:
  (a) empirical P(K) for K >= 1 and the fitted pmf (log-log)
  (b) mean-field S(phi) at f = f_supplied (complete medium) with the model's
      substrate pmf and three producer pmfs: empirical, Zipf fit, Zipf fit with p0 = 0
"""
from __future__ import annotations


import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from percfba import style, paths  # noqa: E402
from percfba.meanfield import mean_field_curve, pmf_from_degrees, zipf_prod_pmf  # noqa: E402

MODELS = ["textbook", "iML1515"]
PHIS = np.linspace(0, 1, 401)
FIT = "C0"          # fitted distribution, as in figA1
NOP0 = "C1"         # fit with p0 = 0 (A3's assumption)
DATA = dict(color="black", marker="o", ls="none", ms=2.5, mew=0)


def inputs():
    return [paths.data(f"meanfield_inputs_{m}.npz") for m in MODELS]


def mean_of(p):
    return float(np.dot(np.arange(len(p)), p))


def load(m):
    d = np.load(paths.data(f"meanfield_inputs_{m}.npz"))
    alpha, n, p0 = float(d["zipf_alpha"]), int(d["zipf_n"]), float(d["zipf_p0"])
    emp = pmf_from_degrees(d["prod_all"])
    fit = d["zipf_prod_pmf"]
    assert np.allclose(emp, d["prod_pmf"]) and np.allclose(fit, zipf_prod_pmf(alpha, n, p0))
    sub, f_sup = d["sub_pmf"], float(d["f_supplied"])
    L = max(len(emp), len(fit))
    pad = lambda p: np.pad(p, (0, L - len(p)))
    r = dict(m=m, alpha=alpha, alpha_se=float(d["zipf_alpha_se"]), n=n, p0=p0, f_supplied=f_sup,
             emp=emp, fit=fit, sens=d["zipf_sens"],
             ks_D=float(np.abs(np.cumsum(pad(emp)) - np.cumsum(pad(fit))).max()))
    r["S_emp"] = mean_field_curve(PHIS, f_sup, sub, emp)[0]
    r["S_fit"] = mean_field_curve(PHIS, f_sup, sub, fit)[0]
    r["S_nop0"] = mean_field_curve(PHIS, f_sup, sub, zipf_prod_pmf(alpha, n, 0.0))[0]
    return r


def report(r):
    lines = [f"{r['m']}: p0 = {r['p0']:.3f}, n = {r['n']}, alpha = {r['alpha']:.3f} +/- {r['alpha_se']:.3f}; "
             f"mean K data {mean_of(r['emp']):.2f}, fit {mean_of(r['fit']):.2f}; KS D = {r['ks_D']:.3f}",
             f"  f_supplied = {r['f_supplied']:.3f}: max|S_fit - S_emp| = {np.abs(r['S_fit'] - r['S_emp']).max():.3f}, "
             f"max|S_nop0 - S_emp| = {np.abs(r['S_nop0'] - r['S_emp']).max():.3f}; "
             f"S(1) emp/fit/nop0 = {r['S_emp'][-1]:.3f}/{r['S_fit'][-1]:.3f}/{r['S_nop0'][-1]:.3f}",
             "  n-sensitivity:  n   alpha    se  dropped"]
    for n, a, se, dr in r["sens"]:
        lines.append(f"              {int(n):5d}  {a:6.3f} {se:5.3f}  {int(dr):5d}")
    return "\n".join(lines)


# ---------------------------------------------------------------- legends
def pmf_handles():
    return [Line2D([], [], **DATA, label="data"),
            Line2D([], [], color=FIT, label="Zipf fit")]


def S_handles():
    return [Line2D([], [], color="black", label="empirical pmf"),
            Line2D([], [], color=FIT, ls="--", label=r"Zipf fit with $p_0$"),
            Line2D([], [], color=NOP0, ls=":", label=r"Zipf fit, $p_0 = 0$")]


def _legend(a, handles, legend, loc):
    if legend == "below":
        style.legend_below(a, handles=handles, ncol=len(handles))
    elif legend:
        a.legend(handles=handles, loc=loc)


# ---------------------------------------------------------------- panels
def panel_pmf(a, r, legend=True):
    k = np.flatnonzero(r["emp"])
    k = k[k > 0]                                      # log axes: K = 0 is p0, given in the note
    a.loglog(k, r["emp"][k], **DATA)
    a.loglog(np.arange(1, r["n"] + 1), r["fit"][1:], color=FIT)
    a.set(xlabel="producers per metabolite $K$", ylabel="$P(K)$")
    a.text(0.96, 0.96, rf"$\alpha$ = {r['alpha']:.2f} $\pm$ {r['alpha_se']:.2f}" "\n"
                       rf"$n$ = {r['n']}, $p_0$ = {r['p0']:.3f}",
           transform=a.transAxes, ha="right", va="top", fontsize="small")
    _legend(a, pmf_handles(), legend, "lower left")


def panel_S(a, r, legend=True):
    a.plot(PHIS, r["S_emp"], color="black")
    a.plot(PHIS, r["S_fit"], color=FIT, ls="--")
    a.plot(PHIS, r["S_nop0"], color=NOP0, ls=":")
    a.set(xlim=(0, 1), xlabel=style.LABEL["phi"], ylabel=style.LABEL["S"])
    a.text(0.04, 0.96, rf"$f_{{\rm supplied}}$ = {r['f_supplied']:.3f}", transform=a.transAxes,
           ha="left", va="top", fontsize="small")
    _legend(a, S_handles(), legend, "lower right")


def plot(axes, models=MODELS, legend="below"):
    """Rows = models into a (len(models), 2) axes array."""
    rs, last = [], len(models) - 1
    for row, m in enumerate(models):
        r = load(m)
        rs.append(r)
        lg = legend if (legend is True or row == last) else False
        panel_pmf(axes[row, 0], r, lg)
        panel_S(axes[row, 1], r, lg)
    return rs


def make(target="paper"):
    style.use(target)
    fig, axes = plt.subplots(2, 2, figsize=style.size("paper_full", aspect=0.62),
                             layout="constrained")
    rs = plot(axes)
    for r in rs:
        print(report(r))
    style.panel_labels(axes.flat, x=-0.14)
    for row, m in enumerate(MODELS):
        axes[row, 0].text(-0.04, 1.02, style.MODEL_LABEL[m], transform=axes[row, 0].transAxes,
                          ha="left", va="bottom")
    return fig


def summary():
    """Zipf producer fit, its KS distance and the S(phi) errors it causes, per model."""
    out = {}
    for m in MODELS:
        r, s = load(m), style.MODEL_SLUG[m]
        out.update({f"{s}.alpha": r["alpha"], f"{s}.alpha_se": r["alpha_se"], f"{s}.n": r["n"],
                    f"{s}.p0": r["p0"], f"{s}.mean_K_data": mean_of(r["emp"]),
                    f"{s}.mean_K_fit": mean_of(r["fit"]), f"{s}.ks_D": r["ks_D"],
                    f"{s}.S_err_fit": float(np.abs(r["S_fit"] - r["S_emp"]).max()),
                    f"{s}.S_err_nop0": float(np.abs(r["S_nop0"] - r["S_emp"]).max())})
    return out


def main():
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for p in style.save_fig(fig, "figA2_zipf_fit", "paper", inputs=inputs()):
        print("wrote", p)


if __name__ == "__main__":
    main()
