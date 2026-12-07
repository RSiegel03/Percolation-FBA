"""Fig. 3 (fig:complexity): complexity sweep, both models.

Ported from notebook cell B6b (was results/complexity_both.png). Reads only the
cached B4/B5 outputs; no FBA is run here.

Rows: E. coli core, iML1515. Columns:
  (a) P_grow with 95% Wilson band, null phi^E, mean-field S^k
  (b) per-replicate thresholds phi*_i vs the Beta(E, 1) null density
  (c) mean-field S and FBA susceptibility chi = P(1 - P)
  (d) R = P_grow / phi^E and conditional growth rate mu-bar
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba import style, paths  # noqa: E402

MODELS = ["textbook", "iML1515"]
K_PRECURSORS = {"textbook": 12, "iML1515": 61}  # non-currency biomass precursors k (B2 output)
XLIM = {"textbook": (0.0, 1.0), "iML1515": (0.95, 1.0)}  # zoom the genome-scale model
HIST_BINS = {"textbook": 31, "iML1515": 21}


def inputs():
    files = [paths.data(f"complexity_{m}.npz") for m in MODELS]
    for m in MODELS:
        try:
            files.append(paths.data(f"mu_{m}.npz"))
        except FileNotFoundError:
            pass
    return files


def wilson(p, n, z=1.96):
    p = np.asarray(p, float)
    c = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    return c - h, c + h


def p_grow(nstar, n_total, grid):
    keep = np.floor(np.asarray(grid) * n_total + 1e-9)
    return (keep[None, :] >= np.asarray(nstar)[:, None]).mean(axis=0)


def load(m):
    """Everything the panels need for model m, computed from the cached sweep."""
    d = np.load(paths.data(f"complexity_{m}.npz"))
    N, E, k = int(d["N"]), int(d["E"]), K_PRECURSORS[m]
    nstar = d["nstar_fba"]
    x0, x1 = XLIM[m]
    phis = np.linspace(x0, x1, 501)  # fine grid: P_grow is exact from the thresholds
    P = p_grow(nstar, N, phis)
    r = dict(m=m, N=N, E=E, k=k, n_reps=len(nstar), phi_star=nstar / N, xlim=(x0, x1),
             phis=phis, P=P, ci=wilson(P, len(nstar)),
             S=np.interp(phis, d["phis"], d["S_mf"]))
    # null: phi* is the position of the last essential reaction in a random order -> Beta(E, 1)
    r["null_mean"] = E / (E + 1)
    r["null_sd"] = np.sqrt(E / ((E + 1) ** 2 * (E + 2)))
    r["ks_p"] = stats.kstest(r["phi_star"], "beta", args=(E, 1)).pvalue
    try:
        dm = np.load(paths.data(f"mu_{m}.npz"))
        sel = (dm["phis_mu"] >= x0) & (dm["phis_mu"] <= x1)
        r["mu"] = (dm["phis_mu"][sel], dm["mu_bar"][sel])
    except FileNotFoundError:
        r["mu"] = None
    return r


def summary(r):
    return (f"{r['m']}: {r['n_reps']} reps, phi* = {r['phi_star'].mean():.4f} +/- "
            f"{r['phi_star'].std(ddof=1):.4f} (SD); null Beta(E={r['E']},1) = "
            f"{r['null_mean']:.4f} +/- {r['null_sd']:.4f}; KS p = {r['ks_p']:.3g}")


# ---------------------------------------------------------------- panels
# legend: True = inside the panel at `loc`, "below" = under the axes (paper layout), False = none
def _legend(a, legend, loc):
    if legend == "below":
        style.legend_below(a)
    elif legend:
        a.legend(loc=loc)


def _note(a, text):
    """Per-model numbers (E, k, KS p) as small text in the free top-left corner."""
    a.text(0.04, 0.96, text, transform=a.transAxes, ha="left", va="top",
           fontsize="small")


def panel_pgrow(a, r, legend=True):
    lo, hi = r["ci"]
    a.fill_between(r["phis"], lo, hi, color=style.C["fba"], alpha=style.C["ci_alpha"], lw=0,
                   label="95% CI")
    a.plot(r["phis"], r["P"], color=style.C["fba"], label="FBA")
    a.plot(r["phis"], r["phis"] ** r["E"], **style.C["null"], label=r"null $\phi^E$")
    a.plot(r["phis"], r["S"] ** r["k"], **style.C["meanfield"], label=r"mean-field $S^k$")
    a.set(xlim=r["xlim"], ylim=(-0.02, 1.02), xlabel=style.LABEL["phi"], ylabel=style.LABEL["pgrow"])
    _note(a, rf"$E$={r['E']}, $k$={r['k']}")
    _legend(a, legend, "center left")


def panel_thresholds(a, r, legend=True):
    x0, x1 = r["xlim"]
    bins = np.linspace(x0, x1, HIST_BINS[r["m"]])
    a.hist(r["phi_star"], bins, density=True, color=style.C["fba"], alpha=.6,
           label=r"FBA $\phi^*_i$")
    a.plot(r["phis"], stats.beta.pdf(r["phis"], r["E"], 1), **style.C["null"],
           label=r"null Beta($E$,1)")
    a.axvline(r["phi_star"].mean(), color=style.C["fba"], lw=0.8)
    a.set(xlim=r["xlim"], xlabel=style.LABEL["phistar"], ylabel=style.LABEL["density"])
    _note(a, rf"KS $p$={r['ks_p']:.2g}")
    _legend(a, legend, "center left")


def panel_order_param(a, r, legend=True):
    a.plot(r["phis"], r["S"], **style.C["meanfield_S"], label=r"mean-field $S$")
    a.plot(r["phis"], r["P"] * (1 - r["P"]), color=style.C["fba"], label=r"FBA $\chi = P(1-P)$")
    a.set(xlim=r["xlim"], ylim=(-0.02, 1.02), xlabel=style.LABEL["phi"])
    _legend(a, legend, "center right" if r["m"] == "iML1515" else "upper left")


def panel_ratio(a, r, legend=True):
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.where(r["P"] > 0, r["P"] / r["phis"] ** r["E"], np.nan)
    a.semilogy(r["phis"], R, color=style.C["fba"], label=r"$R = P_{\rm grow}/\phi^E$")
    a.axhline(1, color="k", lw=.6)
    if r["mu"] is not None:
        a.semilogy(*r["mu"], "o-", color=style.C["mu"], ms=2, label=r"$\bar\mu(\phi)$ (viable only)")
    a.set(xlim=r["xlim"], ylim=(1e-2, 1e1), xlabel=style.LABEL["phi"])
    _legend(a, legend, "lower right")


PANELS = [panel_pgrow, panel_thresholds, panel_order_param, panel_ratio]


def plot(axes, models=MODELS, panels=PANELS, legend="below"):
    """Draw rows = models, cols = panels into a 2-D array of axes. Returns the loaded data.

    legend="below": one legend under each column (bottom row's handles; the rows
    share line meanings). legend=True: a legend inside every panel (slides).
    """
    rs = []
    last = len(models) - 1
    for row, m in enumerate(models):
        r = load(m)
        rs.append(r)
        for col, fn in enumerate(panels):
            fn(axes[row, col], r, legend=legend if (legend is True or row == last) else False)
    return rs


def make(target="paper"):
    style.use(target)
    fig, axes = plt.subplots(2, 4, figsize=style.size("paper_full", aspect=0.66),
                             layout="constrained")
    rs = plot(axes)
    for r in rs:
        print(summary(r))
    style.panel_labels(axes.flat, x=-0.30)
    # model name as a row header next to the first panel letter
    for row, m in enumerate(MODELS):
        axes[row, 0].text(-0.08, 1.02, style.MODEL_LABEL[m], transform=axes[row, 0].transAxes,
                          ha="left", va="bottom")
    return fig


if __name__ == "__main__":
    fig = make("paper")
    for p in style.save_fig(fig, "fig03_complexity", "paper", inputs=inputs()):
        print("wrote", p)
