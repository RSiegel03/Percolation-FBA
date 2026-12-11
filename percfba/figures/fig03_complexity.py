"""Fig. 3 (fig:complexity): complexity sweep, both models.

Ported from notebook cell B6b (was archive:results/complexity_both.png). Reads only the
cached B4 outputs; no FBA is run here.

Rows: E. coli core, iML1515. Columns:
  (a) P_grow with 95% Wilson band, null phi^E, mean-field S^k
  (b) per-replicate thresholds phi*_i vs the Beta(E, 1) null density
  (c) susceptibilities of the FBA and null outcomes, chi = P (1 - P), i.e. the variance of a
      0/1 growth outcome with success probability P_grow or phi^E. No susceptibility is
      computed from the mean-field S or S^k; the mean-field threshold is meanfield.phi_c
      (steepest point of S on the cached sweep grid).
  (d) R = P_grow / phi^E
The conditional growth rate mu-bar is in figA3_growth_rate.py.
"""
from __future__ import annotations


import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

from percfba import style, paths  # noqa: E402
from percfba.meanfield import K_PRECURSORS, critical_complexity  # noqa: E402
from percfba.sweeps import wilson, p_grow  # noqa: E402

MODELS = ["textbook", "iML1515"]
XLIM = {"textbook": (0.0, 1.0), "iML1515": (0.95, 1.0)}  # zoom the genome-scale model
HIST_BINS = {"textbook": 31, "iML1515": 21}


def inputs():
    return [paths.data(f"complexity_{m}.npz") for m in MODELS]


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
             S=np.interp(phis, d["phis"], d["S_mf"]),
             phi_c_mf=critical_complexity(d["phis"], d["S_mf"]))
    # null: phi* is the position of the last essential reaction in a random order -> Beta(E, 1)
    r["null_mean"] = E / (E + 1)
    r["null_sd"] = np.sqrt(E / ((E + 1) ** 2 * (E + 2)))
    r["ks_p"] = stats.kstest(r["phi_star"], "beta", args=(E, 1)).pvalue
    return r


def report(r):
    return (f"{r['m']}: {r['n_reps']} reps, \n\tphi* = {r['phi_star'].mean():.4f} +/- "
            f"{r['phi_star'].std(ddof=1):.4f} (SD) \n\tnull Beta(E={r['E']},1) = "
            f"{r['null_mean']:.4f} +/- {r['null_sd']:.4f}; KS p = {r['ks_p']:.3g}\n\t"
            "chi peak: \n\t\tFBA phi = {:.4f}, \n\t\tnull phi = {:.4f}".format(*_chi(r)[-2:])
            + "\n\tmean-field phi_c (steepest S) = " + _fmt(r["phi_c_mf"])
            + "; Delta = phi* - phi_c = "
            + _fmt(None if r["phi_c_mf"] is None else r["phi_star"].mean() - r["phi_c_mf"]))


def _fmt(x):
    return "none" if x is None else f"{x:.3f}"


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


def _chi(r):
    """FBA and null susceptibilities and their peak positions on the panel grid."""
    phi_e = r["phis"] ** r["E"]
    chi_fba, chi_null = r["P"] * (1 - r["P"]), phi_e * (1 - phi_e)
    return chi_fba, chi_null, r["phis"][chi_fba.argmax()], r["phis"][chi_null.argmax()]


def panel_order_param(a, r, legend=True):
    chi_fba, chi_null, _, _ = _chi(r)
    a.plot(r["phis"], chi_null, **style.C["null"],    label=r"null: $\phi^E(1-\phi^E)$")
    a.plot(r["phis"], chi_fba, color=style.C["fba"],  label=r"FBA: $P(1-P)$")
    a.set(xlim=r["xlim"], ylim=(-0.005, 0.265), xlabel=style.LABEL["phi"],
          ylabel=r"susceptibility $\chi$")
    _legend(a, legend, "center right" if r["m"] == "iML1515" else "upper left")


def panel_ratio(a, r, legend=True):
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.where(r["P"] > 0, r["P"] / r["phis"] ** r["E"], 0)
    a.plot(r["phis"], R, color=style.C["fba"], label=r"$R = P_{\rm grow}/\phi^E$")
    a.axhline(1, color="k", lw=.6)
    a.set(xlim=r["xlim"], xlabel=style.LABEL["phi"])
    _legend(a, legend, "lower right")


PANELS = [panel_pgrow, panel_thresholds, panel_order_param, panel_ratio]


def plot(axes, models=MODELS, panels=PANELS, legend="below"):
    """Draw rows = models, cols = panels into a 2-D array of axes. Returns the loaded data.

    legend="below": one legend under each column (bottom row's handles; the rows
    share line meanings). legend=True: a legend inside every panel.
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
        print(report(r))
    style.panel_labels(axes.flat, x=-0.30)
    # model name as a row header next to the first panel letter
    for row, m in enumerate(MODELS):
        axes[row, 0].text(-0.08, 1.02, style.MODEL_LABEL[m], transform=axes[row, 0].transAxes,
                          ha="left", va="bottom")
    return fig


def summary():
    """FBA phi*, Beta(E, 1) null, KS p, mean-field phi_c and Delta, per model."""
    out = {}
    for m in MODELS:
        r, s = load(m), style.MODEL_SLUG[m]
        ps, N = r["phi_star"], r["N"]
        out.update({f"{s}.N": N, f"{s}.E": r["E"], f"{s}.k": r["k"], f"{s}.n_reps": r["n_reps"],
                    f"{s}.phi_star_mean": float(ps.mean()), f"{s}.phi_star_sd": float(ps.std(ddof=1)),
                    f"{s}.removed_mean": float(N * (1 - ps.mean())), f"{s}.removed_sd": float(N * ps.std(ddof=1)),
                    f"{s}.nstar_min": int(round(ps.min() * N)), f"{s}.nstar_max": int(round(ps.max() * N)),
                    f"{s}.null_mean": r["null_mean"], f"{s}.null_sd": float(r["null_sd"]),
                    f"{s}.ks_p": float(r["ks_p"]), f"{s}.phi_c_mf": r["phi_c_mf"],
                    f"{s}.delta": None if r["phi_c_mf"] is None else float(ps.mean() - r["phi_c_mf"]),
                    f"{s}.chi_peak_fba": float(_chi(r)[2])})
    return out


def main():
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for p in style.save_fig(fig, "fig03_complexity", "paper", inputs=inputs()):
        print("wrote", p)


if __name__ == "__main__":
    main()
