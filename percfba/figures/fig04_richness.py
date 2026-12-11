"""Fig. 4 (fig:richness): richness sweep on the complete network, both models.

Ported from notebook cell B7 "# Richness sweep (complete network)" (iML nb idx 32,
ECcore nb idx 33; was archive:results/richness_ec_core.png and archive:results/richness_iML1515.png).
Reads only the cached B7 outputs; no FBA is run here.

One panel per model: P_grow(f) with 95% Wilson band, null f^{E_m}, mean-field S^k
(mean-field evaluated at phi = 1 with supplied fraction f * f_supplied, as in B7).
"""
from __future__ import annotations


import numpy as np
import matplotlib.pyplot as plt

from percfba import style, paths  # noqa: E402
from percfba.meanfield import K_PRECURSORS, critical_richness  # noqa: E402
from percfba.sweeps import wilson, p_grow  # noqa: E402

MODELS = ["textbook", "iML1515"]
NPZ = {"textbook": "richness_textbook.npz", "iML1515": "richness_iML1515.npz"}


def inputs():
    return [paths.data(NPZ[m]) for m in MODELS]


def load(m):
    """Everything the panel needs for model m, computed from the cached sweep."""
    d = np.load(paths.data(NPZ[m]))
    M, E_m, k = int(d["M"]), int(d["E_m"]), K_PRECURSORS[m]
    nstar = d["nstar_f"]
    fs = np.linspace(0, 1, 1001)  # fine grid: P_grow is exact from the thresholds
    P = p_grow(nstar, M, fs)
    S = d["S_mf_f"]
    return dict(m=m, M=M, E_m=E_m, k=k, n_reps=len(nstar), f_star=nstar / M,
                fs=fs, P=P, ci=wilson(P, len(nstar)),
                S=np.interp(fs, d["fs"], S),
                f_c_mf=critical_richness(d["fs"], S))


def report(r):
    return (f"{r['m']}: {r['n_reps']} reps, M = {r['M']} nutrients, E_m = {r['E_m']}, "
            f"k = {r['k']}; f* = {r['f_star'].mean():.3f} +/- {r['f_star'].std(ddof=1):.3f} (SD); "
            f"null mean E_m/(E_m+1) = {r['E_m'] / (r['E_m'] + 1):.3f}; "
            "mean-field f_c (steepest S) = "
            + ("none" if r["f_c_mf"] is None else f"{r['f_c_mf']:.3f}")
            + f"; S(f) range {r['S'].min():.3f}-{r['S'].max():.3f}")


# ---------------------------------------------------------------- panel
def panel_pgrow(a, r, legend=True):
    """legend: True = inside the panel, False = none (paper uses a figure legend)."""
    lo, hi = r["ci"]
    a.fill_between(r["fs"], lo, hi, color=style.C["fba"], alpha=style.C["ci_alpha"], lw=0,
                   label="95% CI")
    a.plot(r["fs"], r["P"], color=style.C["fba"], label="FBA")
    a.plot(r["fs"], r["fs"] ** r["E_m"], **style.C["null"], label=r"null $f^{E_m}$")
    a.plot(r["fs"], r["S"] ** r["k"], **style.C["meanfield"], label=r"mean-field $S^k$")
    a.set(xlim=(0, 1), ylim=(-0.02, 1.02), xlabel=style.LABEL["f"])
    a.text(0.04, 0.96, rf"$M$={r['M']}, $E_m$={r['E_m']}, $k$={r['k']}",
           transform=a.transAxes, ha="left", va="top", fontsize="small")
    if legend:
        a.legend(loc="center left")


def plot(axes, models=MODELS, legend=False):
    rs = []
    for a, m in zip(axes, models):
        r = load(m)
        rs.append(r)
        panel_pgrow(a, r, legend=legend)
    axes[0].set_ylabel(style.LABEL["pgrow"])
    return rs


def make(target="paper"):
    style.use(target)
    fig, axes = plt.subplots(1, 2, figsize=style.size("paper_full", aspect=0.36),
                             sharey=True, layout="constrained")
    rs = plot(axes)
    for r in rs:
        print(report(r))
    style.panel_labels(axes, x=-0.12)
    for a, m in zip(axes, MODELS):
        # model name as a header next to the panel letter
        a.text(0.07, 1.02, style.MODEL_LABEL[m], transform=a.transAxes, ha="left", va="bottom")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="outside lower center", ncol=len(h), frameon=False)
    return fig


def summary():
    """FBA f*, null E_m/(E_m+1), KS p vs Beta(E_m, 1), mean-field f_c and S(f) range, per model."""
    from scipy import stats
    out = {}
    for m in MODELS:
        r, s = load(m), style.MODEL_SLUG[m]
        fs = r["f_star"]
        out.update({f"{s}.M": r["M"], f"{s}.E_m": r["E_m"], f"{s}.n_reps": r["n_reps"],
                    f"{s}.f_star_mean": float(fs.mean()), f"{s}.f_star_sd": float(fs.std(ddof=1)),
                    f"{s}.null_mean": r["E_m"] / (r["E_m"] + 1),
                    f"{s}.ks_p": float(stats.kstest(fs, "beta", args=(r["E_m"], 1)).pvalue),
                    f"{s}.f_c_mf": r["f_c_mf"],
                    f"{s}.S_min": float(r["S"].min()), f"{s}.S_max": float(r["S"].max())})
    return out


def main():
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for p in style.save_fig(fig, "fig04_richness", "paper", inputs=inputs()):
        print("wrote", p)


if __name__ == "__main__":
    main()
