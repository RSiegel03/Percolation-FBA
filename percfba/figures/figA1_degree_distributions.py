"""Fig. A1 (appendix): degree distributions with power-law tail fits.

Ported from notebook cell B2b (iML nb cell 12, ECcore nb); was
archive:results/degree_distributions_{textbook,iML1515}.png. Empirical CCDF P(K >= k) of
four degree sets, plus the discrete power-law fit to the tail k >= k_min
(k_min picked by powerlaw's minimum-KS rule), drawn from k_min and scaled by the
tail fraction so it sits on the data (as B2b).

User decision: power-law fits only. The lognormal curves are dropped (the
iML fits did not converge, mu ~ -993, and PL vs LN is not significant except for
the core reaction degree); the LR numbers are printed for the caption.

Reads only meanfield_inputs_<model>.npz (scripts/compute_meanfield_inputs.py).

Rows: E. coli core, iML1515. Columns (deg_0..deg_3):
  metabolite degree (all), metabolite degree (no currency),
  producers per metabolite (K >= 1), reaction degree
"""
from __future__ import annotations


import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter, ScalarFormatter

from percfba import style, paths  # noqa: E402

MODELS = ["textbook", "iML1515"]
XLABEL = ["metabolite degree $k$", "non-currency degree $k$",
          "producers per metabolite $K$", "reaction degree $k$"]
FIT = "C0"          # fitted distribution (no FBA in this figure)
DATA = dict(color="black", marker="o", ls="none", ms=2.2, mew=0)


def inputs():
    return [paths.data(f"meanfield_inputs_{m}.npz") for m in MODELS]


def load(m):
    d = np.load(paths.data(f"meanfield_inputs_{m}.npz"))
    cols = list(d["fit_cols"])
    tail = d["deg_fits"][:, 0, :]          # [distribution, column], mode 0 = tail (KS xmin)
    sets = []
    for i in range(len(d["deg_names"])):
        data = d[f"deg_{i}"]
        row = dict(zip(cols, tail[i]))
        xmin, kmax = int(row["xmin"]), int(data.max())
        pl = d[f"pl_ccdf_{i}"]
        assert len(pl) == kmax - xmin + 1 and int(row["k_max"]) == kmax
        k_emp = np.unique(data)
        sets.append(dict(name=str(d["deg_names"][i]), data=data, row=row, xmin=xmin,
                         k_emp=k_emp, c_emp=np.array([(data >= x).mean() for x in k_emp]),
                         k_fit=np.arange(xmin, kmax + 1),
                         c_fit=(data >= xmin).mean() * pl))
    return dict(m=m, sets=sets)


def report(r):
    lines = [f"{r['m']}:",
             f"  {'distribution':32s} {'n':>5} {'k_min':>5} {'n_tail':>6} {'k_max':>5} "
             f"{'alpha':>6} {'+/-':>5}   {'R(PL/LN)':>8} {'p':>7}   {'R(PL/exp)':>9} {'p':>7}"]
    for s in r["sets"]:
        w = s["row"]
        lines.append(f"  {s['name']:32s} {int(w['n']):5d} {int(w['xmin']):5d} {int(w['n_tail']):6d} "
                     f"{int(w['k_max']):5d} {w['alpha']:6.2f} {w['alpha_se']:5.2f}   "
                     f"{w['R_PL_vs_LN']:8.2f} {w['p_PL_vs_LN']:7.2g}   "
                     f"{w['R_PL_vs_exp']:9.2f} {w['p_PL_vs_exp']:7.2g}")
    return "\n".join(lines)


def handles():
    return [Line2D([], [], **DATA, label="data"),
            Line2D([], [], color=FIT, label=r"power-law fit, $k \geq k_{\min}$"),
            Line2D([], [], color="0.5", ls=":", lw=0.8, label=r"$k_{\min}$")]


# ---------------------------------------------------------------- panels
def panel_ccdf(a, s, legend=False):
    a.loglog(s["k_emp"], s["c_emp"], **DATA)
    a.loglog(s["k_fit"], s["c_fit"], color=FIT)
    a.axvline(s["xmin"], color="0.5", ls=":", lw=0.8)
    w = s["row"]
    a.text(0.04, 0.04, rf"$\alpha$ = {w['alpha']:.2f} $\pm$ {w['alpha_se']:.2f}" "\n"
                       rf"$k_{{\min}}$ = {s['xmin']}",
           transform=a.transAxes, ha="left", va="bottom", fontsize="small",
           bbox=dict(fc="w", ec="none", pad=0.5, alpha=0.85))
    if legend is True:
        a.legend(handles=handles(), loc="upper right")


def plot(axes, models=MODELS, legend="below"):
    rs = []
    for row, m in enumerate(models):
        r = load(m)
        rs.append(r)
        for col, s in enumerate(r["sets"]):
            a = axes[row, col]
            panel_ccdf(a, s, legend if legend is True else False)
            a.set_xlabel(XLABEL[col])
            if col == 3:   # reaction degree spans < 1 decade: plain integer ticks
                a.set_xticks([2, 4, 8] + ([12] if s["data"].max() >= 12 else []))
                a.xaxis.set_major_formatter(ScalarFormatter())
                a.xaxis.set_minor_formatter(NullFormatter())
            if col == 0:
                a.set_ylabel(r"$P(K \geq k)$")
    if legend == "below":
        axes[-1, 0].figure.legend(handles=handles(), loc="outside lower center", ncol=3,
                                  frameon=False)
    return rs


def make(target="paper"):
    style.use(target)
    fig, axes = plt.subplots(2, 4, figsize=style.size("paper_full", aspect=0.52),
                             layout="constrained")
    rs = plot(axes)
    for r in rs:
        print(report(r))
    style.panel_labels(axes.flat, x=-0.30)
    for row, m in enumerate(MODELS):
        axes[row, 0].text(-0.08, 1.02, style.MODEL_LABEL[m], transform=axes[row, 0].transAxes,
                          ha="left", va="bottom")
    return fig


def summary():
    """Tail power-law fit and likelihood-ratio tests per degree distribution, per model."""
    out = {}
    for m in MODELS:
        s = style.MODEL_SLUG[m]
        for i, d in enumerate(load(m)["sets"]):
            w = d["row"]
            out.update({f"{s}.d{i}.{k}": float(w[k]) for k in
                        ("alpha", "alpha_se", "xmin", "k_max", "n_tail", "R_PL_vs_LN", "p_PL_vs_LN",
                         "R_PL_vs_exp", "p_PL_vs_exp")})
    return out


def main():
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for p in style.save_fig(fig, "figA1_degree_distributions", "paper", inputs=inputs()):
        print("wrote", p)


if __name__ == "__main__":
    main()
