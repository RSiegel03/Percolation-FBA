"""Fig. 6 (fig:random): outcomes of 1,000 degree-preserving randomized networks.

Ported from Random_Network_Comparisons nb cell 6 / plot_failure_summary (cell 4)
(was archive:results/random_outcomes_1000.png). Reads only random_ensemble_1000.npz, which
scripts/extract_random_ensemble.py made from the lists saved in cell 6; no FBA here.

  (a) outcome of each randomized network, both models (stacked percent)
  (b) iML1515: biomass precursors that cannot be made, per randomized network,
      under strict Sv = 0 and with metabolite drains open ("paths only")
"""
from __future__ import annotations


import numpy as np
import matplotlib.pyplot as plt

from percfba import style, paths  # noqa: E402

MODELS = ["textbook", "iML1515"]
PREFIX = {"textbook": "core", "iML1515": "iml"}
CAT_LABEL = ["grows", r"fails only at $Sv = 0$ (waste buildup)", "fails: missing path"]
CAT_COLOR = [style.C["grow"], style.C["fail_sv"], style.C["fail_path"]]
CAT_TEXT = ["white", "black", "white"]
MISSING_STYLE = {   # neutral greys: red/orange/green mean outcome categories in (a)
    "paths": dict(color=style.C["fail_sv"], label=r"drains open (paths only)"),
    "sv0": dict(color=style.C["grow"], label=r"strict $Sv = 0$"),
}


def inputs():
    return [paths.data("random_ensemble_1000.npz")]


def load():
    d = np.load(paths.data("random_ensemble_1000.npz"))
    r = {"n": len(d["seeds"])}
    for m in MODELS:
        p = PREFIX[m]
        cat = d[f"{p}_cat"]
        r[m] = dict(cat=cat, frac=np.bincount(cat, minlength=3) / len(cat),
                    n_prec=int(d[f"{p}_n_prec"]),
                    sv0=d[f"{p}_missing_sv0"], paths=d[f"{p}_missing_paths"])
    return r


def report(r):
    lines = []
    for m in MODELS:
        x = r[m]
        counts = np.bincount(x["cat"], minlength=3)
        lines.append(f"{m}: n = {r['n']}, n_prec = {x['n_prec']}; "
                     + ", ".join(f"{c} {k} ({100 * k / r['n']:.1f}%)" for c, k in zip(CAT_LABEL, counts)))
        fail = x["cat"] > 0
        if fail.any():
            lines.append(f"  non-growing {fail.sum()}: mean missing strict {x['sv0'][fail].mean():.2f}, "
                         f"paths only {x['paths'][fail].mean():.2f} of {x['n_prec']}; "
                         f"paths exist in {100 * (x['cat'] < 2).mean():.1f}% of all runs")
    return "\n".join(lines)


# ---------------------------------------------------------------- panels
def _legend(a, legend, loc):
    if legend == "below":
        style.legend_below(a, pad=0.32)
    elif legend:
        a.legend(loc=loc)


def panel_outcomes(a, r, legend=True):
    x = np.arange(len(MODELS))
    bottom = np.zeros(len(MODELS))
    for c in range(3):
        v = 100 * np.array([r[m]["frac"][c] for m in MODELS])
        a.bar(x, v, 0.55, bottom=bottom, color=CAT_COLOR[c], edgecolor="white", lw=0.6,
              label=CAT_LABEL[c])
        for i, vi in enumerate(v):
            if vi >= 7:
                a.text(x[i], bottom[i] + vi / 2, f"{vi:.0f}%" if vi == 100 else f"{vi:.1f}%",
                       ha="center", va="center", color=CAT_TEXT[c], fontsize="small")
        bottom += v
    a.set_xticks(x, [f"{style.MODEL_LABEL[m]}\n(k={r[m]['n_prec']})"
                     for m in MODELS])
    a.set(xlim=(-0.6, len(MODELS) - 0.4), ylim=(0, 100),
          ylabel=f"randomized networks\n(%, $n$ = {r['n']:,})")
    _legend(a, legend, "upper left")


def panel_missing(a, r, m="iML1515", legend=True):
    x = r[m]
    ks = np.arange(0, max(int(x["sv0"].max()), 3) + 1)
    w = 0.4
    top = max((x[key] == k).sum() for key in ("paths", "sv0") for k in ks)
    for j, key in enumerate(["paths", "sv0"]):
        counts = np.array([(x[key] == k).sum() for k in ks])
        bars = a.bar(ks + (j - 0.5) * w, counts, w, edgecolor="white", lw=0.4, **MISSING_STYLE[key])
        for b, cnt in zip(bars, counts):
            if cnt > 0:
                a.text(b.get_x() + b.get_width() / 2, cnt + 0.01 * top, str(cnt), ha="center", va="bottom",
                       fontsize=5.5, color=MISSING_STYLE[key]["color"] if key == "sv0" else "0.45")
    a.set_xticks(ks)
    a.set(xlim=(ks[0] - 0.6, ks[-1] + 0.6), ylim=(0, 1.12 * top),
          xlabel=f"biomass precursors not producible (of {x['n_prec']})",
          ylabel="randomized networks")
    a.text(0.97, 0.96, style.MODEL_LABEL[m], transform=a.transAxes, ha="right", va="top")
    _legend(a, legend, "upper right")


def plot(axes, legend="below"):
    r = load()
    panel_outcomes(axes[0], r, legend=legend)
    panel_missing(axes[1], r, legend=legend)
    return r


def make(target="paper"):
    style.use(target)
    fig, axes = plt.subplots(1, 2, figsize=style.size("paper_full", aspect=0.40),
                             layout="constrained", width_ratios=[1, 1.35])
    r = plot(axes)
    print(report(r))
    style.panel_labels(axes, x=-0.18)
    return fig


def summary():
    """Outcome counts and missing-precursor means of the 1000-seed ensemble, per model."""
    r = load()
    out = {"n": r["n"]}
    for m in MODELS:
        x, s = r[m], style.MODEL_SLUG[m]
        counts = np.bincount(x["cat"], minlength=3)
        fail = x["cat"] > 0
        out.update({f"{s}.n_prec": x["n_prec"], f"{s}.n_grow": int(counts[0]),
                    f"{s}.n_fail_sv": int(counts[1]), f"{s}.n_fail_path": int(counts[2]),
                    f"{s}.pct_paths_exist": float(100 * (x["cat"] < 2).mean()),
                    f"{s}.missing_strict": float(x["sv0"][fail].mean()) if fail.any() else None,
                    f"{s}.missing_paths": float(x["paths"][fail].mean()) if fail.any() else None})
    return out


def main():
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for p in style.save_fig(fig, "fig06_random_outcomes", "paper", inputs=inputs()):
        print("wrote", p)


if __name__ == "__main__":
    main()
