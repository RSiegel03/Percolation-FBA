"""Fig. 8 (fig:targeted): centrality-targeted vs uniform random reaction removal, iML1515.

Ported from notebook cell C1 (iML nb idx 37, Targeted_Perc nb idx 29; was
archive:results/ordered_percolation_iML1515.png). C1 never saved its thresholds; they were
recomputed once by the former scripts/compute_targeted_iML1515.py, now
`python -m percfba.run targeted --model iML1515` (seed 42, 20 replicates per rule) into targeted_iML1515.npz. Uniform random removal is the B4 sweep
(complexity_iML1515.npz, nstar_fba, 100 replicates). No FBA is run here.

  (a) P_grow vs phi for uniform removal and each centrality rule (collapse region)
  (b) per-replicate thresholds phi*_i by removal rule (strip plot, mean +/- SD bar)
"""
from __future__ import annotations


import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

from percfba import style, paths  # noqa: E402
from percfba.sweeps import wilson, p_grow  # noqa: E402

XLIM = (0.90, 1.0)  # C1 zoom: collapse region
# metric name in the npz -> (style.C["targeting"] key, label)
RULES = {"Degree": ("degree", "degree"), "Excess Degree": ("excess", "excess degree"),
         "Betweenness": ("betweenness", "betweenness"), "Closeness": ("closeness", "closeness")}


def inputs():
    return [paths.data("targeted_iML1515.npz"), paths.data("complexity_iML1515.npz")]


def load():
    """One entry per removal rule, uniform first: key, label, color, phi*_i, P_grow, CI."""
    dt = np.load(paths.data("targeted_iML1515.npz"))
    du = np.load(paths.data("complexity_iML1515.npz"))
    N = int(dt["N"])
    if N != int(du["N"]):
        raise ValueError(f"targeted_iML1515.npz has N = {N} internal reactions but "
                         f"complexity_iML1515.npz has N = {int(du['N'])}; both must come from one model")
    phis = np.linspace(*XLIM, 1001)  # fine grid: P_grow is exact from the thresholds
    rules = [("uniform", "uniform random", du["nstar_fba"])]
    rules += [(*RULES[str(m)], ns) for m, ns in zip(dt["metrics"], dt["nstar"])]
    out = []
    for key, label, nstar in rules:
        P = p_grow(nstar, N, phis)
        out.append(dict(key=key, label=label, color=style.C["targeting"][key],
                        phi_star=np.asarray(nstar) / N, P=P, ci=wilson(P, len(nstar))))
    return dict(N=N, phis=phis, rules=out, seed=int(dt["seed"]))


def tests(r):
    """Each targeted rule vs uniform: two-sided Mann-Whitney U on phi*_i."""
    u = r["rules"][0]["phi_star"]
    return {x["key"]: stats.mannwhitneyu(x["phi_star"], u, alternative="two-sided").pvalue
            for x in r["rules"][1:]}


def report(r):
    lines = [f"iML1515, N = {r['N']} internal reactions; phi*_i mean +/- SD (ddof=1), "
             f"[SD ddof=0 as printed by C1]:"]
    p = tests(r)
    for x in r["rules"]:
        ps = x["phi_star"]
        s = (f"  {x['label']:15s} n={len(ps):3d}  {ps.mean():.4f} +/- {ps.std(ddof=1):.4f} "
             f"[{ps.std():.4f}]  median {np.median(ps):.4f}")
        if x["key"] in p:
            s += f"  MWU vs uniform p = {p[x['key']]:.3g} (Bonferroni x4: {min(1, 4 * p[x['key']]):.3g})"
        lines.append(s)
    return "\n".join(lines)


# ---------------------------------------------------------------- panels
def panel_pgrow(a, r, legend=True):
    u = r["rules"][0]
    lo, hi = u["ci"]
    a.fill_between(r["phis"], lo, hi, color=u["color"], alpha=0.15, lw=0,
                   label="uniform 95% CI")
    for x in r["rules"]:
        a.plot(r["phis"], x["P"], color=x["color"], lw=1.4 if x["key"] == "uniform" else 1.0,
               label=x["label"])
    a.set(xlim=XLIM, ylim=(-0.02, 1.02), xlabel=style.LABEL["phi"], ylabel=style.LABEL["pgrow"])
    if legend:
        a.legend(loc="upper left")


def panel_thresholds(a, r, seed=0):
    """Jittered strip of phi*_i per rule with a mean +/- SD bar."""
    rng = np.random.default_rng(seed)  # jitter only
    for i, x in enumerate(r["rules"]):
        ps = x["phi_star"]
        a.scatter(i + rng.uniform(-0.18, 0.18, len(ps)), ps, s=6, color=x["color"],
                  alpha=0.6, lw=0)
        m, s = ps.mean(), ps.std(ddof=1)
        a.errorbar(i + 0.32, m, yerr=s, fmt="o", ms=3, color=x["color"], capsize=1.5, lw=0.8)
    a.set_xticks(range(len(r["rules"])), [x["label"].replace(" random", "") for x in r["rules"]],
                 rotation=20, ha="right")
    a.set(xlim=(-0.6, len(r["rules"]) - 0.4), ylabel=style.LABEL["phistar"])


def plot(axes, legend=False):
    r = load()
    panel_pgrow(axes[0], r, legend=legend)
    panel_thresholds(axes[1], r)
    return r


def make(target="paper"):
    style.use(target)
    fig, axes = plt.subplots(1, 2, figsize=style.size("paper_full", aspect=0.38),
                             layout="constrained")
    r = plot(axes)
    print(report(r))
    style.panel_labels(axes, x=-0.14)
    axes[0].text(0.0, 1.02, "      " + style.MODEL_LABEL["iML1515"], transform=axes[0].transAxes,
                 ha="left", va="bottom")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="outside lower center", ncol=len(h), frameon=False)
    return fig


def summary():
    """phi*_i mean, SD (ddof = 1), median and MWU p vs uniform, per removal rule."""
    r = load()
    p = tests(r)
    out = {"N": r["N"]}
    for x in r["rules"]:
        ps, k = x["phi_star"], x["key"]
        out.update({f"{k}.n": len(ps), f"{k}.mean": float(ps.mean()), f"{k}.sd": float(ps.std(ddof=1)),
                    f"{k}.median": float(np.median(ps))})
        if k in p:
            out[f"{k}.mwu_p"] = float(p[k])
    return out


def main():
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for p in style.save_fig(fig, "fig08_targeted", "paper", inputs=inputs()):
        print("wrote", p)


if __name__ == "__main__":
    main()
