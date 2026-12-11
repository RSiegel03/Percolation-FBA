"""Fig. A3: conditional growth rate mu-bar for the three sweeps, both models.

mu = FBA growth / complete-medium growth, averaged over the replicates that grow
(viable only); error bars are the SEM, mu_std / sqrt(n_viable) (none where n_viable < 2).
Reads only the cached outputs of scripts/compute_mu.py; no FBA is run here.

Rows: E. coli core, iML1515. Columns:
  (a) complexity sweep (B4 orders): mu-bar(phi) +/- SEM     data/mu_<model>[_zoomed].npz
  (b) richness sweep (B7 orders):   mu-bar(f) +/- SEM       data/mu_richness_<model>.npz
  (c) joint sweep (B8 grid):        mu-bar(phi, f) map      data/mu_joint_<model>[_zoomed].npz
A panel whose file has not been computed yet says so, with the command that makes it.
Panels (a) and (b) mark the FBA critical point: the mean of the per-replicate thresholds
phi*_i = n*_i / N (data/complexity_<model>.npz) or f*_i = n*_f,i / M
(data/richness_<ec_core|iML1515>.npz), as in fig03/fig04, with a +/- SD band.
"""
from __future__ import annotations


import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

from percfba import style, paths  # noqa: E402

MODELS = ["textbook", "iML1515"]
FILES = {  # (sweep, model) -> file in data/
    ("complexity", "textbook"): "mu_textbook.npz",
    ("complexity", "iML1515"): "mu_iML1515_zoomed.npz",
    ("richness", "textbook"): "mu_richness_textbook.npz",
    ("richness", "iML1515"): "mu_richness_iML1515.npz",
    ("joint", "textbook"): "mu_joint_textbook.npz",
    ("joint", "iML1515"): "mu_joint_iML1515_zoomed.npz",
}
SWEEPS = ["complexity", "richness", "joint"]
THRESH_FILES = {  # (sweep, model) -> cached FBA threshold sweep, key, normaliser key
    ("complexity", "textbook"): ("complexity_textbook.npz", "nstar_fba", "N"),
    ("complexity", "iML1515"): ("complexity_iML1515.npz", "nstar_fba", "N"),
    ("richness", "textbook"): ("richness_ec_core.npz", "nstar_f", "M"),
    ("richness", "iML1515"): ("richness_iML1515.npz", "nstar_f", "M"),
}
XLIM_PHI = {"textbook": (0.0, 1.0), "iML1515": (0.95, 1.0)}   # as fig03
MU_LABEL = r"growth rate $\bar\mu$"
MU_NORM = Normalize(0, 1)


def inputs():
    out = []
    for name in list(FILES.values()) + [t[0] for t in THRESH_FILES.values()]:
        try:
            out.append(paths.data(name))
        except FileNotFoundError:
            pass
    return out


def load_threshold(sweep, m):
    """Per-replicate FBA critical points phi*_i or f*_i (fraction kept / supplied)."""
    name, key, norm = THRESH_FILES[(sweep, m)]
    d = np.load(paths.data(name))
    return d[key] / int(d[norm])


def _sem(mu_std, n_viable):
    with np.errstate(divide="ignore", invalid="ignore"):
        return mu_std / np.sqrt(n_viable)


def load(sweep, m):
    """dict with x (and y for joint), mu_bar, sem, n_viable, n_reps; None if not computed."""
    try:
        d = np.load(paths.data(FILES[(sweep, m)]))
    except FileNotFoundError:
        return None
    r = dict(sweep=sweep, m=m, mu_bar=d["mu_bar"], n_viable=d["n_viable"],
             sem=_sem(d["mu_std"], d["n_viable"]), n_reps=int(d["n_reps"]))
    if sweep == "complexity":
        r["x"] = d["phis_mu"]
    elif sweep == "richness":
        r["x"] = d["fs"]
    if sweep != "joint":
        r["x_c"] = load_threshold(sweep, m)
    else:
        r["x"], r["y"] = d["phi_vals"], d["f_vals"]
    return r


def report(r):
    if r["sweep"] == "joint":
        return (f"{r['m']} joint: {r['n_reps']} reps, grid {len(r['y'])} f x {len(r['x'])} phi; "
                f"mu-bar in [{np.nanmin(r['mu_bar']):.3f}, {np.nanmax(r['mu_bar']):.3f}], "
                f"{(r['n_viable'] > 0).mean():.0%} of cells have a viable replicate")
    v = r["n_viable"] > 0
    x0 = r["x"][v][0] if v.any() else np.nan
    xc = r["x_c"]
    return (f"{r['m']} {r['sweep']}: {r['n_reps']} reps; FBA critical point = "
            f"{xc.mean():.4f} +/- {xc.std(ddof=1):.4f} (SD, {len(xc)} reps); first viable x = {x0:.4f} "
            f"(mu-bar {r['mu_bar'][v][0]:.3f}, n_viable {r['n_viable'][v][0]}); "
            f"max SEM {np.nanmax(r['sem']):.3f}")


# ---------------------------------------------------------------- panels
def _missing(a, sweep, m):
    extra = {"complexity": "", "richness": " --sweep richness", "joint": " --sweep joint"}[sweep]
    a.text(0.5, 0.5, f"not computed yet:\ncompute_mu.py {m}\n{extra.strip()}",
           transform=a.transAxes, ha="center", va="center", fontsize="small", color="0.4")


def panel_line(a, r, sweep, m, legend=True):
    """mu-bar +/- SEM against phi (complexity) or f (richness)."""
    xlabel, xlim = ((style.LABEL["phi"], XLIM_PHI[m]) if sweep == "complexity"
                    else (style.LABEL["f"], (0, 1)))
    a.set(xlim=xlim, ylim=(-0.02, 1.08), xlabel=xlabel)
    a.axhline(1, color="k", lw=.6)
    if r is None:
        _missing(a, sweep, m)
        return
    # replace nan with 0 for plotting, but keep the original for the summary
    # print(r["mu_bar"])
    mu_bar = r["mu_bar"].copy()
    mu_bar[np.isnan(mu_bar)] = 0

    # FBA critical point: mean of the per-replicate thresholds (as fig03/fig04), +/- SD band
    xc = r["x_c"]
    sym = r"\phi^*" if sweep == "complexity" else r"f^*"
    a.axvspan(xc.mean() - xc.std(ddof=1), xc.mean() + xc.std(ddof=1), color=style.C["fba"],
              alpha=0.12, lw=0)
    a.axvline(xc.mean(), color=style.C["fba"], lw=1, ls="--",
              label=rf"FBA $\langle {sym} \rangle \pm$ SD")

    a.fill_between(r["x"], mu_bar - r["sem"], mu_bar + r["sem"], color=style.C["mu"], lw=1,
                   alpha=0.2)
    a.plot(r["x"], mu_bar, color=style.C["mu"], lw=1, label=r"$\bar\mu \pm$ SEM (viable only)")
    if legend:
        a.legend(loc="lower right")


def panel_map(a, r, m):
    """mu-bar on the joint (phi, f) grid; white = no viable replicate."""
    a.set(xlabel=style.LABEL["phi"], ylabel=style.LABEL["f"])
    if r is None:
        _missing(a, "joint", m)
        return None
    mu_bar = r["mu_bar"].copy()
    mu_bar[r["n_viable"] == 0] = 0 # no viable replicate = 0 growth
    return a.pcolormesh(r["x"], r["y"], mu_bar, shading="nearest", cmap=style.SEQ_CMAP,
                        norm=MU_NORM, rasterized=True)


def plot(axes, legend=False):
    rs = []
    for row, m in enumerate(MODELS):
        for col, sweep in enumerate(SWEEPS):
            r = load(sweep, m)
            rs.append(r)
            if sweep == "joint":
                panel_map(axes[row, col], r, m)
            else:
                panel_line(axes[row, col], r, sweep, m, legend=legend)
        axes[row, 0].set_ylabel(MU_LABEL)
        axes[row, 1].set_ylabel(MU_LABEL)
    return rs


def make(target="paper"):
    style.use(target)
    fig, axes = plt.subplots(2, 3, figsize=style.size("paper_full", aspect=0.62),
                             layout="constrained")
    rs = plot(axes)
    for r in rs:
        if r is not None:
            print(report(r))
    style.panel_labels(axes.flat, x=-0.22)
    # model name as a row header next to the first panel letter
    for row, m in enumerate(MODELS):
        axes[row, 0].text(-0.02, 1.02, style.MODEL_LABEL[m], transform=axes[row, 0].transAxes,
                          ha="left", va="bottom")
    for col in range(2):   # one legend under each line-plot column
        if axes[-1, col].get_legend_handles_labels()[0]:
            style.legend_below(axes[-1, col])
    sm = plt.cm.ScalarMappable(norm=MU_NORM, cmap=style.SEQ_CMAP)
    cb = fig.colorbar(sm, ax=axes[:, 2], shrink=0.9, aspect=30)
    cb.set_label(MU_LABEL + " (viable only)")
    return fig


def summary():
    """First viable x and mu-bar there (complexity, richness); mu-bar range (joint), per model."""
    out = {}
    for m in MODELS:
        s = style.MODEL_SLUG[m]
        for sweep in SWEEPS:
            r = load(sweep, m)
            if r is None:
                continue
            k = f"{s}.{sweep}"
            if sweep == "joint":
                out.update({f"{k}.mu_min": float(np.nanmin(r["mu_bar"])),
                            f"{k}.pct_cells_viable": float(100 * (r["n_viable"] > 0).mean())})
            else:
                v = r["n_viable"] > 0
                out.update({f"{k}.first_viable_x": float(r["x"][v][0]),
                            f"{k}.mu_first_viable": float(r["mu_bar"][v][0])})
    return out


def main():
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for p in style.save_fig(fig, "figA3_growth_rate", "paper", inputs=inputs()):
        print("wrote", p)


if __name__ == "__main__":
    main()
