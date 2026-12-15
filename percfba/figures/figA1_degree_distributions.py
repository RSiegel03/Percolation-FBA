"""Fig. A1 (appendix): degree distributions with power-law tail fits.

Empirical CCDF P(K >= k) of four degree sets, plus the discrete power-law fit to the
tail k >= k_min (k_min picked by powerlaw's minimum-KS rule), drawn from k_min and scaled
by the tail fraction so it sits on the data.

User decision: power-law fits only. The lognormal curves are dropped (the
iML fits did not converge, mu ~ -993, and PL vs LN is not significant except for
the core reaction degree); the LR numbers are printed for the caption.

Reads only data/meanfield_inputs_<model>.npz (scripts/compute_meanfield_inputs.py).
Writes out/paper/figA1_degree_distributions.{pdf,png} through main().

Rows: E. coli core, iML1515. Columns (data keys deg_0..deg_3):
  metabolite degree (all), metabolite degree (no currency),
  producers per metabolite (K >= 1), reaction degree
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter, ScalarFormatter

from percfba import style, paths

MODELS = ["textbook", "iML1515"]
XLABEL = ["metabolite degree $k$", "non-currency degree $k$",
          "producers per metabolite $K$", "reaction degree $k$"]
FIT_COLOR = "C0"          # fitted distribution (no FBA in this figure)
DATA_STYLE = dict(color="black", marker="o", ls="none", ms=2.2, mew=0)
REACTION_DEGREE_COLUMN = 3
FIT_KEYS = ("alpha", "alpha_se", "xmin", "k_max", "n_tail", "R_PL_vs_LN", "p_PL_vs_LN",
            "R_PL_vs_exp", "p_PL_vs_exp")


@dataclass
class DegreeSet:
    """One degree distribution and its power-law tail fit.

    Attributes
    ----------
    name : str
        Distribution name, e.g. producers per metabolite.
    degrees : numpy.ndarray
        One degree per node.
    tail_fit : dict[str, float]
        The fit table row, keyed by the data's fit_cols (n, xmin, n_tail, k_max, alpha,
        alpha_se, R_PL_vs_LN, p_PL_vs_LN, R_PL_vs_exp, p_PL_vs_exp).
    k_min : int
        Start of the fitted tail.
    ccdf_k : numpy.ndarray
        Distinct degrees.
    ccdf : numpy.ndarray
        Empirical P(K >= k) at ccdf_k.
    fit_k : numpy.ndarray
        Degrees k_min .. max degree.
    fit_ccdf : numpy.ndarray
        Fitted CCDF at fit_k, scaled by the tail fraction.
    """
    name: str
    degrees: np.ndarray
    tail_fit: dict[str, float]
    k_min: int
    ccdf_k: np.ndarray
    ccdf: np.ndarray
    fit_k: np.ndarray
    fit_ccdf: np.ndarray


def inputs() -> list[Path]:
    """Data files the figure reads.

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return [paths.data(f"meanfield_inputs_{model_id}.npz") for model_id in MODELS]


def load(model_id: str) -> list[DegreeSet]:
    """The four degree sets of one model, in column order.

    Parameters
    ----------
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    list[DegreeSet]
        The figure's data for one model, read from the data folder.
    """
    data = np.load(paths.data(f"meanfield_inputs_{model_id}.npz"))
    columns = list(data["fit_cols"])
    tail_fits = data["deg_fits"][:, 0, :]   # [distribution, column]; fit mode 0 = tail (KS xmin)
    degree_sets = []
    for i in range(len(data["deg_names"])):
        degrees = data[f"deg_{i}"]
        tail_fit = dict(zip(columns, tail_fits[i]))
        k_min = int(tail_fit["xmin"])
        ccdf_k = np.unique(degrees)
        degree_sets.append(DegreeSet(
            name=str(data["deg_names"][i]), degrees=degrees, tail_fit=tail_fit, k_min=k_min,
            ccdf_k=ccdf_k, ccdf=np.array([(degrees >= k).mean() for k in ccdf_k]),
            fit_k=np.arange(k_min, int(degrees.max()) + 1),
            fit_ccdf=(degrees >= k_min).mean() * data[f"pl_ccdf_{i}"]))
    return degree_sets


def report(model_id: str, degree_sets: list[DegreeSet]) -> str:
    """Table of tail fits and likelihood-ratio tests for one model.

    Parameters
    ----------
    model_id : str
        "textbook" or "iML1515".
    degree_sets : list[DegreeSet]
        Output of `load`: one per degree distribution.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    lines = [f"{model_id}:",
             f"  {'distribution':32s} {'n':>5} {'k_min':>5} {'n_tail':>6} {'k_max':>5} "
             f"{'alpha':>6} {'+/-':>5}   {'R(PL/LN)':>8} {'p':>7}   {'R(PL/exp)':>9} {'p':>7}"]
    for degree_set in degree_sets:
        fit = degree_set.tail_fit
        lines.append(f"  {degree_set.name:32s} {int(fit['n']):5d} {int(fit['xmin']):5d} "
                     f"{int(fit['n_tail']):6d} {int(fit['k_max']):5d} {fit['alpha']:6.2f} "
                     f"{fit['alpha_se']:5.2f}   "
                     f"{fit['R_PL_vs_LN']:8.2f} {fit['p_PL_vs_LN']:7.2g}   "
                     f"{fit['R_PL_vs_exp']:9.2f} {fit['p_PL_vs_exp']:7.2g}")
    return "\n".join(lines)


def handles() -> list[Line2D]:
    """Legend entries for the CCDF panels.

    Returns
    -------
    list[Line2D]
        Legend handles.
    """
    return [Line2D([], [], **DATA_STYLE, label="data"),
            Line2D([], [], color=FIT_COLOR, label=r"power-law fit, $k \geq k_{\min}$"),
            Line2D([], [], color="0.5", ls=":", lw=0.8, label=r"$k_{\min}$")]


# ---------------------------------------------------------------- panels
def panel_ccdf(ax: Axes, degree_set: DegreeSet, legend: bool = False) -> None:
    """Empirical CCDF, tail fit and k_min line on log-log axes.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    degree_set : DegreeSet
        One degree distribution and its tail fit.
    legend : bool, default False
        Draw a legend inside the panel.
    """
    ax.loglog(degree_set.ccdf_k, degree_set.ccdf, **DATA_STYLE)
    ax.loglog(degree_set.fit_k, degree_set.fit_ccdf, color=FIT_COLOR)
    ax.axvline(degree_set.k_min, color="0.5", ls=":", lw=0.8)
    fit = degree_set.tail_fit
    ax.text(0.04, 0.04, rf"$\alpha$ = {fit['alpha']:.2f} $\pm$ {fit['alpha_se']:.2f}" "\n"
                        rf"$k_{{\min}}$ = {degree_set.k_min}",
            transform=ax.transAxes, ha="left", va="bottom", fontsize="small",
            bbox=dict(fc="w", ec="none", pad=0.5, alpha=0.85))
    if legend is True:
        ax.legend(handles=handles(), loc="upper right")


def _integer_ticks(ax: Axes, max_degree: int) -> None:
    """Reaction degree spans < 1 decade: plain integer ticks instead of 10^x."""
    ax.set_xticks([2, 4, 8] + ([12] if max_degree >= 12 else []))
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_formatter(NullFormatter())


def plot(axes, models: list[str] = MODELS,
         legend: bool | str = "below") -> list[list[DegreeSet]]:
    """Rows = models, columns = degree sets. Returns the degree sets per model.

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.
    models : list of str, default MODELS
        Model ids, one row each.
    legend : bool or "below", default 'below'
        True: a legend inside the panel; "below": under it; False: no legend.

    Returns
    -------
    list[list[DegreeSet]]
        The results drawn.
    """
    results = []
    for row, model_id in enumerate(models):
        degree_sets = load(model_id)
        results.append(degree_sets)
        for col, degree_set in enumerate(degree_sets):
            ax = axes[row, col]
            panel_ccdf(ax, degree_set, legend if legend is True else False)
            ax.set_xlabel(XLABEL[col])
            if col == REACTION_DEGREE_COLUMN:
                _integer_ticks(ax, degree_set.degrees.max())
            if col == 0:
                ax.set_ylabel(r"$P(K \geq k)$")
    if legend == "below":
        axes[-1, 0].figure.legend(handles=handles(), loc="outside lower center", ncol=3,
                                  frameon=False)
    return results


def make(target: str = "paper") -> Figure:
    """The full figure, with panel letters and the model name as a row header.

    Parameters
    ----------
    target : str, default 'paper'
        Style target for `style.use` and `style.size` ("paper").

    Returns
    -------
    Figure
        The figure, not yet saved (see `main`).
    """
    style.use(target)
    fig, axes = plt.subplots(2, 4, figsize=style.size("paper_full", aspect=0.52),
                             layout="constrained")
    for model_id, degree_sets in zip(MODELS, plot(axes)):
        print(report(model_id, degree_sets))
    style.panel_labels(axes.flat, x=-0.30)
    for row, model_id in enumerate(MODELS):
        axes[row, 0].text(-0.08, 1.02, style.MODEL_LABEL[model_id],
                          transform=axes[row, 0].transAxes, ha="left", va="bottom")
    return fig


def summary() -> dict[str, float]:
    """Tail power-law fit and likelihood-ratio tests per degree distribution, per model.

    Returns
    -------
    dict[str, float]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    out = {}
    for model_id in MODELS:
        slug = style.MODEL_SLUG[model_id]
        for i, degree_set in enumerate(load(model_id)):
            out.update({f"{slug}.d{i}.{key}": float(degree_set.tail_fit[key]) for key in FIT_KEYS})
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "figA1_degree_distributions", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
