"""Fig. 2 (fig:analytical_fitted): mean-field AND-OR model with fitted degree pmfs.

Fig. 1 again, with each model's own parameters instead of assumed ones:
  producer pmf   Zipf(alpha_hat, n_hat) + spike p0_hat at K = 0   (notebook B2c fit)
  substrate pmf  the model's own (B2); grey = the synthetic [0, .3, .5, .2]
  k              the model's non-currency biomass precursors
  f              0.05 and 0.10, plus f_supplied (the model's complete medium)
  thin black     the empirical producer pmf at f_supplied (reconcile M3): the pmf behind
                 Table 1's phi_c and the S, S^k of Figs. 3 and 5; dot = its phi_c

Reads only data/meanfield_inputs_<model>.npz (scripts/compute_meanfield_inputs.py); no
cobra and no FBA: the mean-field fixed point (paper Sec. 3.2) is computed here
(~30 s per model). Writes out/paper/fig02_meanfield_fitted.{pdf,png} through main().

Rows: E. coli core, iML1515. Columns:
  (a) fixed point S(phi)       line style = f; grey = synthetic substrate pmf
  (b) P_grow ~ S^k (symlog)
  (c) S over (phi, f), dashed white line = complete medium
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.collections import QuadMesh
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from percfba import style, paths
from percfba.meanfield import SYNTHETIC_SUB_PMF, Curve, solve, complexity_curve, pgf

MODELS = ["textbook", "iML1515"]
COMPLEXITY_GRID = np.linspace(0, 1, 401)
MAP_COMPLEXITY_GRID, MAP_SUPPLY_GRID = np.linspace(0, 1, 101), np.linspace(0, 0.3, 61)
SUPPLY_LINESTYLES = [":", "--", "-"]          # f = 0.05, 0.10, complete medium
MODEL_PMF_COLOR = style.C["meanfield_S"]["color"]
SYNTHETIC_PMF_COLOR = "0.6"                   # grey = synthetic substrate pmf
EMPIRICAL_PMF_STYLE = dict(color="k", lw=0.7)  # thin black = empirical producer pmf


@dataclass
class FittedCurves:
    """Mean-field results for one model with its fitted pmfs.

    Attributes
    ----------
    model_id : str
        "textbook" or "iML1515".
    n_precursors : int
        k, non-currency biomass precursors.
    zipf_alpha : float
        Fitted Zipf exponent of producers per metabolite.
    zipf_alpha_se : float
        Its standard error.
    zipf_n : int
        Zipf cutoff (max producers).
    zipf_p0 : float
        P(K = 0), share of metabolites with no internal producer.
    f_supplied : float
        Supplied fraction of non-currency metabolites at richness 1.
    supply_styles : list[tuple[float, str]]
        (f, line style) for f = 0.05, 0.10 and f_supplied (rounded to 3 places).
    curves : dict[float, tuple[numpy.ndarray, numpy.ndarray]]
        f -> (S with the model's substrate pmf, S with the synthetic one) on COMPLEXITY_GRID.
    producible_map : numpy.ndarray
        S over (MAP_SUPPLY_GRID, MAP_COMPLEXITY_GRID) with the model's pmfs.
    empirical : Curve
        S(phi) and phi_c at f_supplied with the empirical producer pmf (M3).
    """
    model_id: str
    n_precursors: int
    zipf_alpha: float
    zipf_alpha_se: float
    zipf_n: int
    zipf_p0: float
    f_supplied: float
    supply_styles: list[tuple[float, str]]
    curves: dict[float, tuple[np.ndarray, np.ndarray]]
    producible_map: np.ndarray
    empirical: Curve


def inputs() -> list[Path]:
    """Data files the figure reads.

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return [paths.data(f"meanfield_inputs_{model_id}.npz") for model_id in MODELS]


def load(model_id: str) -> FittedCurves:
    """Fixed-point curves and the (phi, f) map for one model ("textbook" or "iML1515").

    Parameters
    ----------
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    FittedCurves
        The figure's data for one model, read from the data folder.
    """
    data = np.load(paths.data(f"meanfield_inputs_{model_id}.npz"))
    substrate_pmf, producer_pmf = data["sub_pmf"], data["zipf_prod_pmf"]
    f_supplied = float(data["f_supplied"])
    empirical = complexity_curve(COMPLEXITY_GRID, f_supplied, substrate_pmf, data["prod_pmf"])
    supply_styles = list(zip([0.05, 0.10, round(f_supplied, 3)], SUPPLY_LINESTYLES))
    curves = {supplied: (complexity_curve(COMPLEXITY_GRID, supplied, substrate_pmf, producer_pmf)[0],
                         complexity_curve(COMPLEXITY_GRID, supplied, SYNTHETIC_SUB_PMF, producer_pmf)[0])
              for supplied, _ in supply_styles}
    G_R, G_M = pgf(substrate_pmf), pgf(producer_pmf)
    producible_map = np.array([[solve(complexity, supplied, G_R, G_M)[0]
                                for complexity in MAP_COMPLEXITY_GRID]
                               for supplied in MAP_SUPPLY_GRID])
    return FittedCurves(model_id=model_id, n_precursors=int(data["k"]),
                        zipf_alpha=float(data["zipf_alpha"]),
                        zipf_alpha_se=float(data["zipf_alpha_se"]), zipf_n=int(data["zipf_n"]),
                        zipf_p0=float(data["zipf_p0"]), f_supplied=f_supplied,
                        supply_styles=supply_styles, curves=curves, producible_map=producible_map,
                        empirical=empirical)


def report(result: FittedCurves) -> str:
    """Zipf fit, then S and S^k at phi = 1 for each f and both substrate pmfs.

    Parameters
    ----------
    result : FittedCurves
        Output of `load`.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    k = result.n_precursors
    lines = [f"{result.model_id}: alpha = {result.zipf_alpha:.2f} +/- {result.zipf_alpha_se:.2f} (SE), "
             f"n = {result.zipf_n}, p0 = {result.zipf_p0:.3f}, k = {k}, "
             f"f_supplied = {result.f_supplied:.3f}",
             "      f   S(phi=1)   S^k(phi=1)   S_syn(phi=1)   S_syn^k(phi=1)"]
    for supplied, (S, S_syn) in result.curves.items():
        lines.append(f"  {supplied:5.3f}   {S[-1]:8.3f}   {S[-1] ** k:10.3g}   {S_syn[-1]:12.3f}"
                     f"   {S_syn[-1] ** k:14.3g}")
    S_emp, phi_c = result.empirical
    lines.append(f"  empirical producer pmf, f_supplied: S(phi=1) = {S_emp[-1]:.3f}, "
                 f"S^k = {S_emp[-1] ** k:.3g}, phi_c = {phi_c}")
    return "\n".join(lines)


# ---------------------------------------------------------------- legends
def pmf_handles() -> list[Line2D]:
    """Legend entries for the pmf panel.

    Returns
    -------
    list[Line2D]
        Legend handles.
    """
    return [Line2D([], [], color=MODEL_PMF_COLOR, label="model substrate pmf"),
            Line2D([], [], color=SYNTHETIC_PMF_COLOR, label="synthetic substrate pmf"),
            Line2D([], [], **EMPIRICAL_PMF_STYLE, label="empirical producer pmf")]


def supply_handles() -> list[Line2D]:
    """Legend entries: one line style per supplied fraction f.

    Returns
    -------
    list[Line2D]
        Legend handles.
    """
    labels = ["$f$ = 0.05", "$f$ = 0.10", r"Glucose Min. Medium ($f_{\rm supplied}$)"]
    return [Line2D([], [], color="0.25", ls=ls, label=label)
            for ls, label in zip(SUPPLY_LINESTYLES, labels)]


# ---------------------------------------------------------------- panels
def panel_producible(ax: Axes, result: FittedCurves, legend: bool | str = True) -> None:
    """(a) S(phi) with the model's and the synthetic substrate pmf.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : FittedCurves
        Output of `load`.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    for supplied, ls in result.supply_styles:
        S, S_syn = result.curves[supplied]
        ax.plot(COMPLEXITY_GRID, S_syn, color=SYNTHETIC_PMF_COLOR, ls=ls)
        ax.plot(COMPLEXITY_GRID, S, color=MODEL_PMF_COLOR, ls=ls)
    S_emp, phi_c = result.empirical
    ax.plot(COMPLEXITY_GRID, S_emp, **EMPIRICAL_PMF_STYLE)
    if phi_c is not None:   # dot at the jump: Table 1's phi_c
        ax.plot(phi_c, np.interp(phi_c, COMPLEXITY_GRID, S_emp), "o", color="k", ms=2.5)
    ax.set(xlim=(0, 1), ylim=(0, 1.02), xlabel=style.LABEL["phi"], ylabel=style.LABEL["S"])
    style.note(ax, rf"$\alpha$ = {result.zipf_alpha:.2f} $\pm$ {result.zipf_alpha_se:.2f}" "\n"
               rf"$n$ = {result.zipf_n}, $p_0$ = {result.zipf_p0:.3f}")
    style.legend(ax, legend, "center left", handles=pmf_handles())


def panel_viability(ax: Axes, result: FittedCurves, legend: bool | str = True) -> None:
    """(b) P_grow ~ S^k on a symlog axis.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : FittedCurves
        Output of `load`.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    k = result.n_precursors
    for supplied, ls in result.supply_styles:
        S, S_syn = result.curves[supplied]
        ax.plot(COMPLEXITY_GRID, S_syn ** k, color=SYNTHETIC_PMF_COLOR, ls=ls)
        ax.plot(COMPLEXITY_GRID, S ** k, color=MODEL_PMF_COLOR, ls=ls)
    ax.plot(COMPLEXITY_GRID, result.empirical.producible_fraction ** k, **EMPIRICAL_PMF_STYLE)
    ax.set_yscale("symlog", linthresh=1e-5)   # S^k is tiny for k = 61
    ax.set(xlim=(0, 1), ylim=(0, 1.5), xlabel=style.LABEL["phi"],
           ylabel=r"$P_{\rm grow} \approx S^k$")
    style.note(ax, rf"$k$ = {k}")
    style.legend(ax, legend, "lower right", handles=supply_handles())


def panel_map(ax: Axes, result: FittedCurves) -> QuadMesh:
    """(c) S over (phi, f) with the complete medium marked; returns the mesh for the colorbar.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : FittedCurves
        Output of `load`.

    Returns
    -------
    QuadMesh
        The heat map, for the colorbar.
    """
    mesh = ax.pcolormesh(MAP_COMPLEXITY_GRID, MAP_SUPPLY_GRID, result.producible_map,
                         shading="auto", cmap=style.SEQ_CMAP, vmin=0, vmax=1, rasterized=True)
    ax.axhline(result.f_supplied, color="w", ls="--", lw=0.8)
    near_top = result.f_supplied > 0.9 * MAP_SUPPLY_GRID[-1]   # core: f_supplied = 0.30 = top edge
    ax.text(0.03, result.f_supplied - (0.006 if near_top else -0.003), "glc. min. medium",
            transform=ax.get_yaxis_transform(), ha="left", va="top" if near_top else "bottom",
            color="w", fontsize="small")
    ax.set(xlabel=style.LABEL["phi"], ylabel=style.LABEL["f"])
    return mesh


def plot(axes, models: list[str] = MODELS,
         legend: bool | str = "below") -> tuple[list[FittedCurves], QuadMesh]:
    """Rows = models into a (len(models), 3) axes array. Returns (results, last mesh).

    legend="below": legends under columns (a), (b) on the bottom row only.
    legend=True: a legend inside each line panel.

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
    tuple[list[FittedCurves], QuadMesh]
        The results drawn.
    """
    results, last = [], len(models) - 1
    for row, model_id in enumerate(models):
        result = load(model_id)
        results.append(result)
        row_legend = legend if (legend is True or row == last) else False
        panel_producible(axes[row, 0], result, row_legend)
        panel_viability(axes[row, 1], result, row_legend)
        mesh = panel_map(axes[row, 2], result)
    return results, mesh


def make(target: str = "paper") -> Figure:
    """The full figure, with row headers, panel letters and one colorbar.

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
    fig, axes = plt.subplots(2, 3, figsize=style.size("paper_full", aspect=0.66),
                             layout="constrained")
    results, mesh = plot(axes)
    for result in results:
        print(report(result))
    style.panel_labels(axes.flat, x=-0.24)
    for row, model_id in enumerate(MODELS):
        axes[row, 0].text(-0.06, 1.02, style.MODEL_LABEL[model_id],
                          transform=axes[row, 0].transAxes, ha="left", va="bottom")
    fig.colorbar(mesh, ax=axes[:, 2], label=style.LABEL["S"], aspect=40)
    return fig


def summary() -> dict[str, float | int]:
    """Zipf fit and S, S^k at phi = 1 for each f, per model.

    Returns
    -------
    dict[str, float | int]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    out = {}
    for model_id in MODELS:
        result, slug = load(model_id), style.MODEL_SLUG[model_id]
        out.update({f"{slug}.alpha": result.zipf_alpha, f"{slug}.alpha_se": result.zipf_alpha_se,
                    f"{slug}.n": result.zipf_n, f"{slug}.p0": result.zipf_p0,
                    f"{slug}.k": result.n_precursors, f"{slug}.f_supplied": result.f_supplied})
        for supplied, (S, _) in result.curves.items():
            out[f"{slug}.f{supplied:g}.S_at_1"] = float(S[-1])
            out[f"{slug}.f{supplied:g}.Sk_at_1"] = float(S[-1] ** result.n_precursors)
        S_emp, phi_c = result.empirical   # M3: empirical producer pmf at f_supplied
        out.update({f"{slug}.empirical.S_at_1": float(S_emp[-1]),
                    f"{slug}.empirical.Sk_at_1": float(S_emp[-1] ** result.n_precursors),
                    f"{slug}.empirical.phi_c": phi_c})
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "fig02_meanfield_fitted", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
