"""Fig. 3 (fig:complexity): complexity sweep, both models.

Reads only data/complexity_<model>.npz (`percfba.run complexity`); no FBA is run here.
Writes out/paper/fig03_complexity.{pdf,png} through main().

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

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from scipy import stats

from percfba import style, paths
from percfba.meanfield import K_PRECURSORS, critical_complexity
from percfba.sweeps import wilson, p_grow

MODELS = ["textbook", "iML1515"]
XLIM = {"textbook": (0.0, 1.0), "iML1515": (0.95, 1.0)}  # zoom the genome-scale model
HIST_BINS = {"textbook": 31, "iML1515": 21}


@dataclass
class ComplexityResult:
    """The complexity sweep of one model, evaluated on a fine plotting grid.

    Attributes
    ----------
    model_id : str
        "textbook" or "iML1515".
    n_internal : int
        N, internal reactions.
    n_essential : int
        E, essential internal reactions (complete medium).
    n_precursors : int
        k, non-currency biomass precursors.
    n_reps : int
        Replicates of the sweep.
    complexity_threshold : numpy.ndarray
        phi*_i = n*_i / N, shape (n_reps,).
    xlim : tuple[float, float]
        Plotted phi range.
    complexity_grid : numpy.ndarray
        501 points over xlim; p_grow is exact there (computed from the thresholds).
    p_grow : numpy.ndarray
        FBA P_grow on complexity_grid.
    p_grow_ci : tuple[numpy.ndarray, numpy.ndarray]
        (low, high) 95 % Wilson band of p_grow.
    producible_fraction : numpy.ndarray
        Mean-field S interpolated onto complexity_grid.
    critical_complexity : float or None
        Mean-field phi_c (steepest S on the cached grid), None if no jump.
    null_mean : float
        Mean of Beta(E, 1), the null distribution of phi*.
    null_sd : float
        SD of Beta(E, 1).
    ks_p : float
        Kolmogorov-Smirnov p-value of the phi*_i against Beta(E, 1).
    """
    model_id: str
    n_internal: int
    n_essential: int
    n_precursors: int
    n_reps: int
    complexity_threshold: np.ndarray
    xlim: tuple[float, float]
    complexity_grid: np.ndarray
    p_grow: np.ndarray
    p_grow_ci: tuple[np.ndarray, np.ndarray]
    producible_fraction: np.ndarray
    critical_complexity: float | None
    null_mean: float
    null_sd: float
    ks_p: float

    @property
    def p_grow_null(self) -> np.ndarray:
        """Essential-reaction null phi^E on complexity_grid."""
        return self.complexity_grid ** self.n_essential

    @property
    def threshold_gap(self) -> float | None:
        """Delta = mean phi* - phi_c, None without a mean-field threshold."""
        if self.critical_complexity is None:
            return None
        return self.complexity_threshold.mean() - self.critical_complexity


def inputs() -> list[Path]:
    """Data files the figure reads.

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return [paths.data(f"complexity_{model_id}.npz") for model_id in MODELS]


def load(model_id: str) -> ComplexityResult:
    """Everything the panels need for one model, computed from the cached sweep.

    Parameters
    ----------
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    ComplexityResult
        The figure's data for one model, read from the data folder.
    """
    data = np.load(paths.data(f"complexity_{model_id}.npz"))
    n_internal, n_essential = int(data["N"]), int(data["E"])
    threshold_index = data["nstar_fba"]
    complexity_grid = np.linspace(*XLIM[model_id], 501)
    p = p_grow(threshold_index, n_internal, complexity_grid)
    # null: phi* is the position of the last essential reaction in a random order -> Beta(E, 1)
    threshold = threshold_index / n_internal
    E = n_essential
    return ComplexityResult(
        model_id=model_id, n_internal=n_internal, n_essential=n_essential,
        n_precursors=K_PRECURSORS[model_id], n_reps=len(threshold_index),
        complexity_threshold=threshold, xlim=XLIM[model_id], complexity_grid=complexity_grid,
        p_grow=p, p_grow_ci=wilson(p, len(threshold_index)),
        producible_fraction=np.interp(complexity_grid, data["phis"], data["S_mf"]),
        critical_complexity=critical_complexity(data["phis"], data["S_mf"]),
        null_mean=E / (E + 1), null_sd=np.sqrt(E / ((E + 1) ** 2 * (E + 2))),
        ks_p=stats.kstest(threshold, "beta", args=(E, 1)).pvalue)


def report(result: ComplexityResult) -> str:
    """phi*, the Beta(E, 1) null, KS p, susceptibility peaks and the mean-field phi_c.

    Parameters
    ----------
    result : ComplexityResult
        Output of `load`.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    threshold = result.complexity_threshold
    return (f"{result.model_id}: {result.n_reps} reps, \n\tphi* = {threshold.mean():.4f} +/- "
            f"{threshold.std(ddof=1):.4f} (SD) \n\tnull Beta(E={result.n_essential},1) = "
            f"{result.null_mean:.4f} +/- {result.null_sd:.4f}; KS p = {result.ks_p:.3g}\n\t"
            "chi peak: \n\t\tFBA phi = {:.4f}, \n\t\tnull phi = {:.4f}".format(
                *susceptibility_peaks(result))
            + "\n\tmean-field phi_c (steepest S) = " + _fmt(result.critical_complexity)
            + "; Delta = phi* - phi_c = " + _fmt(result.threshold_gap))


def _fmt(x: float | None) -> str:
    return "none" if x is None else f"{x:.3f}"


def susceptibility(result: ComplexityResult) -> tuple[np.ndarray, np.ndarray]:
    """FBA and null susceptibilities chi = P (1 - P) on the panel grid.

    Parameters
    ----------
    result : ComplexityResult
        Output of `load`.

    Returns
    -------
    chi_fba : numpy.ndarray
        Susceptibilities on the panel grid, each shape (n_grid,).
    chi_null : numpy.ndarray
        Susceptibilities on the panel grid, each shape (n_grid,).
    """
    null = result.p_grow_null
    return result.p_grow * (1 - result.p_grow), null * (1 - null)


def susceptibility_peaks(result: ComplexityResult) -> tuple[float, float]:
    """phi at the maximum of the FBA and of the null susceptibility.

    Parameters
    ----------
    result : ComplexityResult
        Output of `load`.

    Returns
    -------
    phi_fba : float
        Grid points of the two maxima.
    phi_null : float
        Grid points of the two maxima.
    """
    chi_fba, chi_null = susceptibility(result)
    grid = result.complexity_grid
    return grid[chi_fba.argmax()], grid[chi_null.argmax()]


# ---------------------------------------------------------------- panels
# legend: True = inside the panel at `loc`, "below" = under the axes (paper layout), False = none
def panel_pgrow(ax: Axes, result: ComplexityResult, legend: bool | str = True) -> None:
    """(a) P_grow with its Wilson band, the null phi^E and mean-field S^k.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : ComplexityResult
        Output of `load`.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    grid = result.complexity_grid
    low, high = result.p_grow_ci
    ax.fill_between(grid, low, high, color=style.C["fba"], alpha=style.C["ci_alpha"], lw=0,
                    label="95% CI")
    ax.plot(grid, result.p_grow, color=style.C["fba"], label="FBA")
    ax.plot(grid, result.p_grow_null, **style.C["null"], label=r"null $\phi^E$")
    ax.plot(grid, result.producible_fraction ** result.n_precursors, **style.C["meanfield"],
            label=r"mean-field $S^k$")
    ax.set(xlim=result.xlim, ylim=(-0.02, 1.02), xlabel=style.LABEL["phi"],
           ylabel=style.LABEL["pgrow"])
    style.note(ax, rf"$E$={result.n_essential}, $k$={result.n_precursors}")
    style.legend(ax, legend, "center left")


def panel_thresholds(ax: Axes, result: ComplexityResult, legend: bool | str = True) -> None:
    """(b) histogram of phi*_i against the Beta(E, 1) density.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : ComplexityResult
        Output of `load`.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    bins = np.linspace(*result.xlim, HIST_BINS[result.model_id])
    ax.hist(result.complexity_threshold, bins, density=True, color=style.C["fba"], alpha=.6,
            label=r"FBA $\phi^*_i$")
    ax.plot(result.complexity_grid, stats.beta.pdf(result.complexity_grid, result.n_essential, 1),
            **style.C["null"], label=r"null Beta($E$,1)")
    ax.axvline(result.complexity_threshold.mean(), color=style.C["fba"], lw=0.8)
    ax.set(xlim=result.xlim, xlabel=style.LABEL["phistar"], ylabel=style.LABEL["density"])
    style.note(ax, rf"KS $p$={result.ks_p:.2g}")
    style.legend(ax, legend, "center left")


def panel_susceptibility(ax: Axes, result: ComplexityResult, legend: bool | str = True) -> None:
    """(c) FBA and null susceptibilities.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : ComplexityResult
        Output of `load`.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    chi_fba, chi_null = susceptibility(result)
    ax.plot(result.complexity_grid, chi_null, **style.C["null"], label=r"null: $\phi^E(1-\phi^E)$")
    ax.plot(result.complexity_grid, chi_fba, color=style.C["fba"], label=r"FBA: $P(1-P)$")
    ax.set(xlim=result.xlim, ylim=(-0.005, 0.265), xlabel=style.LABEL["phi"],
           ylabel=r"susceptibility $\chi$")
    style.legend(ax, legend, "center right" if result.model_id == "iML1515" else "upper left")


def panel_ratio(ax: Axes, result: ComplexityResult, legend: bool | str = True) -> None:
    """(d) null_ratio R = P_grow / phi^E (0 where P_grow = 0).

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : ComplexityResult
        Output of `load`.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        null_ratio = np.where(result.p_grow > 0, result.p_grow / result.p_grow_null, 0)
    ax.plot(result.complexity_grid, null_ratio, color=style.C["fba"],
            label=r"$R = P_{\rm grow}/\phi^E$")
    ax.axhline(1, color="k", lw=.6)
    ax.set(xlim=result.xlim, xlabel=style.LABEL["phi"])
    style.legend(ax, legend, "lower right")


PANELS = [panel_pgrow, panel_thresholds, panel_susceptibility, panel_ratio]


def plot(axes, models: list[str] = MODELS, panels=PANELS,
         legend: bool | str = "below") -> list[ComplexityResult]:
    """Draw rows = models, cols = panels into a 2-D array of axes. Returns the loaded results.

    legend="below": one legend under each column (bottom row's handles; the rows
    share line meanings). legend=True: a legend inside every panel.

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.
    models : list of str, default MODELS
        Model ids, one row each.
    panels : list of callable, default PANELS
        Panel functions, one column each.
    legend : bool or "below", default 'below'
        True: a legend inside the panel; "below": under it; False: no legend.

    Returns
    -------
    list[ComplexityResult]
        The results drawn.
    """
    results = []
    last = len(models) - 1
    for row, model_id in enumerate(models):
        result = load(model_id)
        results.append(result)
        for col, panel in enumerate(panels):
            panel(axes[row, col], result,
                  legend=legend if (legend is True or row == last) else False)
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
    fig, axes = plt.subplots(2, 4, figsize=style.size("paper_full", aspect=0.66),
                             layout="constrained")
    for result in plot(axes):
        print(report(result))
    style.panel_labels(axes.flat, x=-0.30)
    for row, model_id in enumerate(MODELS):
        axes[row, 0].text(-0.08, 1.02, style.MODEL_LABEL[model_id],
                          transform=axes[row, 0].transAxes, ha="left", va="bottom")
    return fig


def summary() -> dict[str, float | int | None]:
    """FBA phi*, Beta(E, 1) null, KS p, mean-field phi_c and Delta, per model.

    Returns
    -------
    dict[str, float | int | None]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    out = {}
    for model_id in MODELS:
        result, slug = load(model_id), style.MODEL_SLUG[model_id]
        threshold, n_internal = result.complexity_threshold, result.n_internal
        gap = result.threshold_gap
        out.update({
            f"{slug}.N": n_internal, f"{slug}.E": result.n_essential,
            f"{slug}.k": result.n_precursors, f"{slug}.n_reps": result.n_reps,
            f"{slug}.phi_star_mean": float(threshold.mean()),
            f"{slug}.phi_star_sd": float(threshold.std(ddof=1)),
            f"{slug}.removed_mean": float(n_internal * (1 - threshold.mean())),
            f"{slug}.removed_sd": float(n_internal * threshold.std(ddof=1)),
            f"{slug}.nstar_min": int(round(threshold.min() * n_internal)),
            f"{slug}.nstar_max": int(round(threshold.max() * n_internal)),
            f"{slug}.null_mean": result.null_mean, f"{slug}.null_sd": float(result.null_sd),
            f"{slug}.ks_p": float(result.ks_p), f"{slug}.phi_c_mf": result.critical_complexity,
            f"{slug}.delta": None if gap is None else float(gap),
            f"{slug}.chi_peak_fba": float(susceptibility_peaks(result)[0])})
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "fig03_complexity", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
