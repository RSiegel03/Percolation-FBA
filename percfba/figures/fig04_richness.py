"""Fig. 4 (fig:richness): richness sweep on the complete network, both models.

Reads only data/richness_<model>.npz (`percfba.run richness`); no FBA is run here.
Writes out/paper/fig04_richness.{pdf,png} through main().

One panel per model: P_grow(f) with 95% Wilson band, null f^{E_m}, mean-field S^k
(mean-field evaluated at phi = 1 with supplied fraction f * f_supplied).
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
from percfba.meanfield import K_PRECURSORS, critical_richness
from percfba.sweeps import wilson, p_grow

MODELS = ["textbook", "iML1515"]


@dataclass
class RichnessResult:
    """The richness sweep of one model, evaluated on a fine plotting grid.

    Attributes
    ----------
    model_id : str
        "textbook" or "iML1515".
    n_exchanges : int
        M, exchange reactions.
    n_essential_exchanges : int
        E_m, essential exchanges.
    n_precursors : int
        k, non-currency biomass precursors.
    n_reps : int
        Replicates of the sweep.
    richness_threshold : numpy.ndarray
        f*_i = n*_i / M, shape (n_reps,).
    richness_grid : numpy.ndarray
        1001 points over [0, 1]; p_grow is exact there (computed from the thresholds).
    p_grow : numpy.ndarray
        FBA P_grow on richness_grid.
    p_grow_ci : tuple[numpy.ndarray, numpy.ndarray]
        (low, high) 95 % Wilson band of p_grow.
    producible_fraction : numpy.ndarray
        Mean-field S interpolated onto richness_grid.
    critical_richness : float or None
        Mean-field f_c (steepest S on the cached grid), None if no jump.
    """
    model_id: str
    n_exchanges: int
    n_essential_exchanges: int
    n_precursors: int
    n_reps: int
    richness_threshold: np.ndarray
    richness_grid: np.ndarray
    p_grow: np.ndarray
    p_grow_ci: tuple[np.ndarray, np.ndarray]
    producible_fraction: np.ndarray
    critical_richness: float | None

    @property
    def null_mean(self) -> float:
        """Mean of Beta(E_m, 1), the null distribution of f*."""
        return self.n_essential_exchanges / (self.n_essential_exchanges + 1)


def inputs() -> list[Path]:
    """Data files the figure reads.

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return [paths.data(f"richness_{model_id}.npz") for model_id in MODELS]


def load(model_id: str) -> RichnessResult:
    """Everything the panel needs for one model, computed from the cached sweep.

    Parameters
    ----------
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    RichnessResult
        The figure's data for one model, read from the data folder.
    """
    data = np.load(paths.data(f"richness_{model_id}.npz"))
    n_exchanges = int(data["M"])
    threshold_index = data["nstar_f"]
    richness_grid = np.linspace(0, 1, 1001)
    p = p_grow(threshold_index, n_exchanges, richness_grid)
    return RichnessResult(
        model_id=model_id, n_exchanges=n_exchanges, n_essential_exchanges=int(data["E_m"]),
        n_precursors=K_PRECURSORS[model_id], n_reps=len(threshold_index),
        richness_threshold=threshold_index / n_exchanges, richness_grid=richness_grid,
        p_grow=p, p_grow_ci=wilson(p, len(threshold_index)),
        producible_fraction=np.interp(richness_grid, data["fs"], data["S_mf_f"]),
        critical_richness=critical_richness(data["fs"], data["S_mf_f"]))


def report(result: RichnessResult) -> str:
    """f*, the null mean, the mean-field f_c and the range of S.

    Parameters
    ----------
    result : RichnessResult
        Output of `load`.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    threshold, S = result.richness_threshold, result.producible_fraction
    return (f"{result.model_id}: {result.n_reps} reps, M = {result.n_exchanges} nutrients, "
            f"E_m = {result.n_essential_exchanges}, k = {result.n_precursors}; "
            f"f* = {threshold.mean():.3f} +/- {threshold.std(ddof=1):.3f} (SD); "
            f"null mean E_m/(E_m+1) = {result.null_mean:.3f}; "
            "mean-field f_c (steepest S) = "
            + ("none" if result.critical_richness is None else f"{result.critical_richness:.3f}")
            + f"; S(f) range {S.min():.3f}-{S.max():.3f}")


# ---------------------------------------------------------------- panel
def panel_pgrow(ax: Axes, result: RichnessResult, legend: bool = True) -> None:
    """P_grow(f), its Wilson band, the null f^{E_m} and mean-field S^k.

    legend: True = inside the panel, False = none (the paper uses a figure legend).

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : RichnessResult
        Output of `load`.
    legend : bool, default True
        Draw a legend inside the panel.
    """
    grid = result.richness_grid
    low, high = result.p_grow_ci
    ax.fill_between(grid, low, high, color=style.C["fba"], alpha=style.C["ci_alpha"], lw=0,
                    label="95% CI")
    ax.plot(grid, result.p_grow, color=style.C["fba"], label="FBA")
    ax.plot(grid, grid ** result.n_essential_exchanges, **style.C["null"], label=r"null $f^{E_m}$")
    ax.plot(grid, result.producible_fraction ** result.n_precursors, **style.C["meanfield"],
            label=r"mean-field $S^k$")
    ax.set(xlim=(0, 1), ylim=(-0.02, 1.02), xlabel=style.LABEL["f"])
    style.note(ax, rf"$M$={result.n_exchanges}, $E_m$={result.n_essential_exchanges}, "
               rf"$k$={result.n_precursors}")
    if legend:
        ax.legend(loc="center left")


def plot(axes, models: list[str] = MODELS, legend: bool = False) -> list[RichnessResult]:
    """One panel per model into a row of axes. Returns the loaded results.

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.
    models : list of str, default MODELS
        Model ids, one row each.
    legend : bool, default False
        Draw a legend inside the panel.

    Returns
    -------
    list[RichnessResult]
        The results drawn.
    """
    results = []
    for ax, model_id in zip(axes, models):
        result = load(model_id)
        results.append(result)
        panel_pgrow(ax, result, legend=legend)
    axes[0].set_ylabel(style.LABEL["pgrow"])
    return results


def make(target: str = "paper") -> Figure:
    """The full figure, with model headers, panel letters and one figure legend.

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
    fig, axes = plt.subplots(1, 2, figsize=style.size("paper_full", aspect=0.36),
                             sharey=True, layout="constrained")
    for result in plot(axes):
        print(report(result))
    style.panel_labels(axes, x=-0.12)
    for ax, model_id in zip(axes, MODELS):
        ax.text(0.07, 1.02, style.MODEL_LABEL[model_id], transform=ax.transAxes,
                ha="left", va="bottom")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=len(handles), frameon=False)
    return fig


def summary() -> dict[str, float | int | None]:
    """FBA f*, null mean E_m/(E_m+1) and SD, KS p vs Beta(E_m, 1), mean-field f_c and S(f) range, per model.

    Returns
    -------
    dict[str, float | int | None]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    out = {}
    for model_id in MODELS:
        result, slug = load(model_id), style.MODEL_SLUG[model_id]
        threshold, E_m = result.richness_threshold, result.n_essential_exchanges
        out.update({
            f"{slug}.M": result.n_exchanges, f"{slug}.E_m": E_m, f"{slug}.n_reps": result.n_reps,
            f"{slug}.f_star_mean": float(threshold.mean()),
            f"{slug}.f_star_sd": float(threshold.std(ddof=1)),
            f"{slug}.null_mean": result.null_mean,
            f"{slug}.null_sd": float(stats.beta(E_m, 1).std()),   # SD of the Beta(E_m, 1) null
            f"{slug}.ks_p": float(stats.kstest(threshold, "beta", args=(E_m, 1)).pvalue),
            f"{slug}.f_c_mf": result.critical_richness,
            f"{slug}.S_min": float(result.producible_fraction.min()),
            f"{slug}.S_max": float(result.producible_fraction.max())})
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "fig04_richness", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
