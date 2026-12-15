"""Fig. A3: conditional growth rate mu-bar for the three sweeps, both models.

mu = FBA growth / complete-medium growth, averaged over the replicates that grow
(viable only); error bars are the SEM, mu_std / sqrt(n_viable) (none where n_viable < 2).
Reads only the cached outputs of `python -m percfba.run mu`; no FBA is run here. Writes
out/paper/figA3_growth_rate.{pdf,png} through main().

Rows: E. coli core, iML1515. Columns:
  (a) complexity sweep: mu-bar(phi) +/- SEM     data/mu_<model>[_zoomed].npz
  (b) richness sweep:   mu-bar(f) +/- SEM       data/mu_richness_<model>.npz
  (c) joint sweep:      mu-bar(phi, f) map      data/mu_joint_<model>[_zoomed].npz
A panel whose file has not been computed yet says so, with the command that makes it.
Panels (a) and (b) mark the FBA critical point: the mean of the per-replicate thresholds
phi*_i = n*_i / N (data/complexity_<model>.npz) or f*_i = n*_f,i / M
(data/richness_<model>.npz), as in fig03/fig04, with a +/- SD band.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.collections import QuadMesh
from matplotlib.colors import Normalize
from matplotlib.figure import Figure

from percfba import style, paths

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
THRESHOLD_FILES = {  # (sweep, model) -> (FBA threshold sweep file, threshold key, size key)
    ("complexity", "textbook"): ("complexity_textbook.npz", "nstar_fba", "N"),
    ("complexity", "iML1515"): ("complexity_iML1515.npz", "nstar_fba", "N"),
    ("richness", "textbook"): ("richness_textbook.npz", "nstar_f", "M"),
    ("richness", "iML1515"): ("richness_iML1515.npz", "nstar_f", "M"),
}
XLIM_COMPLEXITY = {"textbook": (0.0, 1.0), "iML1515": (0.95, 1.0)}   # as fig03
MU_LABEL = r"growth rate $\bar\mu$"
MU_NORM = Normalize(0, 1)


@dataclass
class GrowthRateSweep:
    """mu-bar along one sweep of one model.

    Attributes
    ----------
    sweep : str
        "complexity", "richness" or "joint".
    model_id : str
        "textbook" or "iML1515".
    grid : numpy.ndarray
        Complexity grid (complexity and joint sweeps) or richness grid (richness sweep).
    richness_grid : numpy.ndarray or None
        The joint sweep's second axis; None for the line sweeps.
    mean_growth_rate : numpy.ndarray
        mu-bar over viable replicates, on grid (line sweeps) or (richness_grid, grid) (joint).
    growth_rate_sem : numpy.ndarray
        Standard error of mu-bar, same shape.
    n_viable : numpy.ndarray
        Viable replicates, same shape.
    n_reps : int
        Replicates of the sweep.
    critical_points : numpy.ndarray or None
        Per-replicate FBA thresholds phi*_i or f*_i; None for the joint sweep.
    """
    sweep: str
    model_id: str
    grid: np.ndarray
    richness_grid: np.ndarray | None
    mean_growth_rate: np.ndarray
    growth_rate_sem: np.ndarray
    n_viable: np.ndarray
    n_reps: int
    critical_points: np.ndarray | None

    def first_viable(self) -> int:
        """Index of the first grid point with a viable replicate (line sweeps).

        Returns
        -------
        int
            Grid index.
        """
        return int(np.flatnonzero(self.n_viable > 0)[0])


def inputs() -> list[Path]:
    """Every data file the figure reads that exists (missing ones give a placeholder panel).

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    out = []
    for name in list(FILES.values()) + [spec[0] for spec in THRESHOLD_FILES.values()]:
        try:
            out.append(paths.data(name))
        except FileNotFoundError:
            pass
    return out


def load_critical_points(sweep: str, model_id: str) -> np.ndarray:
    """Per-replicate FBA critical points phi*_i or f*_i (fraction kept / supplied).

    Parameters
    ----------
    sweep : str
        "complexity", "richness" or "joint".
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    numpy.ndarray
        phi*_i or f*_i in [0, 1], shape (n_reps,).
    """
    name, threshold_key, size_key = THRESHOLD_FILES[(sweep, model_id)]
    data = np.load(paths.data(name))
    return data[threshold_key] / int(data[size_key])


def _sem(growth_rate_sd: np.ndarray, n_viable: np.ndarray) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        return growth_rate_sd / np.sqrt(n_viable)


def load(sweep: str, model_id: str) -> GrowthRateSweep | None:
    """One sweep ("complexity", "richness" or "joint"); None if its file is not computed.

    Parameters
    ----------
    sweep : str
        "complexity", "richness" or "joint".
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    GrowthRateSweep or None
        The figure's data for one model, read from the data folder.
    """
    try:
        data = np.load(paths.data(FILES[(sweep, model_id)]))
    except FileNotFoundError:
        return None
    grid_key = {"complexity": "phis_mu", "richness": "fs", "joint": "phi_vals"}[sweep]
    joint = sweep == "joint"
    return GrowthRateSweep(
        sweep=sweep, model_id=model_id, grid=data[grid_key],
        richness_grid=data["f_vals"] if joint else None,
        mean_growth_rate=data["mu_bar"], growth_rate_sem=_sem(data["mu_std"], data["n_viable"]),
        n_viable=data["n_viable"], n_reps=int(data["n_reps"]),
        critical_points=None if joint else load_critical_points(sweep, model_id))


def report(result: GrowthRateSweep) -> str:
    """Joint: mu-bar range and viable cells. Line sweeps: critical point and first viable x.

    Parameters
    ----------
    result : GrowthRateSweep
        Output of `load`.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    if result.sweep == "joint":
        return (f"{result.model_id} joint: {result.n_reps} reps, grid {len(result.richness_grid)} f x "
                f"{len(result.grid)} phi; mu-bar in [{np.nanmin(result.mean_growth_rate):.3f}, "
                f"{np.nanmax(result.mean_growth_rate):.3f}], "
                f"{(result.n_viable > 0).mean():.0%} of cells have a viable replicate")
    first = result.first_viable()
    critical = result.critical_points
    return (f"{result.model_id} {result.sweep}: {result.n_reps} reps; FBA critical point = "
            f"{critical.mean():.4f} +/- {critical.std(ddof=1):.4f} (SD, {len(critical)} reps); "
            f"first viable x = {result.grid[first]:.4f} "
            f"(mu-bar {result.mean_growth_rate[first]:.3f}, n_viable {result.n_viable[first]}); "
            f"max SEM {np.nanmax(result.growth_rate_sem):.3f}")


# ---------------------------------------------------------------- panels
def _missing(ax: Axes, sweep: str, model_id: str) -> None:
    ax.text(0.5, 0.5, f"not computed yet:\npercfba.run mu --model {model_id}\n--along {sweep}",
            transform=ax.transAxes, ha="center", va="center", fontsize="small", color="0.4")


def panel_line(ax: Axes, result: GrowthRateSweep | None, sweep: str, model_id: str,
               legend: bool = True) -> None:
    """(a, b) mu-bar +/- SEM against phi (complexity) or f (richness), FBA critical point.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : GrowthRateSweep or None
        Output of `load`.
    sweep : str
        "complexity", "richness" or "joint".
    model_id : str
        "textbook" or "iML1515".
    legend : bool, default True
        Draw a legend inside the panel.
    """
    xlabel, xlim = ((style.LABEL["phi"], XLIM_COMPLEXITY[model_id]) if sweep == "complexity"
                    else (style.LABEL["f"], (0, 1)))
    ax.set(xlim=xlim, ylim=(-0.02, 1.08), xlabel=xlabel)
    ax.axhline(1, color="k", lw=.6)
    if result is None:
        _missing(ax, sweep, model_id)
        return
    # mu-bar is NaN where no replicate grows; draw those points as 0 growth
    mean_growth_rate = np.nan_to_num(result.mean_growth_rate, nan=0.0)

    critical = result.critical_points
    symbol = r"\phi^*" if sweep == "complexity" else r"f^*"
    ax.axvspan(critical.mean() - critical.std(ddof=1), critical.mean() + critical.std(ddof=1),
               color=style.C["fba"], alpha=0.12, lw=0)
    ax.axvline(critical.mean(), color=style.C["fba"], lw=1, ls="--",
               label=rf"FBA $\langle {symbol} \rangle \pm$ SD")

    ax.fill_between(result.grid, mean_growth_rate - result.growth_rate_sem,
                    mean_growth_rate + result.growth_rate_sem, color=style.C["mu"], lw=1, alpha=0.2)
    ax.plot(result.grid, mean_growth_rate, color=style.C["mu"], lw=1,
            label=r"$\bar\mu \pm$ SEM (viable only)")
    if legend:
        ax.legend(loc="lower right")


def panel_map(ax: Axes, result: GrowthRateSweep | None, model_id: str) -> QuadMesh | None:
    """(c) mu-bar on the joint (phi, f) grid; cells with no viable replicate count as 0.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : GrowthRateSweep or None
        Output of `load`.
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    QuadMesh or None
        The heat map, for the colorbar.
    """
    ax.set(xlabel=style.LABEL["phi"], ylabel=style.LABEL["f"])
    if result is None:
        _missing(ax, "joint", model_id)
        return None
    mean_growth_rate = result.mean_growth_rate.copy()
    mean_growth_rate[result.n_viable == 0] = 0
    return ax.pcolormesh(result.grid, result.richness_grid, mean_growth_rate, shading="nearest",
                         cmap=style.SEQ_CMAP, norm=MU_NORM, rasterized=True)


def plot(axes, legend: bool = False) -> list[GrowthRateSweep | None]:
    """Rows = models, columns = SWEEPS. Returns the loaded sweeps (None = not computed).

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.
    legend : bool, default False
        Draw a legend inside the panel.

    Returns
    -------
    list[GrowthRateSweep | None]
        The results drawn.
    """
    results = []
    for row, model_id in enumerate(MODELS):
        for col, sweep in enumerate(SWEEPS):
            result = load(sweep, model_id)
            results.append(result)
            if sweep == "joint":
                panel_map(axes[row, col], result, model_id)
            else:
                panel_line(axes[row, col], result, sweep, model_id, legend=legend)
        axes[row, 0].set_ylabel(MU_LABEL)
        axes[row, 1].set_ylabel(MU_LABEL)
    return results


def make(target: str = "paper") -> Figure:
    """The full figure, with row headers, legends under the line columns and one colorbar.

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
    fig, axes = plt.subplots(2, 3, figsize=style.size("paper_full", aspect=0.62),
                             layout="constrained")
    for result in plot(axes):
        if result is not None:
            print(report(result))
    style.panel_labels(axes.flat, x=-0.22)
    for row, model_id in enumerate(MODELS):
        axes[row, 0].text(-0.02, 1.02, style.MODEL_LABEL[model_id],
                          transform=axes[row, 0].transAxes, ha="left", va="bottom")
    for col in range(2):   # one legend under each line-plot column
        if axes[-1, col].get_legend_handles_labels()[0]:
            style.legend_below(axes[-1, col])
    mappable = plt.cm.ScalarMappable(norm=MU_NORM, cmap=style.SEQ_CMAP)
    colorbar = fig.colorbar(mappable, ax=axes[:, 2], shrink=0.9, aspect=30)
    colorbar.set_label(MU_LABEL + " (viable only)")
    return fig


def summary() -> dict[str, float]:
    """First viable x and mu-bar there (complexity, richness); mu-bar range (joint), per model.

    Returns
    -------
    dict[str, float]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    out = {}
    for model_id in MODELS:
        slug = style.MODEL_SLUG[model_id]
        for sweep in SWEEPS:
            result = load(sweep, model_id)
            if result is None:
                continue
            key = f"{slug}.{sweep}"
            if sweep == "joint":
                out.update({
                    f"{key}.mu_min": float(np.nanmin(result.mean_growth_rate)),
                    f"{key}.pct_cells_viable": float(100 * (result.n_viable > 0).mean())})
            else:
                first = result.first_viable()
                out.update({f"{key}.first_viable_x": float(result.grid[first]),
                            f"{key}.mu_first_viable": float(result.mean_growth_rate[first])})
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "figA3_growth_rate", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
