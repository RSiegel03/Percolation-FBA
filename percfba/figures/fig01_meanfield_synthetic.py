"""Fig. 1 (fig:analytical_mdl): mean-field AND-OR model on synthetic degree distributions.

Reads nothing: the inputs are the synthetic pmfs below, and the mean-field fixed point
(percfba.meanfield, paper Sec. 3.2) is cheap enough to compute here. Writes
out/paper/fig01_meanfield_synthetic.{pdf,png} through main().

Parameters (the ECcore notebook's cell A3):
  substrates per reaction  [0, .3, .5, .2]  (SYNTHETIC_SUB_PMF)
  producers per metabolite Zipf(alpha, n = 50), alpha = 0.5, 1.0, 1.5, 2.0, no p0 spike
  supplied fraction        f = 0.05, 0.10, 0.15;  k = 20 independent precursors

Panels:
  (a) fixed point S(phi)       colour = alpha, line style = f
  (b) P_grow ~ S^k, k = 20
  (c) S over (phi, f) for alpha = 1.5
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.collections import QuadMesh
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from scipy.stats import zipfian

from percfba import style
from percfba.meanfield import SYNTHETIC_SUB_PMF, Curve, solve, complexity_curve, pgf

N_PRECURSORS = 20                              # k: independent biomass precursors
N_ZIPF = 50                                    # largest number of producers per metabolite
ZIPF_ALPHAS = [0.5, 1.0, 1.5, 2.0]
SUPPLY_STYLES = [(0.05, ":"), (0.10, "--"), (0.15, "-")]   # (f, line style): small dotted, high solid
MAP_ALPHA = 1.5                                # Zipf exponent of the (phi, f) map
COMPLEXITY_GRID = np.linspace(0, 1, 401)
MAP_COMPLEXITY_GRID, MAP_SUPPLY_GRID = np.linspace(0, 1, 101), np.linspace(0, 0.3, 61)

# alpha is ordered, so an ordered ramp (dark -> light = flat -> steep Zipf tail).
# plasma, cut before its pale yellow end; no other figure uses it, so it never
# collides with FBA C0 / mean-field C3, and it is distinct from the viridis map in (c).
ALPHA_COLOR = dict(zip(ZIPF_ALPHAS, plt.cm.plasma(np.linspace(0.0, 0.78, len(ZIPF_ALPHAS)))))


@dataclass
class SyntheticCurves:
    """Mean-field results for every (alpha, f) pair and the (phi, f) map.

    Attributes
    ----------
    curves : dict[tuple[float, float], Curve]
        (alpha, f) -> Curve: S on COMPLEXITY_GRID and its steepest point phi_c.
    producible_map : numpy.ndarray
        S for alpha = MAP_ALPHA, shape (len(MAP_SUPPLY_GRID), len(MAP_COMPLEXITY_GRID)).
    """
    curves: dict[tuple[float, float], Curve]
    producible_map: np.ndarray


def inputs() -> list:
    """No cached files: the figure is computed from synthetic pmfs.

    Returns
    -------
    list
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return []


def zipf_producer_pmf(alpha: float) -> np.ndarray:
    """Producer pmf Zipf(alpha, N_ZIPF), indexed by K = 0..N_ZIPF (P(K = 0) = 0).

    Parameters
    ----------
    alpha : float
        Zipf exponent.

    Returns
    -------
    numpy.ndarray
        pmf, shape (N_ZIPF + 1,).
    """
    return zipfian.pmf(np.arange(N_ZIPF + 1), alpha, N_ZIPF)


def load() -> SyntheticCurves:
    """Solve the mean-field fixed point for every curve and for the (phi, f) map.

    Returns
    -------
    SyntheticCurves
        The figure's data for one model, read from the data folder.
    """
    curves = {}
    for alpha in ZIPF_ALPHAS:
        for supplied, _ in SUPPLY_STYLES:
            curves[alpha, supplied] = complexity_curve(COMPLEXITY_GRID, supplied, SYNTHETIC_SUB_PMF,
                                                       zipf_producer_pmf(alpha))
    G_R, G_M = pgf(SYNTHETIC_SUB_PMF), pgf(zipf_producer_pmf(MAP_ALPHA))
    producible_map = np.array([[solve(complexity, supplied, G_R, G_M)[0]
                                for complexity in MAP_COMPLEXITY_GRID]
                               for supplied in MAP_SUPPLY_GRID])
    return SyntheticCurves(curves, producible_map)


def report(result: SyntheticCurves) -> str:
    """Table of mean producers, S(1), S^k(1) and phi_c for every (alpha, f).

    Parameters
    ----------
    result : SyntheticCurves
        Output of `load`.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    lines = [f"substrate pmf {SYNTHETIC_SUB_PMF.tolist()}, Zipf n = {N_ZIPF}, k = {N_PRECURSORS}",
             "  alpha     f   mean K   S(phi=1)   S^k(phi=1)   phi_c (steepest S)"]
    for (alpha, supplied), (S, phi_c) in result.curves.items():
        mean_producers = np.dot(np.arange(N_ZIPF + 1), zipf_producer_pmf(alpha))
        lines.append(f"  {alpha:5.1f}  {supplied:4.2f}  {mean_producers:7.2f}   {S[-1]:8.3f}   "
                     f"{S[-1] ** N_PRECURSORS:10.3g}"
                     f"   {'none' if phi_c is None else f'{phi_c:.3f}'}")
    return "\n".join(lines)


# ---------------------------------------------------------------- legends
def alpha_handles() -> list[Line2D]:
    """Legend entries: one colour per Zipf exponent alpha.

    Returns
    -------
    list[Line2D]
        Legend handles.
    """
    return [Line2D([], [], color=ALPHA_COLOR[a], label=rf"$\alpha$ = {a}") for a in ZIPF_ALPHAS]


def supply_handles() -> list[Line2D]:
    """Legend entries: one line style per supplied fraction f.

    Returns
    -------
    list[Line2D]
        Legend handles.
    """
    return [Line2D([], [], color="0.25", ls=ls, label=f"$f$ = {f:.2f}") for f, ls in SUPPLY_STYLES]


# ---------------------------------------------------------------- panels
def panel_producible(ax: Axes, result: SyntheticCurves, legend: bool | str = True) -> None:
    """(a) S(phi), one line per (alpha, f).

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : SyntheticCurves
        Output of `load`.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    for (alpha, supplied), (S, _) in result.curves.items():
        ax.plot(COMPLEXITY_GRID, S, color=ALPHA_COLOR[alpha], ls=dict(SUPPLY_STYLES)[supplied])
    ax.set(xlim=(0, 1), ylim=(0, 1.02), xlabel=style.LABEL["phi"], ylabel=style.LABEL["S"])
    style.legend(ax, legend, "upper left", ncol_below=2, handles=alpha_handles(),
                 title=r"producers $\sim$ Zipf($\alpha$)")


def panel_viability(ax: Axes, result: SyntheticCurves, legend: bool | str = True) -> None:
    """(b) P_grow ~ S^k, one line per (alpha, f).

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : SyntheticCurves
        Output of `load`.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    for (alpha, supplied), (S, _) in result.curves.items():
        ax.plot(COMPLEXITY_GRID, S ** N_PRECURSORS, color=ALPHA_COLOR[alpha],
                ls=dict(SUPPLY_STYLES)[supplied])
    ax.set(xlim=(0, 1), ylim=(-0.02, 1.02), xlabel=style.LABEL["phi"],
           ylabel=r"$P_{\rm grow} \approx S^k$")
    style.note(ax, rf"$k$ = {N_PRECURSORS}")
    style.legend(ax, legend, "upper left", ncol_below=2, handles=supply_handles(), title="richness")


def panel_map(ax: Axes, result: SyntheticCurves) -> QuadMesh:
    """(c) S over (phi, f) for alpha = MAP_ALPHA; returns the mesh for the colorbar.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : SyntheticCurves
        Output of `load`.

    Returns
    -------
    QuadMesh
        The heat map, for the colorbar.
    """
    mesh = ax.pcolormesh(MAP_COMPLEXITY_GRID, MAP_SUPPLY_GRID, result.producible_map,
                         shading="auto", cmap=style.SEQ_CMAP, vmin=0, vmax=1, rasterized=True)
    ax.set(xlabel=style.LABEL["phi"], ylabel=style.LABEL["f"])
    style.note(ax, rf"$\alpha$ = {MAP_ALPHA}", color="w")
    return mesh


def plot(axes, legend: bool | str = "below") -> tuple[SyntheticCurves, QuadMesh]:
    """Draw the three panels into a row of axes. Returns the results and the map's mesh.

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.
    legend : bool or "below", default 'below'
        True: a legend inside the panel; "below": under it; False: no legend.

    Returns
    -------
    tuple[SyntheticCurves, QuadMesh]
        The results drawn.
    """
    result = load()
    panel_producible(axes[0], result, legend)
    panel_viability(axes[1], result, legend)
    mesh = panel_map(axes[2], result)
    return result, mesh


def make(target: str = "paper") -> Figure:
    """The full figure, with panel letters and the colorbar of (c).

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
    fig, axes = plt.subplots(1, 3, figsize=style.size("paper_full", aspect=0.36),
                             layout="constrained")
    result, mesh = plot(axes)
    print(report(result))
    style.panel_labels(axes, x=-0.22)
    fig.colorbar(mesh, ax=axes[2], label=style.LABEL["S"], aspect=25)
    return fig


def summary() -> dict[str, float | None]:
    """phi_c (steepest S, None = no interior jump) and S(phi=1) for each (alpha, f).

    Returns
    -------
    dict[str, float | None]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    out = {}
    for (alpha, supplied), (S, phi_c) in load().curves.items():
        key = f"alpha{alpha:g}_f{supplied:g}"
        out[f"{key}.phi_c"], out[f"{key}.S_at_1"] = phi_c, float(S[-1])
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "fig01_meanfield_synthetic", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
