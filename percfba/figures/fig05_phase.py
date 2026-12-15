"""Fig. 5 (fig:phase): joint (complexity phi, richness f) phase diagram.

Reads only data/joint_<model>.npz (`percfba.run joint`); no FBA is run here. Writes
out/paper/fig05_phase.{pdf,png} through main() (fig05_phase_full with --full).

Rows: E. coli core (full grid), iML1515 (zoomed grid phi in [0.95, 1], f in [0.6, 1];
the full-range iML grid is one colour outside the last 2% of phi, so it is left out
by default; ROWS_FULL keeps it as a third row). Columns: FBA P_grow, mean-field S^k.
One shared LogNorm colour scale (style.pgrow_norm) and one colorbar.
"""
from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.collections import QuadMesh
from matplotlib.figure import Figure

from percfba import style, paths

# (row key, model id, data file); the row key is the values.json key
ROWS = [("core", "textbook", "joint_textbook.npz"),
        ("iml_zoom", "iML1515", "joint_iML1515_zoomed.npz")]
ROWS_FULL = [ROWS[0], ("iml", "iML1515", "joint_iML1515.npz"), ROWS[1]]
# (PhaseGrid field drawn, column header)
COLUMNS = [("p_grow", "FBA"), ("p_grow_meanfield", r"mean-field $S^k$")]


@dataclass
class PhaseGrid:
    """One joint sweep: growth on a (richness, complexity) grid.

    Attributes
    ----------
    key : str
        Row key, e.g. "core" or "iml_zoom".
    model_id : str
        "textbook" or "iML1515".
    richness_grid : numpy.ndarray
        f values, shape (n_f,).
    complexity_grid : numpy.ndarray
        phi values, shape (n_phi,).
    p_grow : numpy.ndarray
        FBA P_grow, shape (n_f, n_phi).
    p_grow_meanfield : numpy.ndarray
        Mean-field S^k, shape (n_f, n_phi).
    """
    key: str
    model_id: str
    richness_grid: np.ndarray
    complexity_grid: np.ndarray
    p_grow: np.ndarray
    p_grow_meanfield: np.ndarray

    def growth_onset(self) -> tuple[float, float]:
        """Smallest f and smallest phi at which FBA P_grow > 0 (NaN if nothing grows).

        Returns
        -------
        f_min : float
            Smallest grid f and phi with P_grow > 0.
        phi_min : float
            Smallest grid f and phi with P_grow > 0.
        """
        grows = self.p_grow > 0
        if not grows.any():
            return np.nan, np.nan
        return (self.richness_grid[grows.any(axis=1)].min(),
                self.complexity_grid[grows.any(axis=0)].min())


def inputs(rows: list[tuple[str, str, str]] = ROWS) -> list[Path]:
    """Data files the figure reads.

    Parameters
    ----------
    rows : list of tuple of str, default ROWS
        Phase grids, one row each: (values key, model id, data file name).

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return [paths.data(file_name) for _, _, file_name in rows]


def load(key: str, model_id: str, file_name: str) -> PhaseGrid:
    """One row of ROWS / ROWS_FULL as a PhaseGrid.

    Parameters
    ----------
    key : str
        Values key of the row, e.g. "core" or "iml_zoom".
    model_id : str
        "textbook" or "iML1515".
    file_name : str
        joint_<model>.npz file in the data folder.

    Returns
    -------
    PhaseGrid
        The figure's data for one model, read from the data folder.
    """
    data = np.load(paths.data(file_name))
    return PhaseGrid(key=key, model_id=model_id, richness_grid=data["f_vals"],
                     complexity_grid=data["phi_vals"], p_grow=data["viable"],
                     p_grow_meanfield=data["mf"])


def report(result: PhaseGrid) -> str:
    """Grid ranges, growth onset, P_grow(1, 1) and the range of S^k.

    Parameters
    ----------
    result : PhaseGrid
        Output of `load`.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    f, phi = result.richness_grid, result.complexity_grid
    f_min, phi_min = result.growth_onset()
    return (f"{result.key}: grid {len(f)} f x {len(phi)} phi, f in [{f[0]:.2f}, {f[-1]:.2f}], "
            f"phi in [{phi[0]:.2f}, {phi[-1]:.2f}]; FBA P_grow > 0 needs f >= {f_min:.3f} "
            f"and phi >= {phi_min:.3f}; P_grow(1,1) = {result.p_grow[-1, -1]:.2f}; "
            f"max mean-field S^k = {result.p_grow_meanfield.max():.3g} "
            f"(min {result.p_grow_meanfield.min():.2g})")


# ---------------------------------------------------------------- panel
def panel_map(ax: Axes, result: PhaseGrid, field: str = "p_grow") -> QuadMesh:
    """One phase map of `field` ("p_grow" or "p_grow_meanfield"). Returns the mesh.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : PhaseGrid
        Output of `load`.
    field : str, default 'p_grow'
        "p_grow" (FBA) or "p_grow_meanfield" (mean-field S^k).

    Returns
    -------
    QuadMesh
        The heat map, for the colorbar.
    """
    norm = style.pgrow_norm()
    values = np.clip(getattr(result, field), norm.vmin, norm.vmax)  # log scale would mask zeros
    mesh = ax.pcolormesh(result.complexity_grid, result.richness_grid, values, shading="nearest",
                         cmap=style.SEQ_CMAP, norm=norm, rasterized=True)
    ax.set(xlabel=style.LABEL["phi"], ylabel=style.LABEL["f"])
    return mesh


def plot(axes, rows: list[tuple[str, str, str]] = ROWS) -> tuple[list[PhaseGrid], QuadMesh]:
    """Rows = phase grids, columns = COLUMNS. Returns the results and the last mesh.

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.
    rows : list of tuple of str, default ROWS
        Phase grids, one row each: (values key, model id, data file name).

    Returns
    -------
    tuple[list[PhaseGrid], QuadMesh]
        The results drawn.
    """
    results = []
    for row, spec in enumerate(rows):
        result = load(*spec)
        results.append(result)
        for col, (field, _) in enumerate(COLUMNS):
            mesh = panel_map(axes[row, col], result, field)
    return results, mesh


def make(target: str = "paper", rows: list[tuple[str, str, str]] = ROWS) -> Figure:
    """The full figure, with panel headers, panel letters and one colorbar.

    Parameters
    ----------
    target : str, default 'paper'
        Style target for `style.use` and `style.size` ("paper").
    rows : list of tuple of str, default ROWS
        Phase grids, one row each: (values key, model id, data file name).

    Returns
    -------
    Figure
        The figure, not yet saved (see `main`).
    """
    style.use(target)
    fig, axes = plt.subplots(len(rows), 2,
                             figsize=style.size("paper_full", aspect=0.36 * len(rows)),
                             layout="constrained", squeeze=False)
    results, mesh = plot(axes, rows)
    for result in results:
        print(report(result))
    style.panel_labels(axes.flat, x=-0.16)
    for row, result in enumerate(results):
        for col, (_, header) in enumerate(COLUMNS):
            axes[row, col].text(-0.06, 1.02, f"{style.MODEL_LABEL[result.model_id]}, {header}",
                                transform=axes[row, col].transAxes, ha="left", va="bottom")
    colorbar = fig.colorbar(mesh, ax=axes, extend="min", shrink=0.9, aspect=30)
    colorbar.set_label(style.LABEL["pgrow"])
    return fig


def summary(rows: list[tuple[str, str, str]] = ROWS) -> dict[str, float]:
    """Smallest f and phi with FBA P_grow > 0, P_grow(1, 1) and max mean-field S^k, per row.

    Parameters
    ----------
    rows : list of tuple of str, default ROWS
        Phase grids, one row each: (values key, model id, data file name).

    Returns
    -------
    dict[str, float]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    out = {}
    for spec in rows:
        result = load(*spec)
        f_min, phi_min = result.growth_onset()
        out.update({f"{result.key}.f_min": float(f_min),
                    f"{result.key}.phi_min": float(phi_min),
                    f"{result.key}.P_grow_1_1": float(result.p_grow[-1, -1]),
                    f"{result.key}.mf_max": float(result.p_grow_meanfield.max())})
    return out


def main(argv: list[str] | None = None) -> None:
    """Render the paper figure and save it through style.save_fig.

    --full adds the full-range iML1515 row (a draft for comparison, not in the paper).

    Parameters
    ----------
    argv : list of str | None, default None
        Command-line arguments; defaults to sys.argv[1:].
    """
    full = "--full" in (sys.argv[1:] if argv is None else argv)
    rows = ROWS_FULL if full else ROWS
    fig = make("paper", rows)
    name = "fig05_phase_full" if full else "fig05_phase"
    for path in style.save_fig(fig, name, "paper", inputs=inputs(rows)):
        print("wrote", path)


if __name__ == "__main__":
    main()
