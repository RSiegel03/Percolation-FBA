"""Fig. 0 (fig:base_structure): the bipartite network of each model, drawn as a whole (U7).

Rows of one figure: (a) E. coli core, (b) iML1515. Nodes are coloured by class
  metabolite        blue
  internal reaction grey (reversible reactions are two nodes, _fwd and _rev)
  exchange reaction purple (the network's inputs and outputs; fig07's "source" colour)
  biomass objective yellow star (as in fig07)
and sized by a minimum area plus a part proportional to log(1 + total degree). Edges are the directed substrate -> reaction -> product
pairs, drawn without arrows.

Reads only the real-network layout of data/random_structure_<model>.npz (keys nodes,
is_reaction, real_pos, real_edges, real_objective), which `python -m percfba.run
random-structure --model <model> --layout` writes; the iML1515 layout is the one fig07 draws.
Layout: percfba.randomize.distributed_spring_layout, seed 42, 50 iterations. No cobra, no FBA.
Writes out/paper/fig00_base_structure.{pdf,png} through main().
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from percfba import style, paths

MODELS = ["textbook", "iML1515"]
METABOLITE_COLOR, REACTION_COLOR, EXCHANGE_COLOR = "#2c7fb8", "0.55", "#7b3294"
OBJECTIVE_STYLE = dict(marker="*", c="#ffd92f", edgecolors="#222", linewidths=0.5, zorder=10)
# per model: (minimum node area and area per log(1 + k), both pt^2; edge alpha, edge width,
# star area)
DRAW = {"textbook": (3.0, 4.0, 0.30, 0.35, 90), "iML1515": (0.8, 0.9, 0.04, 0.15, 60)}


@dataclass
class BaseNetwork:
    """The real network of one model, as laid out for drawing.

    Attributes
    ----------
    model_id : str
        "textbook" or "iML1515".
    names : numpy.ndarray
        Node ids, shape (n_nodes,).
    position : numpy.ndarray
        Node coordinates, shape (n_nodes, 2).
    edges : numpy.ndarray
        Directed edges as (from, to) node indices, shape (n_edges, 2).
    is_reaction : numpy.ndarray
        True for reaction nodes, shape (n_nodes,).
    is_exchange : numpy.ndarray
        True for exchange reactions (id starts with EX_), shape (n_nodes,).
    is_objective : numpy.ndarray
        True for the biomass reaction, shape (n_nodes,).
    """
    model_id: str
    names: np.ndarray
    position: np.ndarray
    edges: np.ndarray
    is_reaction: np.ndarray
    is_exchange: np.ndarray
    is_objective: np.ndarray

    @property
    def degree(self) -> np.ndarray:
        """Total (in + out) degree of every node."""
        return np.bincount(self.edges.ravel(), minlength=len(self.names))

    @property
    def classes(self) -> dict[str, np.ndarray]:
        """Node masks: metabolite, internal reaction, exchange reaction, biomass objective."""
        internal = self.is_reaction & ~self.is_exchange & ~self.is_objective
        return {"metabolite": ~self.is_reaction, "internal reaction": internal,
                "exchange reaction": self.is_exchange, "biomass objective": self.is_objective}


def inputs() -> list[Path]:
    """Data files the figure reads.

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return [paths.data(f"random_structure_{model_id}.npz") for model_id in MODELS]


def load(model_id: str) -> BaseNetwork:
    """The real-network layout of one model ("textbook" or "iML1515").

    Parameters
    ----------
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    BaseNetwork
        The figure's data for one model, read from the data folder.
    """
    data = np.load(paths.data(f"random_structure_{model_id}.npz"))
    names, is_reaction = data["nodes"].astype(str), data["is_reaction"].astype(bool)
    return BaseNetwork(model_id=model_id, names=names, position=data["real_pos"],
                       edges=data["real_edges"], is_reaction=is_reaction,
                       is_exchange=is_reaction & np.char.startswith(names, "EX_"),
                       is_objective=data["real_objective"].astype(bool))


def report(network: BaseNetwork) -> str:
    """Node and edge counts by class (the caption numbers).

    Parameters
    ----------
    network : BaseNetwork
        Output of `load`.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    counts = ", ".join(f"{name} {int(mask.sum()):,}" for name, mask in network.classes.items())
    return (f"{network.model_id}: {len(network.names):,} nodes, {len(network.edges):,} edges | "
            f"{counts} | max degree {int(network.degree.max())}")


# ---------------------------------------------------------------- panels
def class_handles() -> list[Line2D]:
    """Legend entries for the node classes.

    Returns
    -------
    list[Line2D]
        Legend handles.
    """
    dot = dict(ls="", marker="o", ms=4.5, mec="none")
    return [Line2D([], [], mfc=METABOLITE_COLOR, label="metabolite", **dot),
            Line2D([], [], mfc=REACTION_COLOR, label="internal reaction", **dot),
            Line2D([], [], mfc=EXCHANGE_COLOR, label="exchange reaction", **dot),
            Line2D([], [], ls="", marker="*", ms=7, mfc=OBJECTIVE_STYLE["c"], mec="#222",
                   mew=0.5, label="biomass objective")]


def panel_network(ax: Axes, network: BaseNetwork) -> None:
    """All nodes and edges of one model; node area = minimum + scale * log(1 + degree).

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    network : BaseNetwork
        Output of `load`.
    """
    min_area, area_scale, edge_alpha, edge_width, star_area = DRAW[network.model_id]
    ax.add_collection(LineCollection(network.position[network.edges], colors="0.4",
                                     alpha=edge_alpha, linewidths=edge_width, zorder=1,
                                     rasterized=True))
    area = min_area + area_scale * np.log1p(network.degree)        # pt^2
    for color, mask, zorder in [(REACTION_COLOR, network.classes["internal reaction"], 2),
                                (METABOLITE_COLOR, network.classes["metabolite"], 3),
                                (EXCHANGE_COLOR, network.is_exchange, 4)]:
        points = network.position[mask]
        ax.scatter(points[:, 0], points[:, 1], s=area[mask], c=color, alpha=0.85,
                   linewidths=0, zorder=zorder, rasterized=True)
    star = network.position[network.is_objective]
    ax.scatter(star[:, 0], star[:, 1], s=star_area, **OBJECTIVE_STYLE)
    _frame(ax, network)


def _frame(ax: Axes, network: BaseNetwork) -> None:
    """Equal-aspect frame around the layout, axes hidden, counts underneath."""
    pad = 0.04 * np.ptp(network.position, axis=0).max()
    low, high = network.position.min(0) - pad, network.position.max(0) + pad
    ax.set(xlim=(low[0], high[0]), ylim=(low[1], high[1]), aspect="equal")
    ax.axis("off")
    ax.text(0.5, -0.01, f"{len(network.names):,} nodes, {len(network.edges):,} edges",
            transform=ax.transAxes, ha="center", va="top")


def plot(axes) -> list[BaseNetwork]:
    """One model per axes (core, iML1515); returns the loaded networks.

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.

    Returns
    -------
    list[BaseNetwork]
        The results drawn.
    """
    networks = [load(model_id) for model_id in MODELS]
    for ax, network in zip(axes, networks):
        panel_network(ax, network)
    return networks


def make(target: str = "paper") -> Figure:
    """Both networks side by side, model names as headers, one legend underneath.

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
    fig, axes = plt.subplots(1, 2, figsize=style.size("paper_full", aspect=0.5),
                             layout="constrained")
    for network in plot(axes):
        print(report(network))
    style.panel_labels(axes, x=0.0)
    for ax, model_id in zip(axes, MODELS):
        ax.text(0.07, 1.02, style.MODEL_LABEL[model_id], transform=ax.transAxes,
                ha="left", va="bottom")
    fig.legend(handles=class_handles(), loc="outside lower center", ncol=4, frameon=False)
    return fig


def summary() -> dict[str, int]:
    """Node counts by class, per model (total nodes and edges are network.n_nodes/n_edges:
    repeating them here would rename those macros).

    Returns
    -------
    dict[str, int]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    out = {}
    for model_id in MODELS:
        network, slug = load(model_id), style.MODEL_SLUG[model_id]
        out.update({f"{slug}.n_{name.replace(' ', '_')}": int(mask.sum())
                    for name, mask in network.classes.items()})
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "fig00_base_structure", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
