"""Fig. 7 (fig:random_structure): real vs one degree-preserving randomized iML1515.

Reads only data/random_structure_iML1515.npz, which
`python -m percfba.run random-structure --model iML1515 --layout` makes (fixed seeds,
saved layout); no FBA here, no networkx needed. Writes
out/paper/fig07_random_structure.{pdf,png} through main().

Columns: real network | randomized (seed 0). Rows:
  (a, b) flow zones: recycling core (SCC), source, sink, isolated
  (c, d) step-by-step reachability from the medium (+ ATP/H2O)
  (e, f) biomass precursors: produced / missing, with the blocked producer reactions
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

DATA_FILE = "random_structure_iML1515.npz"
NETWORKS = ["real", "rand"]   # key prefixes in the .npz and values.json
NETWORK_LABEL = {"real": r"real $i$ML1515", "rand": "degree-preserving randomized (seed 0)"}

# Node classes per row: (NetworkLayout mask field, color, alpha, marker size pt^2, zorder, label).
# Flow-zone colours avoid the green/orange/red that mean "grows / fails" in fig06.
ZONES = [
    ("zone_scc", "#9ecae1", 0.35, 0.8, 2, "recycling core (SCC)"),
    ("zone_source", "#7b3294", 0.85, 2.6, 4, "source (inputs only)"),
    ("zone_sink", "#e08214", 0.85, 2.6, 5, "sink (waste)"),
    ("zone_isolated", "0.15", 0.90, 3.2, 6, "isolated"),
]
REACH = [
    ("reach_reachable", "#a6bddb", 0.35, 0.8, 2, "reachable step by step"),
    ("reach_inputs", "#1b9e77", 0.72, 1.6, 3, "starting inputs\n(medium + ATP, H$_2$O)"),
    ("reach_stuck", "#e7298a", 0.90, 2.6, 5, "stuck in loops\n(needs a starter)"),
]
OBJECTIVE_STYLE = dict(marker="*", s=40, c="#ffd92f", edgecolors="#222", linewidths=0.5, zorder=10)
MADE_COLOR, MISSING_COLOR, BLOCKED_COLOR = style.C["grow"], style.C["fail_path"], "#9e9ac8"


@dataclass
class NetworkLayout:
    """One drawn network (real or randomized): layout, node classes and summary counts.

    Node masks are boolean arrays over the shared node list (shape (n_nodes,)); edges are
    (node, node) index pairs into it.

    Attributes
    ----------
    position : numpy.ndarray
        Node coordinates, shape (n_nodes, 2).
    edges : numpy.ndarray
        Undirected edges as node-index pairs, shape (n_edges, 2).
    zone_scc : numpy.ndarray
        Mask: largest strongly connected component.
    zone_source : numpy.ndarray
        Mask: nodes that reach the SCC.
    zone_sink : numpy.ndarray
        Mask: nodes the SCC reaches.
    zone_isolated : numpy.ndarray
        Mask: the rest.
    pct_scc : float
        Percent of nodes in the SCC.
    pct_source : float
        Percent of nodes in the source zone.
    pct_sink : float
        Percent of nodes in the sink zone.
    pct_isolated : float
        Percent of isolated nodes.
    reach_inputs : numpy.ndarray
        Mask: starting metabolites and exchange reactions of the expansion.
    reach_reachable : numpy.ndarray
        Mask: nodes reached later by network expansion.
    reach_stuck : numpy.ndarray
        Mask: nodes never reached.
    reach_pct : float
        Percent of metabolites reached.
    n_stuck_metabolites : int
        Metabolites never reached.
    objective : numpy.ndarray
        Mask: the biomass reaction.
    precursor_needed : numpy.ndarray
        Mask: biomass precursors.
    precursor_made : numpy.ndarray
        Mask: precursors that can be made (FBA, one at a time).
    precursor_missing : numpy.ndarray
        Mask: precursors that cannot be made.
    growth_reaction_active : numpy.ndarray
        Mask: internal reactions carrying flux at optimal growth.
    blocked_producer : numpy.ndarray
        Mask: producers of a missing precursor.
    growth : float
        FBA growth on all uptakes (1/h), 0 below the threshold.
    """
    position: np.ndarray            # (n_nodes, 2) layout coordinates
    edges: np.ndarray               # (n_edges, 2) node indices
    zone_scc: np.ndarray
    zone_source: np.ndarray
    zone_sink: np.ndarray
    zone_isolated: np.ndarray
    pct_scc: float
    pct_source: float
    pct_sink: float
    pct_isolated: float
    reach_inputs: np.ndarray
    reach_reachable: np.ndarray
    reach_stuck: np.ndarray
    reach_pct: float
    n_stuck_metabolites: int
    objective: np.ndarray           # the biomass reaction
    precursor_needed: np.ndarray
    precursor_made: np.ndarray
    precursor_missing: np.ndarray
    growth_reaction_active: np.ndarray
    blocked_producer: np.ndarray    # reactions that would produce a missing precursor
    growth: float                   # FBA growth rate, 1/h

    @property
    def degree(self) -> np.ndarray:
        """Total (in + out) degree of every node."""
        return np.bincount(self.edges.ravel(), minlength=len(self.position))

    @property
    def biomass_node(self) -> int:
        """Index of the biomass (objective) reaction node."""
        return int(np.flatnonzero(self.objective)[0])

    @property
    def n_precursors_reached(self) -> int:
        """Biomass precursors that network expansion reaches from the medium (+ ATP/H2O),
        counting the medium inputs themselves ("53 of 66" for the real iML1515)."""
        reached = (self.reach_reachable | self.reach_inputs).astype(bool)
        return int((self.precursor_needed.astype(bool) & reached).sum())


# NetworkLayout field -> .npz key suffix, where they differ
_DATA_KEY = {"position": "pos", "n_stuck_metabolites": "stuck_mets",
             "precursor_needed": "bio_needed", "precursor_made": "bio_made",
             "precursor_missing": "bio_missing", "growth_reaction_active": "bio_active",
             "blocked_producer": "bio_blocked"}


# ---------------------------------------------------------------- data
def inputs() -> list[Path]:
    """Data files the figure reads.

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return [paths.data(DATA_FILE)]


def load() -> tuple[np.ndarray, dict[str, NetworkLayout]]:
    """(node names, {"real" | "rand": NetworkLayout}).

    Returns
    -------
    tuple[numpy.ndarray, dict[str, NetworkLayout]]
        The figure's data for one model, read from the data folder.
    """
    data = np.load(paths.data(DATA_FILE))
    networks = {}
    for network in NETWORKS:
        fields = {name: data[f"{network}_{_DATA_KEY.get(name, name)}"]
                  for name in NetworkLayout.__dataclass_fields__}
        networks[network] = NetworkLayout(**fields)
    return data["nodes"], networks


def report(names: np.ndarray, networks: dict[str, NetworkLayout]) -> str:
    """Zones, reachability, precursor checks and growth of each network.

    Parameters
    ----------
    names : numpy.ndarray
        Node ids, indexed like the layout arrays.
    networks : dict[str, NetworkLayout]
        "real" and "rand" -> NetworkLayout.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    lines = []
    for network in NETWORKS:
        layout = networks[network]
        made, needed = int(layout.precursor_made.sum()), int(layout.precursor_needed.sum())
        reached = layout.n_precursors_reached
        missing = ", ".join(names[layout.precursor_missing]) or "none"
        lines.append(
            f"{network}: SCC {layout.pct_scc:.1f}%, source {layout.pct_source:.1f}%, "
            f"sink {layout.pct_sink:.1f}%, isolated {layout.pct_isolated:.1f}% | "
            f"reachable {float(layout.reach_pct):.1f}%, "
            f"stuck {int(layout.n_stuck_metabolites)} metabolites | precursors reached {reached} of "
            f"{needed} by network expansion, made {made}/{needed} by FBA, "
            f"missing: {missing} | growth {float(layout.growth):.1f}")
    return "\n".join(lines)


# ---------------------------------------------------------------- drawing helpers
def _edges(ax: Axes, layout: NetworkLayout, selected, color: str, alpha: float, lw: float) -> None:
    ax.add_collection(LineCollection(layout.position[layout.edges[selected]], colors=color,
                                     alpha=alpha, linewidths=lw, zorder=1, rasterized=True))


def _nodes(ax: Axes, layout: NetworkLayout, mask: np.ndarray, color: str, alpha: float,
           size: float, zorder: float, **kw) -> None:
    points = layout.position[mask]
    if len(points):
        ax.scatter(points[:, 0], points[:, 1], s=size, c=color, alpha=alpha, linewidths=0,
                   zorder=zorder, rasterized=True, **kw)


def _frame(ax: Axes, layout: NetworkLayout, caption: str) -> None:
    """Equal-aspect frame around the layout, axes hidden, caption underneath."""
    pad = 0.04 * np.ptp(layout.position, axis=0).max()
    low, high = layout.position.min(0) - pad, layout.position.max(0) + pad
    ax.set(xlim=(low[0], high[0]), ylim=(low[1], high[1]), aspect="equal")
    ax.axis("off")
    ax.text(0.5, -0.01, caption, transform=ax.transAxes, ha="center", va="top", fontsize=6.5)


def _legend_axis(ax: Axes, title: str, handles: list[Line2D]) -> None:
    ax.axis("off")
    ax.legend(handles=handles, title=title, loc="center left", frameon=False,
              handletextpad=0.3, labelspacing=0.6, alignment="left")


def _dot(label: str, color: str, marker: str = "o", ms: float = 4.5, **kw) -> Line2D:
    return Line2D([], [], ls="", marker=marker, ms=ms, mfc=color, mec=kw.pop("mec", "none"),
                  label=label, **kw)


OBJECTIVE_HANDLE = _dot("biomass objective", OBJECTIVE_STYLE["c"], marker="*", ms=7,
                        mec="#222", mew=0.5)


# ---------------------------------------------------------------- panels
def panel_zones(ax: Axes, layout: NetworkLayout) -> None:
    """(a, b) flow zones; edges touching a peripheral node are drawn darker.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    layout : NetworkLayout
        One network ("real" or "rand") from `load`.
    """
    peripheral = layout.zone_source | layout.zone_sink | layout.zone_isolated
    touches = peripheral[layout.edges].any(1)
    _edges(ax, layout, ~touches, "#b0b0b0", 0.02, 0.15)
    _edges(ax, layout, touches, "#555555", 0.14, 0.3)
    for field, color, alpha, size, zorder, _ in ZONES:
        _nodes(ax, layout, getattr(layout, field), color, alpha, size, zorder)
    _frame(ax, layout, f"SCC {layout.pct_scc:.1f}% · source {layout.pct_source:.1f}% · "
                       f"sink {layout.pct_sink:.1f}% · isolated {layout.pct_isolated:.1f}%")


def panel_reach(ax: Axes, layout: NetworkLayout) -> None:
    """(c, d) reachability; edges touching a low-degree node (<= 4) are drawn darker.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    layout : NetworkLayout
        One network ("real" or "rand") from `load`.
    """
    peripheral = layout.degree <= 4
    touches = peripheral[layout.edges].any(1)
    _edges(ax, layout, ~touches, "#b0b0b0", 0.02, 0.15)
    _edges(ax, layout, touches, "#555555", 0.10, 0.26)
    for field, color, alpha, size, zorder, _ in REACH:
        _nodes(ax, layout, getattr(layout, field), color, alpha, size, zorder)
    biomass_x, biomass_y = layout.position[layout.biomass_node]
    ax.scatter([biomass_x], [biomass_y], **OBJECTIVE_STYLE)
    _frame(ax, layout, f"reachable {float(layout.reach_pct):.1f}% · "
                       f"stuck in loops: {int(layout.n_stuck_metabolites)} metabolites")


def _label_missing(ax: Axes, layout: NetworkLayout, missing: np.ndarray, names: np.ndarray) -> None:
    """Name tags for up to five missing precursors, pushed outward from the biomass node."""
    position, biomass = layout.position, layout.biomass_node
    for i, node in enumerate(missing[:5]):
        u = position[node] - position[biomass]
        u /= max(np.hypot(*u), 1e-6)
        ax.annotate(names[node], position[node],
                    xytext=(22 * u[0] - 8 * i * u[1], 18 * u[1] + 8 * i * u[0]),
                    textcoords="offset points", ha="left" if u[0] >= 0 else "right", va="center",
                    fontsize=6.5, family="monospace", color="#99000d", zorder=11,
                    bbox=dict(boxstyle="round,pad=0.15", fc="#fff5f0", ec=MISSING_COLOR, lw=0.4),
                    arrowprops=dict(arrowstyle="-", color=MISSING_COLOR, lw=0.5, shrinkA=0,
                                    shrinkB=2))


def panel_biomass(ax: Axes, layout: NetworkLayout, names: np.ndarray) -> None:
    """(e, f) precursors made / missing, with the blocked producers of each missing one.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    layout : NetworkLayout
        One network ("real" or "rand") from `load`.
    names : numpy.ndarray
        Node ids, indexed like the layout arrays.
    """
    position, biomass, edges = layout.position, layout.biomass_node, layout.edges
    _edges(ax, layout, slice(None), "#cccccc", 0.015, 0.15)
    background = ~(layout.precursor_needed | layout.objective)
    _nodes(ax, layout, background, "#d9d9d9", 0.30, 0.6, 1.5)
    _nodes(ax, layout, layout.growth_reaction_active, "#6baed6", 0.55, 1.8, 3)
    made = np.flatnonzero(layout.precursor_made)
    missing = np.flatnonzero(layout.precursor_missing)
    ax.add_collection(LineCollection([[position[m], position[biomass]] for m in made],
                                     colors=MADE_COLOR, alpha=0.25, linewidths=0.45, zorder=4))
    blocked = layout.blocked_producer
    for node in missing:
        ax.plot(*np.c_[position[node], position[biomass]], color=MISSING_COLOR, lw=1.0, ls="--",
                zorder=6)
        neighbours = np.r_[edges[edges[:, 1] == node, 0], edges[edges[:, 0] == node, 1]]
        for producer in neighbours[blocked[neighbours]]:
            ax.plot(*np.c_[position[producer], position[node]], color="#756bb1", lw=0.8, ls=":",
                    zorder=5)
    _nodes(ax, layout, blocked, BLOCKED_COLOR, 1.0, 9, 6, marker="s", edgecolors="#54278f")
    ax.scatter(*position[made].T, s=10, c=MADE_COLOR, edgecolors="white", linewidths=0.35,
               alpha=0.92, zorder=7)
    if len(missing):
        ax.scatter(*position[missing].T, s=22, c=MISSING_COLOR, marker="X", edgecolors="white",
                   linewidths=0.4, zorder=9)
    ax.scatter(*position[biomass], **{**OBJECTIVE_STYLE, "s": 55})
    _label_missing(ax, layout, missing, names)
    needed = int(layout.precursor_needed.sum())
    _frame(ax, layout, f"precursors made {len(made)}/{needed} · missing {len(missing)} · "
                       f"growth {float(layout.growth):.1f}")


LEGENDS = [
    ("flow zone", [_dot(label, color) for _f, color, _a, _s, _z, label in ZONES]),
    ("reachability", [_dot(label, color) for _f, color, _a, _s, _z, label in REACH]
     + [OBJECTIVE_HANDLE]),
    ("biomass check", [
        _dot("precursor produced", MADE_COLOR),
        _dot("precursor missing", MISSING_COLOR, marker="X", ms=5),
        _dot("active growth reaction", "#6baed6", ms=3.5),
        _dot("blocked producer\nreaction", BLOCKED_COLOR, marker="s", ms=3.5, mec="#54278f",
             mew=0.5),
        OBJECTIVE_HANDLE,
    ]),
]


def plot(axes) -> tuple[np.ndarray, dict[str, NetworkLayout]]:
    """axes: 3 x 3 array; columns real, randomized, legend. Returns load()'s result.

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.

    Returns
    -------
    tuple[numpy.ndarray, dict[str, NetworkLayout]]
        The results drawn.
    """
    names, networks = load()
    for col, network in enumerate(NETWORKS):
        layout = networks[network]
        panel_zones(axes[0, col], layout)
        panel_reach(axes[1, col], layout)
        panel_biomass(axes[2, col], layout, names)
        axes[0, col].text(0.5, 1.04, NETWORK_LABEL[network], transform=axes[0, col].transAxes,
                          ha="center", va="bottom", fontweight="bold")
    for row, (title, handles) in enumerate(LEGENDS):
        _legend_axis(axes[row, 2], title, handles)
    return names, networks


def make(target: str = "paper") -> Figure:
    """The full figure, with column headers, legends and panel letters.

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
    fig, axes = plt.subplots(3, 3, figsize=style.size("paper_full", aspect=1.18),
                             layout="constrained", width_ratios=[1, 1, 0.42])
    print(report(*plot(axes)))
    style.panel_labels(axes[:, :2].ravel(), x=0.0, y=0.97)
    return fig


def summary() -> dict[str, float | int]:
    """Flow zones, reachability and precursor checks of the real and seed-0 randomized iML1515.

    Returns
    -------
    dict[str, float | int]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    _, networks = load()
    out = {}
    for network in NETWORKS:
        layout = networks[network]
        needed = layout.precursor_needed.astype(bool)
        out.update({f"{network}.pct_{zone}": float(getattr(layout, f"pct_{zone}"))
                    for zone in ("scc", "source", "sink", "isolated")})
        out.update({f"{network}.reach_pct": float(layout.reach_pct),
                    f"{network}.stuck": int(layout.n_stuck_metabolites),
                    f"{network}.prec_needed": int(needed.sum()),
                    f"{network}.prec_reached": layout.n_precursors_reached,
                    f"{network}.prec_made": int(layout.precursor_made.sum()),
                    f"{network}.growth": float(layout.growth)})
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "fig07_random_structure", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
