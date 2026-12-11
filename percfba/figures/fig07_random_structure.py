"""Fig. 7 (fig:random_structure): real vs one degree-preserving randomized iML1515.

Ported from Random_Network_Comparisons nb cell 2 (draw_*_panel; was
archive:results/random_vs_real_structure.png). Reads only random_structure_iML1515.npz, which
`python -m percfba.run random-structure --model iML1515 --layout` makes
(fixed seeds, saved layout; it was made by the former scripts/compute_random_structure.py); no FBA here,
no networkx needed.

Columns: real network | randomized (seed 0). Rows:
  (a, b) flow zones: recycling core (SCC), source, sink, isolated
  (c, d) step-by-step reachability from the medium (+ ATP/H2O)
  (e, f) biomass precursors: produced / missing, with the blocked producer reactions
"""
from __future__ import annotations


import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

from percfba import style, paths  # noqa: E402

NPZ = "random_structure_iML1515.npz"
NETS = ["real", "rand"]
NET_LABEL = {"real": r"real $i$ML1515", "rand": "degree-preserving randomized (seed 0)"}

# Node classes per row: (mask key, color, alpha, marker size pt^2, zorder, legend label).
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
OBJ = dict(marker="*", s=40, c="#ffd92f", edgecolors="#222", linewidths=0.5, zorder=10)
MADE, MISSING, BLOCKED = style.C["grow"], style.C["fail_path"], "#9e9ac8"


# ---------------------------------------------------------------- data
def inputs():
    return [paths.data(NPZ)]


def load():
    d = np.load(paths.data(NPZ))
    r = {"nodes": d["nodes"], "is_rxn": d["is_reaction"]}
    for n in NETS:
        x = {k[len(n) + 1:]: d[k] for k in d.files if k.startswith(n + "_")}
        x["deg"] = np.bincount(x["edges"].ravel(), minlength=len(r["nodes"]))
        x["bio"] = int(np.flatnonzero(x["objective"])[0])
        r[n] = x
    return r


def report(r):
    lines = []
    for n in NETS:
        x = r[n]
        made, need = int(x["bio_made"].sum()), int(x["bio_needed"].sum())
        miss = ", ".join(r["nodes"][x["bio_missing"]]) or "none"
        lines.append(
            f"{n}: SCC {x['pct_scc']:.1f}%, source {x['pct_source']:.1f}%, sink {x['pct_sink']:.1f}%, "
            f"isolated {x['pct_isolated']:.1f}% | reachable {float(x['reach_pct']):.1f}%, "
            f"stuck {int(x['stuck_mets'])} metabolites | precursors made {made}/{need}, "
            f"missing: {miss} | growth {float(x['growth']):.1f}")
    return "\n".join(lines)


# ---------------------------------------------------------------- drawing helpers
def _edges(a, x, sel, color, alpha, lw):
    e = x["edges"][sel]
    a.add_collection(LineCollection(x["pos"][e], colors=color, alpha=alpha, linewidths=lw,
                                    zorder=1, rasterized=True))


def _nodes(a, x, mask, color, alpha, s, zorder, **kw):
    p = x["pos"][mask]
    if len(p):
        a.scatter(p[:, 0], p[:, 1], s=s, c=color, alpha=alpha, linewidths=0, zorder=zorder,
                  rasterized=True, **kw)


def _frame(a, x, note):
    pad = 0.04 * np.ptp(x["pos"], axis=0).max()
    lo, hi = x["pos"].min(0) - pad, x["pos"].max(0) + pad
    a.set(xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), aspect="equal")
    a.axis("off")
    a.text(0.5, -0.01, note, transform=a.transAxes, ha="center", va="top", fontsize=6.5)


def _legend_axis(a, title, handles):
    a.axis("off")
    a.legend(handles=handles, title=title, loc="center left", frameon=False,
             handletextpad=0.3, labelspacing=0.6, alignment="left")


def _dot(label, color, marker="o", ms=4.5, **kw):
    return Line2D([], [], ls="", marker=marker, ms=ms, mfc=color, mec=kw.pop("mec", "none"),
                  label=label, **kw)


OBJ_HANDLE = _dot("biomass objective", OBJ["c"], marker="*", ms=7, mec="#222", mew=0.5)


# ---------------------------------------------------------------- panels
def panel_zones(a, x):
    periph = x["zone_source"] | x["zone_sink"] | x["zone_isolated"]
    touch = periph[x["edges"]].any(1)
    _edges(a, x, ~touch, "#b0b0b0", 0.02, 0.15)
    _edges(a, x, touch, "#555555", 0.14, 0.3)
    for key, col, al, s, z, _ in ZONES:
        _nodes(a, x, x[key], col, al, s, z)
    _frame(a, x, f"SCC {x['pct_scc']:.1f}% · source {x['pct_source']:.1f}% · "
                 f"sink {x['pct_sink']:.1f}% · isolated {x['pct_isolated']:.1f}%")


def panel_reach(a, x):
    periph = x["deg"] <= 4
    touch = periph[x["edges"]].any(1)
    _edges(a, x, ~touch, "#b0b0b0", 0.02, 0.15)
    _edges(a, x, touch, "#555555", 0.10, 0.26)
    for key, col, al, s, z, _ in REACH:
        _nodes(a, x, x[key], col, al, s, z)
    bx, by = x["pos"][x["bio"]]
    a.scatter([bx], [by], **OBJ)
    _frame(a, x, f"reachable {float(x['reach_pct']):.1f}% · "
                 f"stuck in loops: {int(x['stuck_mets'])} metabolites")


def panel_biomass(a, x, names):
    pos, bio = x["pos"], x["bio"]
    _edges(a, x, slice(None), "#cccccc", 0.015, 0.15)
    bg = ~(x["bio_needed"] | x["objective"])
    _nodes(a, x, bg, "#d9d9d9", 0.30, 0.6, 1.5)
    _nodes(a, x, x["bio_active"], "#6baed6", 0.55, 1.8, 3)
    made, missing = np.flatnonzero(x["bio_made"]), np.flatnonzero(x["bio_missing"])
    a.add_collection(LineCollection([[pos[m], pos[bio]] for m in made], colors=MADE, alpha=0.25,
                                    linewidths=0.45, zorder=4))
    blocked = x["bio_blocked"]
    for m in missing:
        a.plot(*np.c_[pos[m], pos[bio]], color=MISSING, lw=1.0, ls="--", zorder=6)
        # producer reactions of m: its neighbours that are blocked producers
        nb = np.r_[x["edges"][x["edges"][:, 1] == m, 0], x["edges"][x["edges"][:, 0] == m, 1]]
        for rp in nb[blocked[nb]]:
            a.plot(*np.c_[pos[rp], pos[m]], color="#756bb1", lw=0.8, ls=":", zorder=5)
    _nodes(a, x, blocked, BLOCKED, 1.0, 9, 6, marker="s", edgecolors="#54278f")
    a.scatter(*pos[made].T, s=10, c=MADE, edgecolors="white", linewidths=0.35, alpha=0.92, zorder=7)
    if len(missing):
        a.scatter(*pos[missing].T, s=22, c=MISSING, marker="X", edgecolors="white", linewidths=0.4,
                  zorder=9)
    a.scatter(*pos[bio], **{**OBJ, "s": 55})
    for i, m in enumerate(missing[:5]):
        u = pos[m] - pos[bio]
        u /= max(np.hypot(*u), 1e-6)
        a.annotate(names[m], pos[m], xytext=(22 * u[0] - 8 * i * u[1], 18 * u[1] + 8 * i * u[0]),
                   textcoords="offset points", ha="left" if u[0] >= 0 else "right", va="center",
                   fontsize=6.5, family="monospace", color="#99000d", zorder=11,
                   bbox=dict(boxstyle="round,pad=0.15", fc="#fff5f0", ec=MISSING, lw=0.4),
                   arrowprops=dict(arrowstyle="-", color=MISSING, lw=0.5, shrinkA=0, shrinkB=2))
    need = int(x["bio_needed"].sum())
    _frame(a, x, f"precursors made {len(made)}/{need} · missing {len(missing)} · "
                 f"growth {float(x['growth']):.1f}")


LEGENDS = [
    ("flow zone", [_dot(l, c) for _k, c, _a, _s, _z, l in ZONES]),
    ("reachability", [_dot(l, c) for _k, c, _a, _s, _z, l in REACH] + [OBJ_HANDLE]),
    ("biomass check", [
        _dot("precursor produced", MADE),
        _dot("precursor missing", MISSING, marker="X", ms=5),
        _dot("active growth reaction", "#6baed6", ms=3.5),
        _dot("blocked producer\nreaction", BLOCKED, marker="s", ms=3.5, mec="#54278f", mew=0.5),
        OBJ_HANDLE,
    ]),
]


def plot(axes):
    """axes: 3 x 3 array; columns real, randomized, legend."""
    r = load()
    for j, n in enumerate(NETS):
        x = r[n]
        panel_zones(axes[0, j], x)
        panel_reach(axes[1, j], x)
        panel_biomass(axes[2, j], x, r["nodes"])
        axes[0, j].text(0.5, 1.04, NET_LABEL[n], transform=axes[0, j].transAxes,
                        ha="center", va="bottom", fontweight="bold")
    for i, (title, handles) in enumerate(LEGENDS):
        _legend_axis(axes[i, 2], title, handles)
    return r


def make(target="paper"):
    style.use(target)
    fig, axes = plt.subplots(3, 3, figsize=style.size("paper_full", aspect=1.18),
                             layout="constrained", width_ratios=[1, 1, 0.42])
    r = plot(axes)
    print(report(r))
    style.panel_labels(axes[:, :2].ravel(), x=0.0, y=0.97)
    return fig


def summary():
    """Flow zones, reachability and precursor checks of the real and seed-0 randomized iML1515."""
    r = load()
    out = {}
    for n in NETS:
        x = r[n]
        need = x["bio_needed"].astype(bool)
        out.update({f"{n}.pct_{z}": float(x[f"pct_{z}"]) for z in ("scc", "source", "sink", "isolated")})
        out.update({f"{n}.reach_pct": float(x["reach_pct"]), f"{n}.stuck": int(x["stuck_mets"]),
                    f"{n}.prec_needed": int(need.sum()),
                    f"{n}.prec_reached": int((need & (x["reach_reachable"] | x["reach_inputs"]).astype(bool)).sum()),
                    f"{n}.prec_made": int(x["bio_made"].sum()), f"{n}.growth": float(x["growth"])})
    return out


def main():
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for p in style.save_fig(fig, "fig07_random_structure", "paper", inputs=inputs()):
        print("wrote", p)


if __name__ == "__main__":
    main()
