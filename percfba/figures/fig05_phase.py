"""Fig. 5 (fig:phase): joint (complexity phi, richness f) phase diagram.

Ported from notebook cell B8 "# Joint (phi, f) phase diagram" (iML nb idx 34,
ECcore nb idx 35; was archive:results/joint_ec_core.png, archive:results/joint_iML1515.png and
archive:results/joint_iML1515_zoomed.png). Reads only the cached B8 outputs; no FBA is run here.

Rows: E. coli core (full grid), iML1515 (zoomed grid phi in [0.95, 1], f in [0.6, 1];
the full-range iML grid is one colour outside the last 2% of phi, so it is left out
by default; ROWS_FULL keeps it as a third row). Columns: FBA P_grow (20 replicates),
mean-field S^k. One shared LogNorm colour scale (style.pgrow_norm) and one colorbar.
"""
from __future__ import annotations

import sys

import numpy as np
import matplotlib.pyplot as plt

from percfba import style, paths  # noqa: E402

N_REPS_JOINT = 20  # B8: replicates per grid (not stored in the npz)
# (row key, model, npz)
ROWS = [("core", "textbook", "joint_textbook.npz"),
        ("iml_zoom", "iML1515", "joint_iML1515_zoomed.npz")]
ROWS_FULL = [ROWS[0], ("iml", "iML1515", "joint_iML1515.npz"), ROWS[1]]
COLS = [("viable", "FBA"), ("mf", r"mean-field $S^k$")]


def inputs(rows=ROWS):
    return [paths.data(f) for _, _, f in rows]


def load(key, m, fname):
    d = np.load(paths.data(fname))
    return dict(key=key, m=m, f=d["f_vals"], phi=d["phi_vals"],
                viable=d["viable"], mf=d["mf"])


def report(r):
    V, f, phi = r["viable"], r["f"], r["phi"]
    grow = (V > 0).any(axis=1)
    f_min = f[grow].min() if grow.any() else np.nan
    phi_min = phi[(V > 0).any(axis=0)].min() if grow.any() else np.nan
    return (f"{r['key']}: grid {len(f)} f x {len(phi)} phi, f in [{f[0]:.2f}, {f[-1]:.2f}], "
            f"phi in [{phi[0]:.2f}, {phi[-1]:.2f}]; FBA P_grow > 0 needs f >= {f_min:.3f} "
            f"and phi >= {phi_min:.3f}; P_grow(1,1) = {V[-1, -1]:.2f}; "
            f"max mean-field S^k = {r['mf'].max():.3g} (min {r['mf'].min():.2g})")


# ---------------------------------------------------------------- panel
def panel_map(a, r, z="viable"):
    """One phase map: z = "viable" (FBA) or "mf" (mean-field S^k). Returns the mesh."""
    norm = style.pgrow_norm()
    Z = np.clip(r[z], norm.vmin, norm.vmax)  # zeros would be masked by the log scale
    im = a.pcolormesh(r["phi"], r["f"], Z, shading="nearest", cmap=style.SEQ_CMAP,
                      norm=norm, rasterized=True)
    a.set(xlabel=style.LABEL["phi"], ylabel=style.LABEL["f"])
    return im


def plot(axes, rows=ROWS):
    rs = []
    for row, spec in enumerate(rows):
        r = load(*spec)
        rs.append(r)
        for col, (z, _) in enumerate(COLS):
            im = panel_map(axes[row, col], r, z)
    return rs, im


def make(target="paper", rows=ROWS):
    style.use(target)
    fig, axes = plt.subplots(len(rows), 2, figsize=style.size("paper_full", aspect=0.36 * len(rows)),
                             layout="constrained", squeeze=False)
    rs, im = plot(axes, rows)
    for r in rs:
        print(report(r))
    style.panel_labels(axes.flat, x=-0.16)
    for row, r in enumerate(rs):
        for col, (_, name) in enumerate(COLS):
            axes[row, col].text(-0.06, 1.02, f"{style.MODEL_LABEL[r['m']]}, {name}",
                                transform=axes[row, col].transAxes, ha="left", va="bottom")
    cb = fig.colorbar(im, ax=axes, extend="min", shrink=0.9, aspect=30)
    cb.set_label(style.LABEL["pgrow"])
    return fig


def summary(rows=ROWS):
    """Smallest f and phi with FBA P_grow > 0, P_grow(1, 1) and max mean-field S^k, per row."""
    out = {}
    for row in rows:
        r = load(*row)
        V, f, phi = r["viable"], r["f"], r["phi"]
        out.update({f"{r['key']}.f_min": float(f[(V > 0).any(axis=1)].min()),
                    f"{r['key']}.phi_min": float(phi[(V > 0).any(axis=0)].min()),
                    f"{r['key']}.P_grow_1_1": float(V[-1, -1]),
                    f"{r['key']}.mf_max": float(r["mf"].max())})
    return out


def main(argv=None):
    """Render the paper figure and save it through style.save_fig."""
    full = "--full" in (sys.argv[1:] if argv is None else argv)  # draft with the full-range iML row, for comparison only
    rows = ROWS_FULL if full else ROWS
    fig = make("paper", rows)
    name = "fig05_phase_full" if full else "fig05_phase"
    for p in style.save_fig(fig, name, "paper", inputs=inputs(rows)):
        print("wrote", p)


if __name__ == "__main__":
    main()
