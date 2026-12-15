"""One place for figure styling: sizes, rcParams, colors, labels, and saving.

Every figure script does:

    from percfba import style
    style.use("paper")
    fig, ax = plt.subplots(figsize=style.size("paper_full", aspect=0.5))
    ...
    style.save_fig(fig, "fig03_complexity", target="paper", inputs=[...])
"""
from __future__ import annotations

import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from percfba.paths import git_hash

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "out"

# ---------------------------------------------------------------- sizes (inches)
# paper: single column 3.4 in / full width 7.0 in
WIDTH = {"paper_full": 7.0, "paper_half": 3.4}


def size(width: str, aspect: float) -> tuple[float, float]:
    """Figure size for a named width and a height/width ratio.

    Parameters
    ----------
    width : {"paper_full", "paper_half"}
        7.0 in (full page) or 3.4 in (one column).
    aspect : float
        Height / width.

    Returns
    -------
    tuple of float
        (width, height) in inches, for `figsize`.
    """
    w = WIDTH[width]
    return (w, w * aspect)


# ---------------------------------------------------------------- rcParams
_BASE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "axes.grid": False,
    "axes.spines.top": True,
    "axes.spines.right": True,
    "legend.frameon": True,
    "legend.framealpha": 0.9,
    "legend.edgecolor": "0.8",
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
    "pdf.fonttype": 42,  # embed TrueType so text stays editable / searchable
    "ps.fonttype": 42,
    "image.cmap": "viridis",
}
RC = {
    "paper": {
        **_BASE,
        "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
        "lines.linewidth": 1.1, "axes.linewidth": 0.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "legend.handlelength": 1.6, "legend.borderpad": 0.3, "legend.labelspacing": 0.25,
    },
}
DPI = {"paper": 300}
# Full-resolution files (out/<target>/*) are gitignored; a copy at LOWRES_DPI goes to
# out/<target>/lowres/ and is what the repo tracks. In PDFs only rasterized artists
# (e.g. fig07's node/edge layers) depend on the dpi; vector content is unchanged.
LOWRES_DPI = 100
FORMATS = {"paper": ("pdf", "png")}

# ---------------------------------------------------------------- colors: one meaning each
C = {
    "fba": "C0",                       # FBA result (line, hist)
    "ci_alpha": 0.25,                  # FBA confidence band = fba color at this alpha
    "null": dict(color="black", ls="--"),       # essential-reaction null
    "meanfield": dict(color="C3", ls=":"),      # mean-field S^k (P_grow scale)
    "meanfield_S": dict(color="C3", ls="-"),    # mean-field order parameter S itself
    "mu": "C2",                        # conditional growth rate mu-bar
    # random-network outcomes (red = "fails" only in that figure; never with mean-field)
    "grow": "#2ca25f", "fail_sv": "#ff9f1c", "fail_path": "#d62728",
    "targeting": {"uniform": "black", "degree": "C0", "excess": "C1",
                  "betweenness": "C2", "closeness": "C4"},
}
SEQ_CMAP = "viridis"


def pgrow_norm():
    """Shared color scale for all P_grow phase maps."""
    return LogNorm(1e-4, 1)


# ---------------------------------------------------------------- names
MODEL_LABEL = {"textbook": r"$E.\ coli$ core", "iML1515": r"$i$ML1515"}
MODEL_SLUG = {"textbook": "core", "iML1515": "iml1515"}   # for file names
LABEL = {
    "phi": r"complexity $\phi$",
    "f": r"richness $f$",
    "S": r"producible fraction $S$",
    "pgrow": r"$P_{\rm grow}$",
    "phistar": r"threshold $\phi^*_i$",
    "fstar": r"threshold $f^*_i$",
    "density": "density",
}


# ---------------------------------------------------------------- helpers
def use(target: str) -> None:
    """Reset matplotlib and apply the rcParams for a target.

    Parameters
    ----------
    target : {"paper"}
        Key of `RC`.
    """
    mpl.rcdefaults()
    mpl.rcParams.update(RC[target])


def panel_labels(axes, start: str = "a", x: float = -0.16, y: float = 1.02, **kw) -> None:
    """(a), (b), ... in bold at the same spot (axes coords, top-left) on every panel.

    Parameters
    ----------
    axes : iterable of matplotlib.axes.Axes
        Panels in label order.
    start : str, default "a"
        Letter of the first panel.
    x : float
        Label position in axes coordinates.
    y : float
        Label position in axes coordinates.
    **kw
        Passed to `Axes.text`.
    """
    letters = "abcdefghijklmnopqrstuvwxyz"
    i0 = letters.index(start)
    for i, a in enumerate(axes):
        a.text(x, y, f"({letters[i0 + i]})", transform=a.transAxes, fontweight="bold",
               ha="left", va="bottom", **kw)


def save_fig(fig, name: str, target: str = "paper", inputs=(), formats=None) -> list[Path]:
    """Write out/<target>/<name>.<fmt> at the target's DPI with provenance metadata,
    plus a LOWRES_DPI copy in out/<target>/lowres/ (the tracked one).

    The only function that should write a figure file.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        The figure.
    name : str
        File stem, e.g. "fig03_complexity".
    target : str, default "paper"
        Output folder under out/ and key of `DPI` and `FORMATS`.
    inputs : iterable of path-like
        Data files the figure reads, stored in the file metadata with the git hash.
    formats : iterable of str, optional
        File formats. Defaults to FORMATS[target] (pdf and png).

    Returns
    -------
    list of pathlib.Path
        Every file written.
    """
    src = " ".join(os.path.relpath(p, ROOT) for p in map(str, inputs))
    desc = f"git {git_hash()}; inputs: {src or '-'}"
    paths = []
    for outdir, dpi in [(OUT / target, DPI[target]), (OUT / target / "lowres", LOWRES_DPI)]:
        outdir.mkdir(parents=True, exist_ok=True)
        for fmt in formats or FORMATS[target]:
            p = outdir / f"{name}.{fmt}"
            meta = ({"Title": name, "Subject": desc, "Creator": "percfba.style.save_fig"}
                    if fmt == "pdf" else {"Title": name, "Description": desc, "Software": "percfba.style.save_fig"})
            if fmt == "pdf":
                meta["CreationDate"] = None  # reproducible bytes across re-runs
            fig.savefig(p, dpi=dpi, metadata=meta)
            paths.append(p)
    return paths


def legend_below(ax, ncol: int = 1, pad: float = 0.30, **kw):
    """Legend centred under an axes (outside it), e.g. one per column of a grid.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel the legend belongs to.
    ncol : int, default 1
        Legend columns.
    pad : float, default 0.30
        Gap below the axes, in axes heights.
    **kw
        Passed to `Axes.legend`, e.g. handles.

    Returns
    -------
    matplotlib.legend.Legend
    """
    return ax.legend(loc="upper center", bbox_to_anchor=(0.5, -pad), ncol=ncol,
                     frameon=False, **kw)


def legend(ax, where: bool | str, loc: str = "best", ncol_below: int = 1,
           pad_below: float = 0.30, **kw) -> None:
    """The legend of a panel, as the panel's `legend=` argument asks.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The panel.
    where : bool or "below"
        "below" puts it under the axes (`legend_below`, with ncol_below and pad_below);
        any other true value puts it inside at `loc`; a false value draws no legend.
    loc : str, default "best"
        Matplotlib location for a legend inside the axes.
    ncol_below : int, default 1
        Columns of a legend below the axes.
    pad_below : float, default 0.30
        Gap below the axes, in axes heights.
    **kw
        Passed to both, e.g. handles or title.
    """
    if where == "below":
        legend_below(ax, ncol=ncol_below, pad=pad_below, **kw)
    elif where:
        ax.legend(loc=loc, **kw)


def note(ax, text: str, **kw) -> None:
    """Small text in the top-left corner of a panel (per-model numbers such as E, k, KS p).

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The panel.
    text : str
        The note.
    **kw
        Passed to `Axes.text`.
    """
    ax.text(0.04, 0.96, text, transform=ax.transAxes, ha="left", va="top", fontsize="small", **kw)
