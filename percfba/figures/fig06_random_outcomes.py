"""Fig. 6 (fig:random): outcomes of 1,000 degree-preserving randomized networks.

Reads only data/random_ensemble_1000.npz (scripts/extract_random_ensemble.py, from the
per-seed lists of the Random_Network_Comparisons notebook); no FBA here. Writes
out/paper/fig06_random_outcomes.{pdf,png} through main().

  (a) outcome of each randomized network, both models (stacked percent)
  (b) iML1515: biomass precursors that cannot be made, per randomized network,
      under strict Sv = 0 and with metabolite drains open ("paths only")
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from percfba import style, paths

MODELS = ["textbook", "iML1515"]
DATA_PREFIX = {"textbook": "core", "iML1515": "iml"}   # key prefix in the .npz
# outcome categories, in the order of percfba.randomize.OUTCOME_CATS (0, 1, 2)
OUTCOME_LABEL = ["grows", r"fails only at $Sv = 0$ (waste buildup)", "fails: missing path"]
OUTCOME_COLOR = [style.C["grow"], style.C["fail_sv"], style.C["fail_path"]]
OUTCOME_TEXT_COLOR = ["white", "black", "white"]
MISSING_STYLE = {   # neutral greys: red/orange/green mean outcome categories in (a)
    "paths": dict(color=style.C["fail_sv"], label=r"drains open (paths only)"),
    "sv0": dict(color=style.C["grow"], label=r"strict $Sv = 0$"),
}


@dataclass
class EnsembleOutcomes:
    """Per-seed outcomes of one model's randomized networks.

    Attributes
    ----------
    outcome : numpy.ndarray
        Category per seed: 0 grows, 1 fails only at Sv = 0, 2 missing path. Shape (n_seeds,).
    n_precursors : int
        Biomass precursors checked.
    missing_sv0 : numpy.ndarray
        Precursors not producible per seed under strict Sv = 0.
    missing_paths : numpy.ndarray
        Precursors not producible per seed with drains open (paths only).
    """
    outcome: np.ndarray
    n_precursors: int
    missing_sv0: np.ndarray
    missing_paths: np.ndarray

    @property
    def counts(self) -> np.ndarray:
        """Seeds per outcome category (length 3)."""
        return np.bincount(self.outcome, minlength=3)

    @property
    def fails(self) -> np.ndarray:
        """True for each seed that does not grow."""
        return self.outcome > 0

    @property
    def pct_paths_exist(self) -> float:
        """Percent of seeds in which every precursor has a path (categories 0 and 1)."""
        return 100 * (self.outcome < 2).mean()

    def pct_missing_few(self) -> tuple[float | None, float | None]:
        """U10: percent of failing seeds that miss only 1-2 precursors.

        `strict` is over every seed that fails under strict Sv = 0
        (outcome 1 or 2), counted with missing_sv0; `paths` over the seeds with a missing
        path (outcome 2), counted with missing_paths. None where no seed fails that way.

        Returns
        -------
        strict : float or None
            Percentages (0-100), None where no seed fails that way.
        paths : float or None
            Percentages (0-100), None where no seed fails that way.
        """
        # failing seeds of each kind, and whether each misses 1 or 2 precursors
        strict_fails, path_fails = self.outcome > 0, self.outcome == 2
        few_strict = (self.missing_sv0 >= 1) & (self.missing_sv0 <= 2)
        few_paths = (self.missing_paths >= 1) & (self.missing_paths <= 2)

        # percentages, None when there is nothing to divide by
        strict = float(100 * few_strict[strict_fails].mean()) if strict_fails.any() else None
        paths = float(100 * few_paths[path_fails].mean()) if path_fails.any() else None
        return strict, paths

    def missing(self, kind: str) -> np.ndarray:
        """missing_sv0 (kind="sv0") or missing_paths (kind="paths").

        Parameters
        ----------
        kind : str
            "sv0" (strict steady state) or "paths" (production paths only).

        Returns
        -------
        numpy.ndarray
            Missing precursors per seed, int, shape (n_seeds,).
        """
        return {"sv0": self.missing_sv0, "paths": self.missing_paths}[kind]


def inputs() -> list[Path]:
    """Data files the figure reads.

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return [paths.data("random_ensemble_1000.npz")]


def load() -> tuple[int, dict[str, EnsembleOutcomes]]:
    """(number of seeds, {model id: EnsembleOutcomes}).

    Returns
    -------
    tuple[int, dict[str, EnsembleOutcomes]]
        The figure's data for one model, read from the data folder.
    """
    data = np.load(paths.data("random_ensemble_1000.npz"))
    results = {}
    for model_id in MODELS:
        prefix = DATA_PREFIX[model_id]
        results[model_id] = EnsembleOutcomes(outcome=data[f"{prefix}_cat"],
                                             n_precursors=int(data[f"{prefix}_n_prec"]),
                                             missing_sv0=data[f"{prefix}_missing_sv0"],
                                             missing_paths=data[f"{prefix}_missing_paths"])
    return len(data["seeds"]), results


def report(n_seeds: int, results: dict[str, EnsembleOutcomes]) -> str:
    """Outcome counts and, for failing seeds, mean missing precursors, per model.

    Parameters
    ----------
    n_seeds : int
        Randomized networks per model.
    results : dict[str, EnsembleOutcomes]
        Output of `load`: one entry per model.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    lines = []
    for model_id in MODELS:
        result = results[model_id]
        lines.append(f"{model_id}: n = {n_seeds}, n_prec = {result.n_precursors}; "
                     + ", ".join(f"{label} {count} ({100 * count / n_seeds:.1f}%)"
                                 for label, count in zip(OUTCOME_LABEL, result.counts)))
        fails = result.fails
        if fails.any():
            lines.append(f"  non-growing {fails.sum()}: mean missing strict "
                         f"{result.missing_sv0[fails].mean():.2f}, "
                         f"paths only {result.missing_paths[fails].mean():.2f} of "
                         f"{result.n_precursors}; "
                         f"paths exist in {result.pct_paths_exist:.1f}% of all runs")
            strict, paths = result.pct_missing_few()
            lines.append(f"  missing only 1-2 precursors: {strict:.1f}% of strict failures, "
                         + ("no path failures" if paths is None else f"{paths:.1f}% of path failures"))
    return "\n".join(lines)


# ---------------------------------------------------------------- panels
def panel_outcomes(ax: Axes, n_seeds: int, results: dict[str, EnsembleOutcomes],
                   legend: bool | str = True) -> None:
    """(a) stacked percent of seeds per outcome, one bar per model.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    n_seeds : int
        Randomized networks per model.
    results : dict[str, EnsembleOutcomes]
        Output of `load`: one entry per model.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    x = np.arange(len(MODELS))
    bottom = np.zeros(len(MODELS))
    for category in range(3):
        percent = 100 * np.array([results[m].counts[category] / n_seeds for m in MODELS])
        ax.bar(x, percent, 0.55, bottom=bottom, color=OUTCOME_COLOR[category], edgecolor="white",
               lw=0.6, label=OUTCOME_LABEL[category])
        for i, value in enumerate(percent):
            if value >= 7:   # label only segments tall enough to hold the text
                ax.text(x[i], bottom[i] + value / 2,
                        f"{value:.0f}%" if value == 100 else f"{value:.1f}%",
                        ha="center", va="center", color=OUTCOME_TEXT_COLOR[category],
                        fontsize="small")
        bottom += percent
    ax.set_xticks(x, [f"{style.MODEL_LABEL[m]}\n(k={results[m].n_precursors})" for m in MODELS])
    ax.set(xlim=(-0.6, len(MODELS) - 0.4), ylim=(0, 100),
           ylabel=f"randomized networks\n(%, $n$ = {n_seeds:,})")
    style.legend(ax, legend, "upper left", pad_below=0.32)


def panel_missing(ax: Axes, result: EnsembleOutcomes, model_id: str = "iML1515",
                  legend: bool | str = True) -> None:
    """(b) histogram of missing precursors per seed, strict Sv = 0 and drains open.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : EnsembleOutcomes
        Output of `load`.
    model_id : str, default 'iML1515'
        "textbook" or "iML1515".
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    n_missing = np.arange(0, max(int(result.missing_sv0.max()), 3) + 1)
    width = 0.4
    top = max((result.missing(kind) == k).sum() for kind in ("paths", "sv0") for k in n_missing)
    for j, kind in enumerate(["paths", "sv0"]):
        counts = np.array([(result.missing(kind) == k).sum() for k in n_missing])
        bars = ax.bar(n_missing + (j - 0.5) * width, counts, width, edgecolor="white", lw=0.4,
                      **MISSING_STYLE[kind])
        for bar, count in zip(bars, counts):
            if count > 0:
                ax.text(bar.get_x() + bar.get_width() / 2, count + 0.01 * top, str(count),
                        ha="center", va="bottom", fontsize=5.5,
                        color=MISSING_STYLE[kind]["color"] if kind == "sv0" else "0.45")
    ax.set_xticks(n_missing)
    ax.set(xlim=(n_missing[0] - 0.6, n_missing[-1] + 0.6), ylim=(0, 1.12 * top),
           xlabel=f"biomass precursors not producible (of {result.n_precursors})",
           ylabel="randomized networks")
    ax.text(0.97, 0.96, style.MODEL_LABEL[model_id], transform=ax.transAxes, ha="right", va="top")
    style.legend(ax, legend, "upper right", pad_below=0.32)


def plot(axes, legend: bool | str = "below") -> tuple[int, dict[str, EnsembleOutcomes]]:
    """Draw (a) and (b) into two axes. Returns load()'s result.

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.
    legend : bool or "below", default 'below'
        True: a legend inside the panel; "below": under it; False: no legend.

    Returns
    -------
    tuple[int, dict[str, EnsembleOutcomes]]
        The results drawn.
    """
    n_seeds, results = load()
    panel_outcomes(axes[0], n_seeds, results, legend=legend)
    panel_missing(axes[1], results["iML1515"], legend=legend)
    return n_seeds, results


def make(target: str = "paper") -> Figure:
    """The full figure, with panel letters.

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
    fig, axes = plt.subplots(1, 2, figsize=style.size("paper_full", aspect=0.40),
                             layout="constrained", width_ratios=[1, 1.35])
    print(report(*plot(axes)))
    style.panel_labels(axes, x=-0.18)
    return fig


def summary() -> dict[str, float | int | None]:
    """Outcome counts, missing-precursor means and U10 shares of the 1000-seed ensemble, per model.

    Returns
    -------
    dict[str, float | int | None]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    n_seeds, results = load()
    out = {"n": n_seeds}
    for model_id in MODELS:
        result, slug = results[model_id], style.MODEL_SLUG[model_id]
        counts, fails = result.counts, result.fails
        out.update({
            f"{slug}.n_prec": result.n_precursors, f"{slug}.n_grow": int(counts[0]),
            f"{slug}.n_fail_sv": int(counts[1]), f"{slug}.n_fail_path": int(counts[2]),
            f"{slug}.pct_paths_exist": float(result.pct_paths_exist),
            f"{slug}.missing_strict": float(result.missing_sv0[fails].mean()) if fails.any() else None,
            f"{slug}.missing_paths": float(result.missing_paths[fails].mean()) if fails.any() else None,
            f"{slug}.pct_missing_few_strict": result.pct_missing_few()[0],   # U10
            f"{slug}.pct_missing_few_paths": result.pct_missing_few()[1]})
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "fig06_random_outcomes", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
