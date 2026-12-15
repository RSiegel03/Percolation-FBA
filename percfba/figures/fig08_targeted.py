"""Fig. 8 (fig:targeted): centrality-targeted vs uniform random reaction removal, iML1515.

Reads data/targeted_iML1515.npz (`python -m percfba.run targeted --model iML1515`) and,
for uniform random removal, the complexity sweep data/complexity_iML1515.npz. No FBA is
run here. Writes out/paper/fig08_targeted.{pdf,png} through main().

  (a) P_grow vs phi for uniform removal and each centrality rule (collapse region)
  (b) per-replicate thresholds phi*_i by removal rule (strip plot, mean +/- SD bar)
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
from percfba.sweeps import wilson, p_grow

XLIM = (0.90, 1.0)  # zoom on the collapse region
# metric name in the .npz -> (style.C["targeting"] key, label)
RULES = {"Degree": ("degree", "degree"), "Excess Degree": ("excess", "excess degree"),
         "Betweenness": ("betweenness", "betweenness"), "Closeness": ("closeness", "closeness")}


@dataclass
class RemovalRule:
    """Growth under one reaction-removal order (uniform random or a centrality rule).

    Attributes
    ----------
    key : str
        Metric key in the data file, e.g. "Degree", or "uniform".
    label : str
        Legend label.
    color : str
        Matplotlib colour.
    complexity_threshold : numpy.ndarray
        phi*_i = n*_i / N, shape (n_reps,).
    p_grow : numpy.ndarray
        P_grow on TargetedResult.complexity_grid.
    p_grow_ci : tuple[numpy.ndarray, numpy.ndarray]
        (low, high) 95 % Wilson band of p_grow.
    """
    key: str
    label: str
    color: str
    complexity_threshold: np.ndarray
    p_grow: np.ndarray
    p_grow_ci: tuple[np.ndarray, np.ndarray]


@dataclass
class TargetedResult:
    """All removal rules, uniform first, on one fine complexity grid.

    Attributes
    ----------
    n_internal : int
        N, internal reactions.
    complexity_grid : numpy.ndarray
        phi values on which every rule's p_grow is given.
    rules : list[RemovalRule]
        Uniform removal first, then one rule per centrality metric.
    seed : int
        Seed of the targeted sweep.
    """
    n_internal: int
    complexity_grid: np.ndarray
    rules: list[RemovalRule]
    seed: int

    @property
    def uniform(self) -> RemovalRule:
        """The uniform-removal baseline (first rule)."""
        return self.rules[0]


def inputs() -> list[Path]:
    """Data files the figure reads.

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return [paths.data("targeted_iML1515.npz"), paths.data("complexity_iML1515.npz")]


def load() -> TargetedResult:
    """Thresholds and P_grow for uniform removal and each centrality rule.

    Returns
    -------
    TargetedResult
        The figure's data for one model, read from the data folder.
    """
    targeted = np.load(paths.data("targeted_iML1515.npz"))
    uniform = np.load(paths.data("complexity_iML1515.npz"))
    n_internal = int(targeted["N"])
    if n_internal != int(uniform["N"]):
        raise ValueError(f"targeted_iML1515.npz has N = {n_internal} internal reactions but "
                         f"complexity_iML1515.npz has N = {int(uniform['N'])}; "
                         "both must come from one model")
    complexity_grid = np.linspace(*XLIM, 1001)  # P_grow is exact there (from the thresholds)
    specs = [("uniform", "uniform random", uniform["nstar_fba"])]
    specs += [(*RULES[str(metric)], threshold_index)
              for metric, threshold_index in zip(targeted["metrics"], targeted["nstar"])]
    rules = []
    for key, label, threshold_index in specs:
        p = p_grow(threshold_index, n_internal, complexity_grid)
        rules.append(RemovalRule(key=key, label=label, color=style.C["targeting"][key],
                                 complexity_threshold=np.asarray(threshold_index) / n_internal,
                                 p_grow=p, p_grow_ci=wilson(p, len(threshold_index))))
    return TargetedResult(n_internal=n_internal, complexity_grid=complexity_grid, rules=rules,
                          seed=int(targeted["seed"]))


def mann_whitney_p(result: TargetedResult) -> dict[str, float]:
    """Each targeted rule vs uniform: two-sided Mann-Whitney U p-value on phi*_i.

    Parameters
    ----------
    result : TargetedResult
        Output of `load`.

    Returns
    -------
    dict of str to float
        Rule name -> p-value, for every rule except uniform.
    """
    uniform = result.uniform.complexity_threshold
    return {rule.key: stats.mannwhitneyu(rule.complexity_threshold, uniform,
                                         alternative="two-sided").pvalue
            for rule in result.rules[1:]}


def report(result: TargetedResult) -> str:
    """phi*_i statistics per rule and the MWU p vs uniform (raw and Bonferroni x4).

    Parameters
    ----------
    result : TargetedResult
        Output of `load`.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    lines = [f"iML1515, N = {result.n_internal} internal reactions; phi*_i mean +/- SD (ddof=1), "
             f"[SD ddof=0 as printed by C1]:"]
    p_values = mann_whitney_p(result)
    for rule in result.rules:
        threshold = rule.complexity_threshold
        line = (f"  {rule.label:15s} n={len(threshold):3d}  {threshold.mean():.4f} +/- "
                f"{threshold.std(ddof=1):.4f} [{threshold.std():.4f}]  "
                f"median {np.median(threshold):.4f}")
        if rule.key in p_values:
            p = p_values[rule.key]
            line += f"  MWU vs uniform p = {p:.3g} (Bonferroni x4: {min(1, 4 * p):.3g})"
        lines.append(line)
    return "\n".join(lines)


# ---------------------------------------------------------------- panels
def panel_pgrow(ax: Axes, result: TargetedResult, legend: bool = True) -> None:
    """(a) P_grow per rule, with the Wilson band of uniform removal.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : TargetedResult
        Output of `load`.
    legend : bool, default True
        Draw a legend inside the panel.
    """
    grid = result.complexity_grid
    low, high = result.uniform.p_grow_ci
    ax.fill_between(grid, low, high, color=result.uniform.color, alpha=0.15, lw=0,
                    label="uniform 95% CI")
    for rule in result.rules:
        ax.plot(grid, rule.p_grow, color=rule.color, lw=1.4 if rule.key == "uniform" else 1.0,
                label=rule.label)
    ax.set(xlim=XLIM, ylim=(-0.02, 1.02), xlabel=style.LABEL["phi"], ylabel=style.LABEL["pgrow"])
    if legend:
        ax.legend(loc="upper left")


def panel_thresholds(ax: Axes, result: TargetedResult, seed: int = 0) -> None:
    """(b) jittered strip of phi*_i per rule with a mean +/- SD bar.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : TargetedResult
        Output of `load`.
    seed : int, default 0
        Seed of the horizontal jitter (no effect on the data).
    """
    rng = np.random.default_rng(seed)  # horizontal jitter only
    for i, rule in enumerate(result.rules):
        threshold = rule.complexity_threshold
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(threshold)), threshold, s=6, color=rule.color,
                   alpha=0.6, lw=0)
        ax.errorbar(i + 0.32, threshold.mean(), yerr=threshold.std(ddof=1), fmt="o", ms=3,
                    color=rule.color, capsize=1.5, lw=0.8)
    ax.set_xticks(range(len(result.rules)),
                  [rule.label.replace(" random", "") for rule in result.rules],
                  rotation=20, ha="right")
    ax.set(xlim=(-0.6, len(result.rules) - 0.4), ylabel=style.LABEL["phistar"])


def plot(axes, legend: bool = False) -> TargetedResult:
    """Draw (a) and (b) into two axes. Returns the loaded result.

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.
    legend : bool, default False
        Draw a legend inside the panel.

    Returns
    -------
    TargetedResult
        The results drawn.
    """
    result = load()
    panel_pgrow(axes[0], result, legend=legend)
    panel_thresholds(axes[1], result)
    return result


def make(target: str = "paper") -> Figure:
    """The full figure, with panel letters, model header and one figure legend.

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
    fig, axes = plt.subplots(1, 2, figsize=style.size("paper_full", aspect=0.38),
                             layout="constrained")
    print(report(plot(axes)))
    style.panel_labels(axes, x=-0.14)
    axes[0].text(0.0, 1.02, "      " + style.MODEL_LABEL["iML1515"], transform=axes[0].transAxes,
                 ha="left", va="bottom")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=len(handles), frameon=False)
    return fig


def summary() -> dict[str, float | int]:
    """phi*_i mean, SD (ddof = 1), median and MWU p vs uniform, per removal rule.

    Returns
    -------
    dict[str, float | int]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    result = load()
    p_values = mann_whitney_p(result)
    out = {"N": result.n_internal}
    for rule in result.rules:
        threshold, key = rule.complexity_threshold, rule.key
        out.update({f"{key}.n": len(threshold), f"{key}.mean": float(threshold.mean()),
                    f"{key}.sd": float(threshold.std(ddof=1)),
                    f"{key}.median": float(np.median(threshold))})
        if key in p_values:
            out[f"{key}.mwu_p"] = float(p_values[key])
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "fig08_targeted", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
