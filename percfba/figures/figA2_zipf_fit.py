"""Fig. A2 (appendix): Zipf fit of the producers-per-metabolite distribution.

Producer pmf model (Zipf plus a spike at K = 0, paper Sec. 3.2):
  P(K=0) = p0,  P(K=j) = (1 - p0) j^-alpha / H(n, alpha),  j = 1..n
with p0 = fraction of metabolites with no internal producer, n = max K and the
alpha MLE (fit and SE come from the cache, made by percfba.meanfield.fit_zipf).

Reads only data/meanfield_inputs_<model>.npz (scripts/compute_meanfield_inputs.py).
No cobra and no FBA: the mean-field S(phi) curves are computed here (a few seconds).
Writes out/paper/figA2_zipf_fit.{pdf,png} through main().

Rows: E. coli core, iML1515. Columns:
  (a) empirical P(K) for K >= 1 and the fitted pmf (log-log)
  (b) mean-field S(phi) at f = f_supplied (complete medium) with the model's
      substrate pmf and three producer pmfs: empirical, Zipf fit, Zipf fit with p0 = 0
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from percfba import style, paths
from percfba.meanfield import complexity_curve, pmf_from_degrees, zipf_prod_pmf

MODELS = ["textbook", "iML1515"]
COMPLEXITY_GRID = np.linspace(0, 1, 401)
FIT_COLOR = "C0"          # fitted distribution, as in figA1
NO_SPIKE_COLOR = "C1"     # fit with p0 = 0 (the synthetic model's assumption)
DATA_STYLE = dict(color="black", marker="o", ls="none", ms=2.5, mew=0)


@dataclass
class ZipfFit:
    """Zipf fit of one model's producer pmf and the mean-field S(phi) it gives.

    Attributes
    ----------
    model_id : str
        "textbook" or "iML1515".
    zipf_alpha : float
        Fitted exponent.
    zipf_alpha_se : float
        Its standard error.
    zipf_n : int
        Cutoff.
    zipf_p0 : float
        P(K = 0).
    f_supplied : float
        Supplied fraction used for the S curves.
    producer_pmf : numpy.ndarray
        Empirical P(K), indexed by K.
    fitted_pmf : numpy.ndarray
        Fitted zero-inflated Zipf P(K), indexed by K.
    sensitivity : numpy.ndarray
        Rows (n, alpha, se, dropped) of the fit for other cutoffs n.
    ks_distance : float
        max |CDF difference| between the empirical and fitted pmfs.
    S_empirical : numpy.ndarray
        S on COMPLEXITY_GRID at f = f_supplied with the empirical pmf.
    S_fit : numpy.ndarray
        The same with the fitted pmf.
    S_no_spike : numpy.ndarray
        The same with the fit and p0 = 0.
    """
    model_id: str
    zipf_alpha: float
    zipf_alpha_se: float
    zipf_n: int
    zipf_p0: float
    f_supplied: float
    producer_pmf: np.ndarray
    fitted_pmf: np.ndarray
    sensitivity: np.ndarray
    ks_distance: float
    S_empirical: np.ndarray
    S_fit: np.ndarray
    S_no_spike: np.ndarray


def inputs() -> list[Path]:
    """Data files the figure reads.

    Returns
    -------
    list[Path]
        Data files the figure reads; `paths.data` raises if one is missing.
    """
    return [paths.data(f"meanfield_inputs_{model_id}.npz") for model_id in MODELS]


def mean_of(pmf: np.ndarray) -> float:
    """Mean of a pmf indexed by K = 0, 1, ...

    Parameters
    ----------
    pmf : numpy.ndarray
        pmf indexed by K = 0, 1, ...

    Returns
    -------
    float
        sum_K K * pmf[K].
    """
    return float(np.dot(np.arange(len(pmf)), pmf))


def ks_distance(pmf_a: np.ndarray, pmf_b: np.ndarray) -> float:
    """Largest absolute difference between the CDFs of two pmfs (zero-padded to one length).

    Parameters
    ----------
    pmf_a : numpy.ndarray
        pmf indexed by K = 0, 1, ...
    pmf_b : numpy.ndarray
        pmf indexed by K = 0, 1, ...

    Returns
    -------
    float
        max_K |CDF_a(K) - CDF_b(K)|, in [0, 1].
    """
    length = max(len(pmf_a), len(pmf_b))
    cdf_a = np.cumsum(np.pad(pmf_a, (0, length - len(pmf_a))))
    cdf_b = np.cumsum(np.pad(pmf_b, (0, length - len(pmf_b))))
    return float(np.abs(cdf_a - cdf_b).max())


def load(model_id: str) -> ZipfFit:
    """The fit from the cache and the three S(phi) curves, for one model.

    Parameters
    ----------
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    ZipfFit
        The figure's data for one model, read from the data folder.
    """
    data = np.load(paths.data(f"meanfield_inputs_{model_id}.npz"))
    alpha, n, p0 = float(data["zipf_alpha"]), int(data["zipf_n"]), float(data["zipf_p0"])
    producer_pmf = pmf_from_degrees(data["prod_all"])
    fitted_pmf = data["zipf_prod_pmf"]
    substrate_pmf, f_supplied = data["sub_pmf"], float(data["f_supplied"])

    def curve(pmf: np.ndarray) -> np.ndarray:
        return complexity_curve(COMPLEXITY_GRID, f_supplied, substrate_pmf, pmf)[0]

    return ZipfFit(model_id=model_id, zipf_alpha=alpha, zipf_alpha_se=float(data["zipf_alpha_se"]),
                   zipf_n=n, zipf_p0=p0, f_supplied=f_supplied, producer_pmf=producer_pmf,
                   fitted_pmf=fitted_pmf, sensitivity=data["zipf_sens"],
                   ks_distance=ks_distance(producer_pmf, fitted_pmf),
                   S_empirical=curve(producer_pmf), S_fit=curve(fitted_pmf),
                   S_no_spike=curve(zipf_prod_pmf(alpha, n, 0.0)))


def report(result: ZipfFit) -> str:
    """Fit, KS distance, S(phi) errors and the cutoff sensitivity table.

    Parameters
    ----------
    result : ZipfFit
        Output of `load`.

    Returns
    -------
    str
        Multi-line text that `main` prints.
    """
    S_emp, S_fit, S_nop0 = result.S_empirical, result.S_fit, result.S_no_spike
    lines = [f"{result.model_id}: p0 = {result.zipf_p0:.3f}, n = {result.zipf_n}, "
             f"alpha = {result.zipf_alpha:.3f} +/- {result.zipf_alpha_se:.3f}; "
             f"mean K data {mean_of(result.producer_pmf):.2f}, "
             f"fit {mean_of(result.fitted_pmf):.2f}; KS D = {result.ks_distance:.3f}",
             f"  f_supplied = {result.f_supplied:.3f}: "
             f"max|S_fit - S_emp| = {np.abs(S_fit - S_emp).max():.3f}, "
             f"max|S_nop0 - S_emp| = {np.abs(S_nop0 - S_emp).max():.3f}; "
             f"S(1) emp/fit/nop0 = {S_emp[-1]:.3f}/{S_fit[-1]:.3f}/{S_nop0[-1]:.3f}",
             "  n-sensitivity:  n   alpha    se  dropped"]
    for n, alpha, se, dropped in result.sensitivity:
        lines.append(f"              {int(n):5d}  {alpha:6.3f} {se:5.3f}  {int(dropped):5d}")
    return "\n".join(lines)


# ---------------------------------------------------------------- legends
def pmf_handles() -> list[Line2D]:
    """Legend entries for the pmf panel.

    Returns
    -------
    list[Line2D]
        Legend handles.
    """
    return [Line2D([], [], **DATA_STYLE, label="data"),
            Line2D([], [], color=FIT_COLOR, label="Zipf fit")]


def producible_handles() -> list[Line2D]:
    """Legend entries for the S(phi) panel.

    Returns
    -------
    list[Line2D]
        Legend handles.
    """
    return [Line2D([], [], color="black", label="empirical pmf"),
            Line2D([], [], color=FIT_COLOR, ls="--", label=r"Zipf fit with $p_0$"),
            Line2D([], [], color=NO_SPIKE_COLOR, ls=":", label=r"Zipf fit, $p_0 = 0$")]


# ---------------------------------------------------------------- panels
def panel_pmf(ax: Axes, result: ZipfFit, legend: bool | str = True) -> None:
    """(a) empirical and fitted P(K) for K >= 1, log-log.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : ZipfFit
        Output of `load`.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    observed = np.flatnonzero(result.producer_pmf)
    observed = observed[observed > 0]                 # log axes: K = 0 is p0, given in the note
    ax.loglog(observed, result.producer_pmf[observed], **DATA_STYLE)
    ax.loglog(np.arange(1, result.zipf_n + 1), result.fitted_pmf[1:], color=FIT_COLOR)
    ax.set(xlabel="producers per metabolite $K$", ylabel="$P(K)$")
    ax.text(0.96, 0.96, rf"$\alpha$ = {result.zipf_alpha:.2f} $\pm$ {result.zipf_alpha_se:.2f}"
                        "\n" rf"$n$ = {result.zipf_n}, $p_0$ = {result.zipf_p0:.3f}",
            transform=ax.transAxes, ha="right", va="top", fontsize="small")
    handles = pmf_handles()
    style.legend(ax, legend, "lower left", ncol_below=len(handles), handles=handles)


def panel_producible(ax: Axes, result: ZipfFit, legend: bool | str = True) -> None:
    """(b) S(phi) with the empirical pmf, the fit and the fit without the p0 spike.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel to draw into.
    result : ZipfFit
        Output of `load`.
    legend : bool or "below", default True
        True: a legend inside the panel; "below": under it; False: no legend.
    """
    ax.plot(COMPLEXITY_GRID, result.S_empirical, color="black")
    ax.plot(COMPLEXITY_GRID, result.S_fit, color=FIT_COLOR, ls="--")
    ax.plot(COMPLEXITY_GRID, result.S_no_spike, color=NO_SPIKE_COLOR, ls=":")
    ax.set(xlim=(0, 1), xlabel=style.LABEL["phi"], ylabel=style.LABEL["S"])
    style.note(ax, rf"$f_{{\rm supplied}}$ = {result.f_supplied:.3f}")
    handles = producible_handles()
    style.legend(ax, legend, "lower right", ncol_below=len(handles), handles=handles)


def plot(axes, models: list[str] = MODELS, legend: bool | str = "below") -> list[ZipfFit]:
    """Rows = models into a (len(models), 2) axes array. Returns the results.

    Parameters
    ----------
    axes : array of matplotlib.axes.Axes
        Axes to draw into, laid out as `make` does.
    models : list of str, default MODELS
        Model ids, one row each.
    legend : bool or "below", default 'below'
        True: a legend inside the panel; "below": under it; False: no legend.

    Returns
    -------
    list[ZipfFit]
        The results drawn.
    """
    results, last = [], len(models) - 1
    for row, model_id in enumerate(models):
        result = load(model_id)
        results.append(result)
        row_legend = legend if (legend is True or row == last) else False
        panel_pmf(axes[row, 0], result, row_legend)
        panel_producible(axes[row, 1], result, row_legend)
    return results


def make(target: str = "paper") -> Figure:
    """The full figure, with panel letters and the model name as a row header.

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
    fig, axes = plt.subplots(2, 2, figsize=style.size("paper_full", aspect=0.62),
                             layout="constrained")
    for result in plot(axes):
        print(report(result))
    style.panel_labels(axes.flat, x=-0.14)
    for row, model_id in enumerate(MODELS):
        axes[row, 0].text(-0.04, 1.02, style.MODEL_LABEL[model_id],
                          transform=axes[row, 0].transAxes, ha="left", va="bottom")
    return fig


def summary() -> dict[str, float | int]:
    """Zipf producer fit, its KS distance and the S(phi) errors it causes, per model.

    Returns
    -------
    dict[str, float | int]
        Caption numbers, keyed as in values.json without the figure prefix.
    """
    out = {}
    for model_id in MODELS:
        result, slug = load(model_id), style.MODEL_SLUG[model_id]
        out.update({
            f"{slug}.alpha": result.zipf_alpha, f"{slug}.alpha_se": result.zipf_alpha_se,
            f"{slug}.n": result.zipf_n, f"{slug}.p0": result.zipf_p0,
            f"{slug}.mean_K_data": mean_of(result.producer_pmf),
            f"{slug}.mean_K_fit": mean_of(result.fitted_pmf), f"{slug}.ks_D": result.ks_distance,
            f"{slug}.S_err_fit": float(np.abs(result.S_fit - result.S_empirical).max()),
            f"{slug}.S_err_nop0": float(np.abs(result.S_no_spike - result.S_empirical).max())})
    return out


def main() -> None:
    """Render the paper figure and save it through style.save_fig."""
    fig = make("paper")
    for path in style.save_fig(fig, "figA2_zipf_fit", "paper", inputs=inputs()):
        print("wrote", path)


if __name__ == "__main__":
    main()
