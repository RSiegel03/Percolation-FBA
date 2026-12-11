"""Degree distributions, Zipf fit and power-law fits per model -> meanfield_inputs_<model>.npz.

Reads the COBRA model (BiGG download through percfba.model.load) and writes
meanfield_inputs_<model>.npz to the data folder (data/, or $PERCFBA_DATA). The file feeds
fig02_meanfield_fitted, figA1_degree_distributions and figA2_zipf_fit and Table 1.
Graph counting only: no FBA. tests/test_meanfield_inputs.py checks the output against the
notebook printouts.

Needs powerlaw, which only the M3 env has:

    $HOME/anaconda3/envs/M3/bin/python scripts/compute_meanfield_inputs.py [textbook] [iML1515]
"""
from __future__ import annotations

import sys
import warnings
from dataclasses import dataclass
from pathlib import Path

import cobra
import networkx as nx
import numpy as np
import powerlaw
import scipy

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba import meanfield, paths  # noqa: E402
from percfba import model as pm  # noqa: E402
from percfba.progress import log  # noqa: E402

DEG_NAMES = ["metabolite degree (all)", "metabolite degree (no currency)",
             "producers per metabolite", "reaction degree"]
FIT_MODES = [("tail (KS xmin)", None), ("whole (xmin=1)", 1)]   # (label, xmin; None = powerlaw picks)
FIT_COLS = ["xmin", "n_tail", "n", "k_max", "alpha", "alpha_se", "ln_mu", "ln_sigma",
            "R_PL_vs_LN", "p_PL_vs_LN", "R_PL_vs_exp", "p_PL_vs_exp"]
ZIPF_CUTOFFS = (10, 20, 50)   # cutoffs n for the sensitivity table, besides the fitted n


@dataclass
class ZipfFit:
    p0: float                 # fraction of metabolites with no producer
    alpha: float
    alpha_se: float
    n: int
    pmf: np.ndarray
    sensitivity: np.ndarray   # rows: cutoff n, alpha, SE, data points above n (dropped)


def fit_power_law(data: np.ndarray, xmin: int | None) -> tuple[powerlaw.Fit, list[float]]:
    """powerlaw.Fit plus likelihood-ratio tests; returns the fit and one FIT_COLS row.

    R > 0 favours the power law over the alternative (lognormal or exponential).
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")   # the lognormal fit warns on edge cases
        fit = powerlaw.Fit(data, discrete=True, xmin=xmin, verbose=False)
        R_ln, p_ln = fit.distribution_compare("power_law", "lognormal", normalized_ratio=True)
        R_ex, p_ex = fit.distribution_compare("power_law", "exponential", normalized_ratio=True)
    row = dict(xmin=int(fit.xmin), n_tail=int((data >= fit.xmin).sum()), n=len(data),
               k_max=int(data.max()), alpha=fit.power_law.alpha, alpha_se=fit.power_law.sigma,
               ln_mu=fit.lognormal.mu, ln_sigma=fit.lognormal.sigma,
               R_PL_vs_LN=R_ln, p_PL_vs_LN=p_ln, R_PL_vs_exp=R_ex, p_PL_vs_exp=p_ex)
    return fit, [row[c] for c in FIT_COLS]


def power_law_ccdf(dist, xmin: int, k_max: int) -> np.ndarray:
    """P(K >= k | K >= xmin) for k = xmin..k_max, summed from the fitted pmf.

    powerlaw's own .ccdf() for the discrete lognormal disagrees with its .pdf(), so the
    pmf is summed here, far past k_max so that the tail sum is complete.
    """
    p = dist.pdf(np.arange(xmin, 100 * k_max))
    return np.cumsum(p[::-1])[::-1][: k_max - xmin + 1]


def zipf_fit(producers: np.ndarray) -> ZipfFit:
    """Zero-inflated Zipf fit of producers per metabolite, with the cutoff sensitivity table."""
    positive = producers[producers > 0]
    p0 = float((producers == 0).mean())
    alpha, alpha_se, n = meanfield.fit_zipf(positive)
    rows = []
    for cutoff in sorted(set(ZIPF_CUTOFFS + (n,)) & set(range(1, n + 1))):
        a, se, _ = meanfield.fit_zipf(positive, cutoff)
        rows.append((cutoff, a, se, int((positive > cutoff).sum())))
    return ZipfFit(p0, alpha, alpha_se, n, meanfield.zipf_prod_pmf(alpha, n, p0),
                   np.array(rows, dtype=float))


def degree_samples(model, internal: list[str], n_producers: dict[str, int]) -> list[np.ndarray]:
    """The four degree samples of DEG_NAMES (internal reactions only, zeros dropped)."""
    internal_set = set(internal)
    met_all = np.array([sum(r.id in internal_set for r in m.reactions) for m in model.metabolites])
    met_no_currency = np.array([sum(r.id in internal_set for r in m.reactions)
                                for m in model.metabolites if not meanfield.is_currency(m.id)])
    producers = np.array([v for v in n_producers.values() if v > 0])
    reaction = np.array([len(model.reactions.get_by_id(r).metabolites) for r in internal])
    return [met_all[met_all > 0], met_no_currency[met_no_currency > 0], producers,
            reaction[reaction > 0]]


def power_law_table(samples: list[np.ndarray]) -> tuple[np.ndarray, dict[int, np.ndarray]]:
    """Fit table [distribution, mode, column] and the tail-fit CCDF of each distribution."""
    table = np.zeros((len(DEG_NAMES), len(FIT_MODES), len(FIT_COLS)))
    ccdf = {}
    for i, data in enumerate(samples):
        for j, (_, xmin) in enumerate(FIT_MODES):
            fit, table[i, j] = fit_power_law(data, xmin)
            if j == 0:
                ccdf[i] = power_law_ccdf(fit.power_law, int(fit.xmin), int(data.max()))
    return table, ccdf


def compute(model_id: str) -> Path:
    """Measure everything for one model and write meanfield_inputs_<model>.npz."""
    log(f"{model_id}: loading model (no FBA)")
    setup = pm.load(model_id, timeout=120, retries=3, log=log)
    model, internal = setup.model, setup.internal
    stats = meanfield.degree_stats(pm.model_to_graph(model), model, internal,
                                   setup.exchanges, setup.objective_ids)
    log(f"  N {len(internal)}, M {len(setup.exchanges)}, f_supplied {stats.f_supplied:.3f}, "
        f"k {stats.n_precursors}")
    producers = np.array(list(stats.n_producers.values()))   # includes zeros
    zipf = zipf_fit(producers)
    log(f"  Zipf alpha {zipf.alpha:.3f} +/- {zipf.alpha_se:.3f}, n {zipf.n}, p0 {zipf.p0:.3f}")
    samples = degree_samples(model, internal, stats.n_producers)
    log("  power-law fits")
    table, ccdf = power_law_table(samples)

    out = paths.DATA_DIR / f"meanfield_inputs_{model_id}.npz"
    np.savez(
        out,
        model_id=model_id, n_internal=len(internal), n_exchanges=len(setup.exchanges),
        n_non_currency=len(stats.non_currency), n_halves=len(stats.directed_reactions),
        sub_pmf=stats.substrate_pmf, prod_pmf=stats.producer_pmf,
        f_supplied=stats.f_supplied, k=stats.n_precursors, k_all=stats.n_precursors_all,
        prod_all=producers, prod_met_ids=np.array(list(stats.n_producers)),
        zipf_alpha=zipf.alpha, zipf_alpha_se=zipf.alpha_se, zipf_n=zipf.n, zipf_p0=zipf.p0,
        zipf_prod_pmf=zipf.pmf, zipf_sens=zipf.sensitivity,
        deg_names=np.array(DEG_NAMES), fit_modes=np.array([m for m, _ in FIT_MODES]),
        fit_cols=np.array(FIT_COLS), deg_fits=table,
        **{f"deg_{i}": v for i, v in enumerate(samples)},
        **{f"pl_ccdf_{i}": v for i, v in ccdf.items()},
        cobra_version=cobra.__version__, numpy_version=np.__version__,
        scipy_version=scipy.__version__, networkx_version=nx.__version__,
        powerlaw_version=powerlaw.__version__,
    )
    log(f"wrote {out}")
    return out


if __name__ == "__main__":
    for model_id in sys.argv[1:] or ["textbook", "iML1515"]:
        compute(model_id)
