"""Mean-field AND-OR percolation on a metabolic network (paper §3.2).

A reaction works if it is present AND all its substrates are available; a metabolite is
available if it is supplied OR any of its producers works. On a random network with given
degree distributions this gives two fixed-point equations (paper Eqs. 1-2):

    y = phi * G_R(x)                         reaction availability
    x = f + (1 - f) * [1 - G_M(1 - y)]       metabolite availability

where phi is the complexity, f the supplied fraction of metabolites, and G_R, G_M the
generating functions of substrates per reaction and producers per metabolite. Iterating
from x = f follows the branch that grows outward from the nutrients; at the fixed point
the producible fraction S equals x, and S^k is the probability that all k biomass
precursors are producible.

The module also measures the degree distributions of a real network (`degree_stats`) and
fits a zero-inflated Zipf law to producers per metabolite (`fit_zipf`). Needs only numpy
and scipy, except `degree_stats`, which takes a networkx graph and a COBRA model.
Reads and writes no files.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, NamedTuple, Sequence

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import zipfian

Pgf = Callable[[float], float]


class FixedPoint(NamedTuple):
    """Fixed point of the mean-field equations, returned by `solve`.

    Attributes
    ----------
    producible_fraction : float
        S = x at the fixed point: probability that a metabolite is available.
    reaction_availability : float
        y at the fixed point: probability that a reaction is present and runs.
    """
    producible_fraction: float       # S = x at the fixed point
    reaction_availability: float     # y at the fixed point


class Curve(NamedTuple):
    """Producible fraction along one control parameter, returned by `complexity_curve` and
    `supply_curve`.

    Attributes
    ----------
    producible_fraction : numpy.ndarray
        S at each grid point, shape (n_grid,).
    critical : float or None
        Steepest point of S on the grid (phi_c or f_c, see `steepest_point`); None when S
        has no jump inside the grid.
    """
    producible_fraction: np.ndarray  # S on the grid
    critical: float | None           # steepest point of S (phi_c or f_c), None if no jump


def pmf_from_degrees(degrees: Sequence[int]) -> np.ndarray:
    """Probability mass function of non-negative integer degrees, indexed by degree.

    Parameters
    ----------
    degrees : sequence of int
        One degree per node, each >= 0.

    Returns
    -------
    numpy.ndarray
        pmf[k] = share of nodes with degree k, shape (max(degrees) + 1,); sums to 1.
    """
    counts = np.bincount(np.asarray(degrees, int))
    return counts / counts.sum()


def pgf(pmf: Sequence[float]) -> Pgf:
    """Probability generating function G(z) = sum_k pmf[k] z^k of a pmf indexed by k.

    Parameters
    ----------
    pmf : sequence of float
        pmf[k] = P(degree = k). Renormalised to sum 1.

    Returns
    -------
    callable
        G, taking z in [0, 1] (a float or an array) and returning G(z) of the same shape.
    """
    coefficients = np.asarray(pmf, float)[::-1] / np.sum(pmf)
    return lambda z: np.polyval(coefficients, z)


def solve(complexity: float, supplied: float, G_R: Pgf, G_M: Pgf,
          tol: float = 1e-12, max_iter: int = 100_000) -> FixedPoint:
    """Fixed point of the mean-field equations (paper Eqs. 1-2), iterated from x = f.

    Parameters
    ----------
    complexity : float
        phi, fraction of internal reactions present, in [0, 1].
    supplied : float
        f, fraction of metabolites supplied as nutrients, in [0, 1].
    G_R : callable
        Generating function of substrates per reaction (see `pgf`).
    G_M : callable
        Generating function of producers per metabolite (see `pgf`).
    tol : float, default 1e-12
        Stop when x changes by less than this between iterations.
    max_iter : int, default 100000
        Iteration cap; the last iterate is returned if it is reached.

    Returns
    -------
    FixedPoint
        S (= x) and y at the fixed point.
    """
    phi, f = complexity, supplied
    x = f
    for _ in range(max_iter):
        y = phi * G_R(x)
        x_new = f + (1 - f) * (1 - G_M(1 - y))
        if abs(x_new - x) < tol:
            break
        x = x_new
    return FixedPoint(x_new, y)


def trajectory(complexity: float, supplied: float, G_R: Pgf, G_M: Pgf,
               tol: float = 1e-12, max_iter: int = 100_000) -> np.ndarray:
    """All iterates x_0 = f, x_1, ..., x_T of `solve`.

    x_t is the probability that a metabolite can be made by a synthesis tree at most
    t reaction layers deep.

    Parameters
    ----------
    complexity : float
        phi and f, each in [0, 1], as in `solve`.
    supplied : float
        phi and f, each in [0, 1], as in `solve`.
    G_R : callable
        Generating functions of substrates per reaction and producers per metabolite.
    G_M : callable
        Generating functions of substrates per reaction and producers per metabolite.
    tol : float, default 1e-12
        Stop when x changes by less than this between iterations.
    max_iter : int, default 100000
        Iteration cap.

    Returns
    -------
    numpy.ndarray
        x_0 .. x_T, shape (T + 1,), non-decreasing.
    """
    phi, f = complexity, supplied
    xs = [f]
    for _ in range(max_iter):
        xs.append(f + (1 - f) * (1 - G_M(1 - phi * G_R(xs[-1]))))
        if abs(xs[-1] - xs[-2]) < tol:
            break
    return np.array(xs)


def convergence_depth(xs: np.ndarray, frac: float = 0.01) -> int:
    """Iterations until x_t is within `frac` of the way to the fixed point.

    Unlike the raw iteration count, this does not depend on the solver tolerance.

    Parameters
    ----------
    xs : numpy.ndarray
        Iterates from `trajectory`, shape (T + 1,).
    frac : float, default 0.01
        Remaining gap to the fixed point, as a share of the initial gap x_T - x_0.

    Returns
    -------
    int
        Smallest t with x_T - x_t <= frac * (x_T - x_0).
    """
    gap = xs[-1] - xs
    return int(np.argmax(gap <= frac * max(gap[0], 1e-300)))


def steepest_point(grid: Sequence[float], S: Sequence[float]) -> float | None:
    """Threshold of S on a grid: where S rises most steeply (decision D2).

    Returns grid[i + 1] for the interval i with the largest slope diff(S) / diff(grid),
    i.e. the right end of the step, as notebook B4 did. Returns None when the steepest
    interval is the first or the last one, because then S has no jump inside the grid.

    Parameters
    ----------
    grid : sequence of float
        Increasing control-parameter values (phi or f), shape (n,).
    S : sequence of float
        Producible fraction at each grid point, shape (n,).

    Returns
    -------
    float or None
        The threshold on the grid, or None if S has no interior jump.
    """
    grid, S = np.asarray(grid, float), np.asarray(S, float)
    slope = np.diff(S) / np.diff(grid)
    i = int(np.argmax(slope))
    if i == 0 or i == len(slope) - 1:
        return None
    return float(grid[i + 1])


def critical_complexity(complexity_grid: Sequence[float], S: Sequence[float]) -> float | None:
    """Mean-field complexity threshold phi_c: the steepest point of S(phi), or None.

    Parameters
    ----------
    complexity_grid : sequence of float
        Increasing phi values, shape (n,).
    S : sequence of float
        S(phi) on that grid, shape (n,).

    Returns
    -------
    float or None
        phi_c (see `steepest_point`).
    """
    return steepest_point(complexity_grid, S)


def critical_richness(richness_grid: Sequence[float], S: Sequence[float]) -> float | None:
    """Mean-field richness threshold f_c: the steepest point of S(f), or None.

    Parameters
    ----------
    richness_grid : sequence of float
        Increasing richness values f, shape (n,).
    S : sequence of float
        S(f) on that grid, shape (n,).

    Returns
    -------
    float or None
        f_c (see `steepest_point`).
    """
    return steepest_point(richness_grid, S)


def complexity_curve(complexity_grid: Sequence[float], supplied: float,
                     substrate_pmf: Sequence[float], producer_pmf: Sequence[float]) -> Curve:
    """Producible fraction S(phi) at a fixed supplied fraction, and its threshold phi_c.

    Parameters
    ----------
    complexity_grid : sequence of float
        Increasing phi values in [0, 1], shape (n,).
    supplied : float
        Supplied fraction of metabolites, in [0, 1] (f_supplied for the real networks).
    substrate_pmf : sequence of float
        P(substrates per reaction = k).
    producer_pmf : sequence of float
        P(producers per metabolite = k).

    Returns
    -------
    Curve
        S on the grid, shape (n,), and phi_c (or None).
    """
    G_R, G_M = pgf(substrate_pmf), pgf(producer_pmf)
    S = np.array([solve(phi, supplied, G_R, G_M).producible_fraction for phi in complexity_grid])
    return Curve(S, critical_complexity(complexity_grid, S))


def supply_curve(supplied_grid: Sequence[float], complexity: float,
                 substrate_pmf: Sequence[float], producer_pmf: Sequence[float]) -> Curve:
    """Producible fraction S over a grid of supplied fractions at a fixed complexity.

    The returned threshold is taken on `supplied_grid`. For a richness sweep, pass
    richness * f_supplied as the grid and call `critical_richness` on the richness grid.

    Parameters
    ----------
    supplied_grid : sequence of float
        Increasing supplied fractions in [0, 1], shape (n,).
    complexity : float
        phi, in [0, 1].
    substrate_pmf : sequence of float
        Degree pmfs as in `complexity_curve`.
    producer_pmf : sequence of float
        Degree pmfs as in `complexity_curve`.

    Returns
    -------
    Curve
        S on the grid, shape (n,), and its steepest point on `supplied_grid` (or None).
    """
    G_R, G_M = pgf(substrate_pmf), pgf(producer_pmf)
    S = np.array([solve(complexity, f, G_R, G_M).producible_fraction for f in supplied_grid])
    return Curve(S, critical_richness(supplied_grid, S))


def p_grow_meanfield_grid(complexity_grid: Sequence[float], richness_grid: Sequence[float],
                          f_supplied: float, substrate_pmf: Sequence[float],
                          producer_pmf: Sequence[float], n_precursors: int) -> np.ndarray:
    """Mean-field growth probability S^k on the joint (richness, complexity) grid (Fig. 5).

    Richness f supplies the fraction f * f_supplied of metabolites.

    Parameters
    ----------
    complexity_grid : sequence of float
        phi values, shape (n_phi,).
    richness_grid : sequence of float
        f values, shape (n_f,).
    f_supplied : float
        Supplied fraction of non-currency metabolites at f = 1 (`DegreeStats.f_supplied`).
    substrate_pmf : sequence of float
        Degree pmfs as in `complexity_curve`.
    producer_pmf : sequence of float
        Degree pmfs as in `complexity_curve`.
    n_precursors : int
        k, number of non-currency biomass precursors (`K_PRECURSORS`).

    Returns
    -------
    numpy.ndarray
        S^k, shape (n_f, n_phi), values in [0, 1].
    """
    G_R, G_M = pgf(substrate_pmf), pgf(producer_pmf)
    return np.array([[solve(phi, f * f_supplied, G_R, G_M).producible_fraction ** n_precursors
                      for phi in complexity_grid] for f in richness_grid])


# Illustrative substrate pmf for Figs. 1-2: 30 % of reactions have one substrate,
# 50 % two and 20 % three.
SYNTHETIC_SUB_PMF = np.array([0, .3, .5, .2])

# Currency metabolites are treated as always available (proposal assumption), so they
# are dropped from substrate counts and from the metabolite set.
CURRENCY = {"atp", "adp", "amp", "nad", "nadh", "nadp", "nadph", "h2o", "h", "coa"}

# Non-currency biomass precursors k. Stored here so figures need no COBRA model;
# tests/test_meanfield_inputs.py checks it against data/meanfield_inputs_<model>.npz.
K_PRECURSORS = {"textbook": 12, "iML1515": 61}


def is_currency(metabolite_id: str) -> bool:
    """True for a currency metabolite in any compartment, e.g. 'atp_c' or 'h_e'.

    Parameters
    ----------
    metabolite_id : str
        BiGG-style id ending in a compartment suffix, e.g. 'nadh_c'.

    Returns
    -------
    bool
        Whether the id without its suffix is in `CURRENCY`.
    """
    return metabolite_id.rsplit("_", 1)[0] in CURRENCY


@dataclass
class DegreeStats:
    """Degree distributions of a real network, as the mean-field model uses them.

    Built by `degree_stats`. Saved, with the Zipf fit, in data/meanfield_inputs_<model>.npz
    by scripts/compute_meanfield_inputs.py.

    Attributes
    ----------
    substrate_pmf : numpy.ndarray
        P(non-currency substrates per directed internal reaction = k).
    producer_pmf : numpy.ndarray
        P(directed internal producers per non-currency metabolite = k).
    n_producers : dict of str to int
        Metabolite id -> number of producers.
    f_supplied : float
        Supplied fraction of non-currency metabolites at richness f = 1.
    n_precursors : int
        k, non-currency biomass precursors.
    n_precursors_all : int
        All biomass precursors, currency included.
    metabolites : list of str
        Every metabolite node of the graph.
    non_currency : list of str
        Metabolites that are not currency (see `is_currency`).
    directed_reactions : list of str
        Graph nodes R, or R_fwd / R_rev, of internal reactions that can carry flux.
    """
    substrate_pmf: np.ndarray        # non-currency substrates per directed internal reaction
    producer_pmf: np.ndarray         # directed internal producers per non-currency metabolite
    n_producers: dict[str, int]      # metabolite id -> number of producers
    f_supplied: float                # supplied fraction of non-currency metabolites at f = 1
    n_precursors: int                # k: non-currency biomass precursors
    n_precursors_all: int            # all biomass precursors
    metabolites: list[str]
    non_currency: list[str]
    directed_reactions: list[str]    # graph nodes R, or R_fwd / R_rev, of internal reactions


def degree_stats(G, model, internal: Sequence[str], exchanges: Sequence[str],
                 objective_ids) -> DegreeStats:
    """Measure the mean-field inputs on a model's bipartite graph (notebook cell B2).

    Parameters
    ----------
    G : networkx.DiGraph
        Bipartite graph from `percfba.model.model_to_graph(model)`.
    model : cobra.Model
        The COBRA model the graph was built from.
    internal : sequence of str
        Internal and exchange reaction ids from `percfba.model.load`.
    exchanges : sequence of str
        Internal and exchange reaction ids from `percfba.model.load`.
    objective_ids : iterable of str
        Ids of the objective reactions; the first one is the biomass reaction.

    Returns
    -------
    DegreeStats
        Degree pmfs, f_supplied, k and the node lists behind them.
    """
    from .model import reaction_nodes

    metabolites = [n for n, attrs in G.nodes(data=True) if attrs["bipartite"] == 0]
    non_currency = [m for m in metabolites if not is_currency(m)]

    # The graph's "internal" kind also contains ATPM, so filter by our own list.
    internal_set = set(internal)
    directed = [n for n in reaction_nodes(G)
                if G.nodes[n]["source"] in internal_set and G.nodes[n]["ub"] > 0]

    substrate_pmf = pmf_from_degrees(
        [sum(not is_currency(m) for m in G.predecessors(n)) for n in directed])
    n_producers = {m: 0 for m in non_currency}
    for n in directed:
        for m in G.successors(n):
            if m in n_producers:
                n_producers[m] += 1
    producer_pmf = pmf_from_degrees(list(n_producers.values()))

    # At richness 1 the supplied fraction is (#metabolites with an exchange) / (#non-currency).
    nutrients = {next(iter(model.reactions.get_by_id(r).metabolites)).id for r in exchanges}
    f_supplied = len({m for m in nutrients if not is_currency(m)}) / len(non_currency)

    biomass = model.reactions.get_by_id(next(iter(objective_ids)))
    consumed = [m.id for m, coefficient in biomass.metabolites.items() if coefficient < 0]
    return DegreeStats(substrate_pmf=substrate_pmf, producer_pmf=producer_pmf,
                       n_producers=n_producers, f_supplied=f_supplied,
                       n_precursors=sum(not is_currency(m) for m in consumed),
                       n_precursors_all=len(consumed), metabolites=metabolites,
                       non_currency=non_currency, directed_reactions=directed)


# Zero-inflated Zipf law for producers per metabolite K (notebook cell B2c):
#   P(K = 0) = p0,   P(K = j) = (1 - p0) j^-alpha / H(n, alpha),  j = 1..n,
#   H(n, alpha) = sum_{j=1}^{n} j^-alpha.
# The spike at 0 covers metabolites with no internal producer (they can only be supplied).
# Maximum-likelihood estimates: p0 = fraction with K = 0; n = max K (the likelihood only
# falls as n grows past it, because H grows); alpha minimises the negative log-likelihood
# of the K >= 1 data, with its standard error from the curvature (observed Fisher information).
def zipf_nll(alpha: float, data: np.ndarray, n: int) -> float:
    """Negative log-likelihood of a Zipf(alpha) law truncated at n, for data >= 1.

    Parameters
    ----------
    alpha : float
        Zipf exponent, > 0.
    data : numpy.ndarray
        Observed producer counts K, each in 1..n.
    n : int
        Cutoff: largest possible K.

    Returns
    -------
    float
        -log L = alpha * sum(log K) + len(data) * log H(n, alpha).
    """
    H = np.sum(np.arange(1, n + 1, dtype=float) ** -alpha)
    return alpha * np.log(data).sum() + len(data) * np.log(H)


def fit_zipf(data: np.ndarray, n: int | None = None) -> tuple[float, float, int]:
    """Maximum-likelihood Zipf exponent for a fixed cutoff n (default: max of the data).

    Values above n are impossible under the model and are dropped.

    Parameters
    ----------
    data : numpy.ndarray
        Producer counts K >= 1 (the zero spike is fitted separately as p0).
    n : int, optional
        Cutoff. Defaults to max(data).

    Returns
    -------
    alpha : float
        Maximum-likelihood exponent, searched in [0.01, 10].
    alpha_se : float
        Its standard error from the observed Fisher information.
    n : int
        The cutoff used.
    """
    n = int(data.max()) if n is None else int(n)
    kept = data[data <= n]
    alpha = minimize_scalar(zipf_nll, bounds=(0.01, 10), args=(kept, n), method="bounded").x
    h = 1e-4    # finite-difference step for the second derivative
    curvature = (zipf_nll(alpha + h, kept, n) - 2 * zipf_nll(alpha, kept, n)
                 + zipf_nll(alpha - h, kept, n)) / h**2
    return alpha, 1 / np.sqrt(curvature), n


def zipf_prod_pmf(alpha: float, n: int, p0: float) -> np.ndarray:
    """Zero-inflated Zipf pmf indexed by K = 0..n, ready for `pgf`.

    Parameters
    ----------
    alpha : float
        Zipf exponent (from `fit_zipf`).
    n : int
        Cutoff.
    p0 : float
        P(K = 0), the share of metabolites with no internal producer.

    Returns
    -------
    numpy.ndarray
        pmf, shape (n + 1,), summing to 1.
    """
    return np.concatenate([[p0], (1 - p0) * zipfian.pmf(np.arange(1, n + 1), alpha, n)])
