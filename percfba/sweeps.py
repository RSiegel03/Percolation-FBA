"""FBA sweeps that remove reactions or nutrients at random, and the statistics behind them.

Sweeps (each runs many FBA problems: minutes to hours, never call one to test something):

    essentiality       essential reactions and exchanges (E, E_m)            notebook B3
    complexity_sweep   per-replicate threshold n*_phi over random reaction orders   B4
    richness_sweep     per-replicate threshold n*_f over random nutrient orders     B7
    joint_sweep        fraction of replicates that grow on a (f, phi) grid           B8
    mu_sweep           growth rate along complexity, on the complexity orders        B5
    mu_richness_sweep, mu_joint_sweep   growth rate along richness / on the joint grid,
                       on orders replayed from the richness / joint seeds

Each sweep takes a `percfba.model.ModelSetup` (or its model) on the complete medium and
draws its random numbers in the notebooks' order, so the same seed and n_reps reproduce the
cached data/*.npz. The helpers `bisect_threshold`, `p_grow` and `wilson` need no FBA.
Reads and writes no files; `percfba.run` saves the results. Targeted removal (C1) is in
`percfba.targeted`.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Callable, NamedTuple, Sequence

import numpy as np

from .progress import Progress

Log = Callable[[str], None] | None


def bisect_threshold(test: Callable[[int], bool], n_max: int) -> int:
    """Smallest n in [0, n_max] for which test(n) is True, for a monotone test.

    The test must be False ... False True ... True in n. Returns n_max + 1 if test(n_max)
    is False. Needs about log2(n_max) calls of `test`.

    Parameters
    ----------
    test : callable
        test(n) -> bool, monotone in n (e.g. "grows with the first n reactions kept").
    n_max : int
        Largest n to try, >= 0.

    Returns
    -------
    int
        The threshold n*, in [0, n_max + 1].
    """
    if not test(n_max):
        return n_max + 1
    lo, hi = -1, n_max
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if test(mid):
            hi = mid
        else:
            lo = mid
    return hi


def wilson(p: np.ndarray, n: int, z: float = 1.96) -> tuple[np.ndarray, np.ndarray]:
    """Wilson score interval (95 % for z = 1.96) for a proportion p from n replicates.

    Parameters
    ----------
    p : numpy.ndarray
        Observed proportions in [0, 1], any shape.
    n : int
        Replicates behind each proportion.
    z : float, default 1.96
        Normal quantile of the interval.

    Returns
    -------
    lower : numpy.ndarray
        Interval bounds, same shape as p.
    upper : numpy.ndarray
        Interval bounds, same shape as p.
    """
    p = np.asarray(p, float)
    centre = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    half_width = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    return centre - half_width, centre + half_width


def p_grow(threshold_index: Sequence[int], n_total: int, grid: Sequence[float]) -> np.ndarray:
    """Fraction of replicates that grow at each grid fraction, from their thresholds.

    Replicate i grows at fraction g if floor(g * n_total) >= threshold_index[i]
    (the 1e-9 guards against g * n_total landing just below an integer).

    Parameters
    ----------
    threshold_index : sequence of int
        Per-replicate threshold n*_i, shape (n_reps,).
    n_total : int
        N (reactions) or M (exchanges): the count the grid fractions refer to.
    grid : sequence of float
        Fractions phi or f in [0, 1], shape (n_grid,).

    Returns
    -------
    numpy.ndarray
        P_grow at each grid point, shape (n_grid,).
    """
    keep = np.floor(np.asarray(grid) * n_total + 1e-9)
    return (keep[None, :] >= np.asarray(threshold_index)[:, None]).mean(axis=0)


class MuSweep(NamedTuple):
    """Growth rate along complexity, returned by `mu_sweep`.

    Attributes
    ----------
    growth_rate : numpy.ndarray
        mu[i, j] = growth / full growth, shape (n_reps, n_grid); NaN where replicate i
        does not grow.
    mean_growth_rate : numpy.ndarray
        mu_bar[j], mean over growing replicates, shape (n_grid,).
    growth_rate_sd : numpy.ndarray
        SD over growing replicates (ddof = 1), shape (n_grid,).
    n_not_viable : numpy.ndarray
        Replicates that do not grow at each grid point, shape (n_grid,).
    """
    growth_rate: np.ndarray        # mu[i, j], NaN where replicate i does not grow
    mean_growth_rate: np.ndarray   # mu_bar[j], mean over growing replicates
    growth_rate_sd: np.ndarray     # SD over growing replicates (ddof = 1)
    n_not_viable: np.ndarray       # replicates that do not grow at j


def mu_sweep(model, internal: Sequence[str], orders: np.ndarray,
             threshold_index: Sequence[int], n_internal: int,
             complexity_grid: Sequence[float], full_growth_rate: float,
             log: Log = None) -> MuSweep:
    """Growth rate along complexity, on the complexity sweep's orders (notebook B5).

    For replicate i, the reactions `internal[orders[i][n:]]` are knocked out with
    n = int(phi * n_internal), and mu[i, j] = growth / full_growth_rate. FBA runs only where
    the replicate grows (n >= threshold_index[i]), so no bisection is needed.

    Parameters
    ----------
    model : cobra.Model
        Model on the complete medium.
    internal : sequence of str
        Internal reaction ids, length N.
    orders : numpy.ndarray
        Reaction orders of the complexity sweep, shape (n_reps, N).
    threshold_index : sequence of int
        n*_i from the complexity sweep, shape (n_reps,).
    n_internal : int
        N.
    complexity_grid : sequence of float
        phi values in [0, 1], shape (n_grid,).
    full_growth_rate : float
        Growth with every reaction present (1/h), used to normalise mu.
    log : callable, optional
        Progress printer; None for silence.

    Returns
    -------
    MuSweep
        Per-replicate mu and its mean, SD and non-viable count along phi.
    """
    mu = np.full((len(orders), len(complexity_grid)), np.nan)
    progress = Progress(len(orders), "mu", log)
    for i, order in enumerate(orders):
        for j, phi in enumerate(complexity_grid):
            n = int(phi * n_internal)        # int(), not p_grow's floor + 1e-9, as in B5
            if n >= threshold_index[i]:
                with model:
                    for k in order[n:]:
                        model.reactions.get_by_id(internal[k]).bounds = (0, 0)
                    mu[i, j] = model.slim_optimize(error_value=0.0) / full_growth_rate
        progress.step()
    mean, sd, _ = mu_stats(mu)
    return MuSweep(mu, mean, sd, np.isnan(mu).sum(axis=0))


def mu_stats(mu: np.ndarray, axis: int = 0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Mean, SD (ddof = 1) and count of growing replicates along `axis`; NaN = not growing.

    The SD is NaN where fewer than two replicates grow.

    Parameters
    ----------
    mu : numpy.ndarray
        Growth rates, NaN where a replicate does not grow.
    axis : int, default 0
        Replicate axis.

    Returns
    -------
    mean : numpy.ndarray
        Mean and SD over growing replicates.
    sd : numpy.ndarray
        Mean and SD over growing replicates.
    n_viable : numpy.ndarray
        Number of growing replicates.
    """
    n_viable = np.isfinite(mu).sum(axis=axis)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # empty slices and ddof warnings
        return np.nanmean(mu, axis=axis), np.nanstd(mu, axis=axis, ddof=1), n_viable


# The richness and joint sweeps never stored their random orders. These two functions
# replay the random number generator exactly as those sweeps consume it (bisection draws
# no random numbers), so the growth rates are measured on the same replicates.
def richness_orders(exchanges: Sequence[str], n_reps: int, seed: int = 2) -> list[list[str]]:
    """The richness sweep's nutrient order (exchange ids) for each replicate.

    Parameters
    ----------
    exchanges : sequence of str
        Exchange reaction ids, length M, in the order the sweep used.
    n_reps : int
        Replicates.
    seed : int, default 2
        Seed of the richness sweep.

    Returns
    -------
    list of list of str
        n_reps permutations of `exchanges`.
    """
    rng = np.random.default_rng(seed)
    n_exchanges = len(exchanges)
    return [[exchanges[j] for j in rng.permutation(n_exchanges)] for _ in range(n_reps)]


def joint_orders(n_internal: int, exchanges: Sequence[str], n_reps: int,
                 seed: int = 3) -> list[tuple[np.ndarray, list[str]]]:
    """The joint sweep's (reaction order, nutrient order) for each replicate.

    Parameters
    ----------
    n_internal : int
        N, internal reactions.
    exchanges : sequence of str
        Exchange reaction ids, length M.
    n_reps : int
        Replicates.
    seed : int, default 3
        Seed of the joint sweep.

    Returns
    -------
    list of tuple
        Per replicate: (reaction order, int array of shape (N,); nutrient order, list of M ids).
    """
    rng = np.random.default_rng(seed)
    n_exchanges = len(exchanges)
    out = []
    for _ in range(n_reps):
        order = rng.permutation(n_internal)                                  # first draw
        nutrient_order = [exchanges[j] for j in rng.permutation(n_exchanges)]  # second draw
        out.append((order, nutrient_order))
    return out


def _open_only(model, exchanges: Sequence[str], open_ids: set[str]) -> None:
    """Open the exchanges in `open_ids` for uptake and close the rest (inside a `with model`)."""
    from .model import UPTAKE

    for rid in exchanges:
        model.reactions.get_by_id(rid).lower_bound = UPTAKE if rid in open_ids else 0.0


def mu_richness_sweep(model, exchanges: Sequence[str], nutrient_orders: Sequence[Sequence[str]],
                      richness_grid: Sequence[float], full_growth_rate: float,
                      log: Log = None) -> np.ndarray:
    """Growth rate along richness, with every internal reaction present.

    For replicate i, the first floor(f * M) exchanges of nutrient_orders[i] are open
    (p_grow's rounding, as Fig. 4 uses); mu[i, j] = growth / full_growth_rate, NaN where the
    network does not grow. Richness is walked from high to low and stops at the first f
    without growth, because fewer nutrients cannot restore growth.

    Parameters
    ----------
    model : cobra.Model
        Model on the complete medium.
    exchanges : sequence of str
        Exchange reaction ids, length M.
    nutrient_orders : sequence of sequence of str
        Per-replicate nutrient orders (`richness_orders`).
    richness_grid : sequence of float
        f values in [0, 1], shape (n_grid,).
    full_growth_rate : float
        Growth on the complete medium (1/h).
    log : callable, optional
        Progress printer.

    Returns
    -------
    numpy.ndarray
        mu, shape (n_reps, n_grid).
    """
    from .model import EPS

    keep = np.floor(np.asarray(richness_grid) * len(exchanges) + 1e-9).astype(int)
    mu = np.full((len(nutrient_orders), len(richness_grid)), np.nan)
    progress = Progress(len(nutrient_orders), "mu richness", log)
    for i, nutrient_order in enumerate(nutrient_orders):
        for j in reversed(range(len(richness_grid))):
            with model:
                _open_only(model, exchanges, set(nutrient_order[:keep[j]]))
                growth = model.slim_optimize(error_value=0.0)
            if growth <= EPS:
                break
            mu[i, j] = growth / full_growth_rate
        progress.step()
    return mu


def mu_joint_sweep(model, internal: Sequence[str], exchanges: Sequence[str],
                   orders: Sequence[tuple[np.ndarray, Sequence[str]]],
                   richness_grid: Sequence[float], complexity_grid: Sequence[float],
                   full_growth_rate: float, log: Log = None) -> np.ndarray:
    """Growth rate on the joint (richness, complexity) grid, on `joint_orders` replicates.

    The first int(f * M) exchanges of the nutrient order are open (as the joint sweep) and
    the first floor(phi * N) reactions of the reaction order are kept. mu = growth /
    full_growth_rate, NaN where the network does not grow. Complexity is walked from high
    to low and stops at the first phi without growth.

    Parameters
    ----------
    model : cobra.Model
        Model on the complete medium.
    internal : sequence of str
        Internal (N) and exchange (M) reaction ids.
    exchanges : sequence of str
        Internal (N) and exchange (M) reaction ids.
    orders : sequence of tuple
        Per-replicate (reaction order, nutrient order) from `joint_orders`.
    richness_grid : sequence of float
        f and phi values, shapes (n_f,) and (n_phi,).
    complexity_grid : sequence of float
        f and phi values, shapes (n_f,) and (n_phi,).
    full_growth_rate : float
        Growth on the complete medium (1/h).
    log : callable, optional
        Progress printer.

    Returns
    -------
    numpy.ndarray
        mu, shape (n_reps, n_f, n_phi).
    """
    from .model import EPS

    n_internal, n_exchanges = len(internal), len(exchanges)
    richness_grid, complexity_grid = np.asarray(richness_grid), np.asarray(complexity_grid)
    keep = np.floor(complexity_grid * n_internal + 1e-9).astype(int)
    mu = np.full((len(orders), len(richness_grid), len(complexity_grid)), np.nan)
    progress = Progress(len(orders), "mu joint", log)
    for i, (order, nutrient_order) in enumerate(orders):
        for a, f in enumerate(richness_grid):
            with model:
                _open_only(model, exchanges, set(nutrient_order[:int(f * n_exchanges)]))
                for b in reversed(range(len(complexity_grid))):
                    with model:
                        for k in order[keep[b]:]:
                            model.reactions.get_by_id(internal[k]).bounds = (0, 0)
                        growth = model.slim_optimize(error_value=0.0)
                    if growth <= EPS:
                        break
                    mu[i, a, b] = growth / full_growth_rate
        progress.step()
    return mu


def logistic_fit(grid: Sequence[float], p: Sequence[float]) -> tuple[float, float]:
    """Fit P = 1 / (1 + exp(-(g - g_c) / s)) to a growth curve; returns (g_c, s).

    Used only for a log line of the complexity sweep.

    Parameters
    ----------
    grid : sequence of float
        Control-parameter values g.
    p : sequence of float
        P_grow at each g.

    Returns
    -------
    g_c : float
        Midpoint, in [0, 1].
    s : float
        Width, in [1e-4, 1].
    """
    from scipy.optimize import curve_fit

    def logistic(g, g_c, s):
        return 1 / (1 + np.exp(-(g - g_c) / s))

    (g_c, s), _ = curve_fit(logistic, grid, p, p0=[np.interp(0.5, p, grid), 0.05],
                            bounds=([0, 1e-4], [1, 1]), maxfev=10_000)
    return g_c, s


@dataclass
class Essentiality:
    """Essential reactions (knockout stops growth) and the ids behind each count.

    Attributes
    ----------
    n_essential_complete : int
        E: essential internal reactions on the complete medium.
    n_essential_minimal : int
        Essential internal reactions on the reference minimal medium.
    n_essential_exchanges : int
        E_m: essential exchanges on the complete medium.
    ids_complete : list of str
        The sorted reaction ids behind each count.
    ids_minimal : list of str
        The sorted reaction ids behind each count.
    ids_exchanges : list of str
        The sorted reaction ids behind each count.
    """
    n_essential_complete: int        # E: internal reactions, complete medium
    n_essential_minimal: int         # internal reactions, reference minimal medium
    n_essential_exchanges: int       # E_m: exchanges, complete medium
    ids_complete: list[str]
    ids_minimal: list[str]
    ids_exchanges: list[str]

    def as_record(self) -> dict:
        """The fields under the data keys of model_summary_<model>.json.

        Returns
        -------
        dict
            Keys E_complete, E_minimal, E_m, ids_complete, ids_minimal, ids_m.
        """
        return dict(E_complete=self.n_essential_complete, E_minimal=self.n_essential_minimal,
                    E_m=self.n_essential_exchanges, ids_complete=self.ids_complete,
                    ids_minimal=self.ids_minimal, ids_m=self.ids_exchanges)


def essentiality(setup) -> Essentiality:
    """Single knockouts of every internal reaction (complete and minimal medium) and of
    every exchange (complete medium) (notebook B3).

    Parameters
    ----------
    setup : percfba.model.ModelSetup
        Model on the complete medium, with its reaction lists and reference medium.

    Returns
    -------
    Essentiality
        E, E_m and the essential ids.
    """
    from cobra.flux_analysis import single_reaction_deletion

    from .model import EPS, grows_with_nutrients

    model, internal, exchanges = setup.model, setup.internal, setup.exchanges
    with model:
        knockouts_complete = single_reaction_deletion(model, reaction_list=internal)
    with model:
        model.medium = setup.ref_medium
        knockouts_minimal = single_reaction_deletion(model, reaction_list=internal)
    essential_exchanges = [rid for rid in exchanges
                           if not grows_with_nutrients(model, set(exchanges) - {rid}, exchanges)]

    def essential_ids(df) -> list[str]:
        # single_reaction_deletion's "ids" column holds one-element sets
        return sorted(next(iter(i)) for i in df.loc[df["growth"].fillna(0) < EPS, "ids"])

    ids_complete, ids_minimal = essential_ids(knockouts_complete), essential_ids(knockouts_minimal)
    return Essentiality(len(ids_complete), len(ids_minimal), len(essential_exchanges),
                        ids_complete, ids_minimal, sorted(essential_exchanges))


def complexity_sweep(setup, n_reps: int = 100, seed: int = 1,
                     log: Log = None) -> tuple[np.ndarray, np.ndarray]:
    """Per-replicate complexity threshold over random reaction orders (notebook B4).

    Replicate i keeps the first n reactions of a random order. Growth is monotone in n,
    so the threshold n*_i comes from bisection (about log2(N) FBA solves).
    Parameters
    ----------
    setup : percfba.model.ModelSetup
        Model on the complete medium.
    n_reps : int, default 100
        Replicates (random orders).
    seed : int, default 1
        Seed of the orders.
    log : callable, optional
        Progress printer.

    Returns
    -------
    orders : numpy.ndarray
        Reaction orders as indices into `setup.internal`, int, shape (n_reps, N).
    threshold_index : numpy.ndarray
        n*_i, the fewest kept reactions that allow growth, int, shape (n_reps,).
    """
    from .model import grows_without

    model, internal = setup.model, setup.internal
    rng = np.random.default_rng(seed)
    n_internal = len(internal)
    orders, threshold_index = [], []
    progress = Progress(n_reps, "complexity", log)
    for _ in range(n_reps):
        order = rng.permutation(n_internal)

        def grows_keeping(n: int) -> bool:
            return grows_without(model, [internal[k] for k in order[n:]])

        threshold_index.append(bisect_threshold(grows_keeping, n_internal))
        orders.append(order)
        progress.step()
    return np.array(orders), np.array(threshold_index)


def richness_sweep(setup, n_reps: int = 100, seed: int = 2, log: Log = None) -> np.ndarray:
    """Per-replicate richness threshold over random nutrient orders (notebook B7).

    Every internal reaction is present. The threshold n*_f,i is the fewest open exchanges
    (first in the replicate's order) that allow growth; f*_i = n*_f,i / M.
    Parameters
    ----------
    setup : percfba.model.ModelSetup
        Model on the complete medium.
    n_reps : int, default 100
        Replicates.
    seed : int, default 2
        Seed of the nutrient orders.
    log : callable, optional
        Progress printer.

    Returns
    -------
    numpy.ndarray
        n*_f,i, int, shape (n_reps,).
    """
    from .model import grows_with_nutrients

    model, exchanges = setup.model, setup.exchanges
    rng = np.random.default_rng(seed)
    n_exchanges = len(exchanges)
    threshold_index = []
    progress = Progress(n_reps, "richness", log)
    for _ in range(n_reps):
        nutrient_order = [exchanges[j] for j in rng.permutation(n_exchanges)]
        threshold_index.append(bisect_threshold(
            lambda n: grows_with_nutrients(model, nutrient_order[:n], exchanges), n_exchanges))
        progress.step()
    return np.array(threshold_index)


def joint_sweep(setup, richness_grid: Sequence[float], complexity_grid: Sequence[float],
                n_reps: int = 20, seed: int = 3, log: Log = None) -> np.ndarray:
    """Fraction of replicates that grow on the joint (richness, complexity) grid (notebook B8).

    Each replicate draws a reaction order and then a nutrient order. For each richness f the
    first int(f * M) exchanges are open and the complexity threshold is found by bisection.
    Parameters
    ----------
    setup : percfba.model.ModelSetup
        Model on the complete medium.
    richness_grid : sequence of float
        f and phi values in [0, 1], shapes (n_f,) and (n_phi,).
    complexity_grid : sequence of float
        f and phi values in [0, 1], shapes (n_f,) and (n_phi,).
    n_reps : int, default 20
        Replicates.
    seed : int, default 3
        Seed of the orders.
    log : callable, optional
        Progress printer.

    Returns
    -------
    numpy.ndarray
        P_grow, shape (n_f, n_phi).
    """
    from .model import EPS

    model, internal, exchanges = setup.model, setup.internal, setup.exchanges
    n_internal, n_exchanges = len(internal), len(exchanges)
    richness_grid, complexity_grid = np.asarray(richness_grid), np.asarray(complexity_grid)
    rng = np.random.default_rng(seed)
    viable = np.zeros((len(richness_grid), len(complexity_grid)))
    progress = Progress(n_reps, "joint", log)
    for _ in range(n_reps):
        order = rng.permutation(n_internal)
        nutrient_order = [exchanges[j] for j in rng.permutation(n_exchanges)]
        for a, f in enumerate(richness_grid):
            open_ids = set(nutrient_order[:int(f * n_exchanges)])

            def grows_keeping(n: int) -> bool:
                with model:
                    _open_only(model, exchanges, open_ids)
                    for k in order[n:]:
                        model.reactions.get_by_id(internal[k]).bounds = (0, 0)
                    return model.slim_optimize(error_value=0.0) > EPS

            threshold = bisect_threshold(grows_keeping, n_internal)
            viable[a] += np.floor(complexity_grid * n_internal + 1e-9) >= threshold
        progress.step()
    return viable / n_reps
