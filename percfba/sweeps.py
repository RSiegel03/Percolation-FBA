"""Sweep helpers: threshold bisection and P_grow from per-replicate thresholds.

`bisect_threshold` and `logistic_fit` are notebook cell 1 verbatim. `p_grow` and `wilson`
are cell 1's `p_from_thresholds` and `binom_ci` as they were written in
figures/fig03_complexity.py (same maths); the notebook names are kept as aliases.

FBA sweeps, copied from MOCS1_Project_Percolation_Sims_{ECcore,iML}.ipynb (the two
notebooks' cells are identical apart from MODEL_ID and plotting):
    essentiality      cell B3   E_complete, E_minimal, E_m
    complexity_sweep  cell B4   random reaction orders, thresholds n*_i (bisection)
    mu_sweep          cell B5   conditional growth rate (reuses B4's orders)
    mu_richness_sweep, mu_joint_sweep   (no notebook cell) mu along B7 / on B8's grid, on
                      orders replayed from the B7 / B8 seeds (richness_orders, joint_orders)
    richness_sweep    cell B7   random nutrient orders, thresholds n*_f,i (bisection)
    joint_sweep       cell B8   (f, phi) viability grid
The only changes: notebook globals became arguments (`ns` is the `percfba.model.load()`
namespace), `log` replaces print, and the plotting / mean-field / np.savez parts live in
percfba/run.py. The RNG calls are in the notebook's order, so the same seed and
n_reps reproduce the cached data/*.npz. C1 is percfba.targeted.targeted_sweep.

All of these run FBA (minutes to hours): never call them to test something. The model must
be on the complete medium, as `percfba.model.load` leaves it.
"""
from __future__ import annotations

import warnings

import numpy as np


def bisect_threshold(test, n_max):
    """Smallest n in [0, n_max] with test(n) True, for a monotone test
    (False ... False True ... True). Returns n_max + 1 if test(n_max) is False.
    About log2(n_max) calls."""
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


def wilson(p, n, z=1.96):
    """Wilson 95% band for a proportion p estimated from n replicates."""
    p = np.asarray(p, float)
    c = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    return c - h, c + h


def p_grow(nstar, n_total, grid):
    """P_grow on a grid of fractions, from per-replicate thresholds n*_i.
    Replicate i grows at fraction g iff floor(g * n_total) >= n*_i."""
    keep = np.floor(np.asarray(grid) * n_total + 1e-9)
    return (keep[None, :] >= np.asarray(nstar)[:, None]).mean(axis=0)


def mu_sweep(model, internal, orders, nstar, n_total, phis_mu, mu_full, log=None):
    """B5: conditional growth rate. Reuses B4's random orders and thresholds (no bisection).

    mu[i, j] = FBA growth / mu_full with reactions internal[order_i[n:]] knocked out,
    n = int(phis_mu[j] * n_total), solved only where replicate i is viable (n >= nstar[i]);
    NaN elsewhere. `model` must be on the complete medium (as `percfba.model.load` leaves it).
    Returns (mu, mu_bar), with mu_bar the nanmean over replicates (NaN where none is viable).
    """
    N = n_total
    mu = np.full((len(orders), len(phis_mu)), np.nan)
    for i, order in enumerate(orders):
        for j, p in enumerate(phis_mu):
            n = int(p * N)                      # as in B5 (not p_grow's floor + 1e-9)
            if n >= nstar[i]:
                with model:
                    for jj in order[n:]:
                        model.reactions.get_by_id(internal[jj]).bounds = (0, 0)
                    mu[i, j] = model.slim_optimize(error_value=0.0) / mu_full
        if log is not None and (i + 1) % 10 == 0:
            log(f"{i + 1}/{len(orders)} replicates")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # "Mean of empty slice"
        mu_bar = np.nanmean(mu, axis=0)
        mu_std = np.nanstd(mu, axis=0, ddof=1)
        mu_n = np.isnan(mu).sum(axis=0)

    return mu, mu_bar, mu_std, mu_n


def mu_stats(mu, axis=0):
    """mu_bar (nanmean), mu_std (nanstd, ddof=1) and n_viable over replicates (axis 0).
    NaN means not viable. mu_std is NaN where n_viable < 2."""
    n_viable = np.isfinite(mu).sum(axis=axis)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # empty slices / ddof
        return np.nanmean(mu, axis=axis), np.nanstd(mu, axis=axis, ddof=1), n_viable


# ------------------------------------------------- mu for the richness and joint sweeps
# B7 and B8 never stored their random orders, so these replay the RNG exactly as
# richness_sweep / joint_sweep consume it (bisection draws no random numbers).
def richness_orders(exchanges, n_reps, seed=2):
    """B7's nutrient order (list of exchange ids) for each replicate."""
    rng = np.random.default_rng(seed)
    M = len(exchanges)
    return [[exchanges[j] for j in rng.permutation(M)] for _ in range(n_reps)]


def joint_orders(n_internal, exchanges, n_reps, seed=3):
    """B8's (reaction order, nutrient order) for each replicate, in the RNG order of B8."""
    rng = np.random.default_rng(seed)
    M = len(exchanges)
    out = []
    for _ in range(n_reps):
        order = rng.permutation(n_internal)
        ex_order = [exchanges[j] for j in rng.permutation(M)]
        out.append((order, ex_order))
    return out


def mu_richness_sweep(model, exchanges, ex_orders, fs, mu_full, log=None):
    """Conditional growth rate along the richness sweep (B7 setup: all internal reactions on).

    mu[i, j] = FBA growth / mu_full with only the first floor(fs[j] * M) exchanges of
    ex_orders[i] open for uptake (p_grow's rounding, as fig04); NaN where it does not grow.
    f is walked from high to low and stops at the first non-growing f: fewer nutrients
    cannot restore growth (the monotonicity B7's bisection already assumes).
    Returns mu, shape (len(ex_orders), len(fs))."""
    from .model import EPS, UPTAKE

    M = len(exchanges)
    keep = np.floor(np.asarray(fs) * M + 1e-9).astype(int)
    mu = np.full((len(ex_orders), len(fs)), np.nan)
    for i, ex_order in enumerate(ex_orders):
        for j in reversed(range(len(fs))):
            open_ex = set(ex_order[:keep[j]])
            with model:
                for rid in exchanges:
                    model.reactions.get_by_id(rid).lower_bound = UPTAKE if rid in open_ex else 0.0
                g = model.slim_optimize(error_value=0.0)
            if g <= EPS:
                break
            mu[i, j] = g / mu_full
        if log is not None and (i + 1) % 10 == 0:
            log(f"{i + 1}/{len(ex_orders)} replicates")
    return mu


def mu_joint_sweep(model, internal, exchanges, orders, f_vals, phi_vals, mu_full, log=None):
    """Conditional growth rate on the joint (f, phi) grid (B8 setup).

    For replicate i = (order, ex_order) from joint_orders: the first int(f * M) exchanges
    are open (as B8) and the first floor(phi * N) reactions of `order` are kept (B8's
    viability rounding). mu[i, a, b] = growth / mu_full, NaN where it does not grow.
    phi is walked from high to low and stops at the first non-growing phi (monotone, as
    B8's bisection assumes). Returns mu, shape (len(orders), len(f_vals), len(phi_vals))."""
    from .model import EPS, UPTAKE

    N, M = len(internal), len(exchanges)
    f_vals, phi_vals = np.asarray(f_vals), np.asarray(phi_vals)
    keep = np.floor(phi_vals * N + 1e-9).astype(int)
    mu = np.full((len(orders), len(f_vals), len(phi_vals)), np.nan)
    for i, (order, ex_order) in enumerate(orders):
        for a_, f in enumerate(f_vals):
            open_ex = set(ex_order[:int(f * M)])
            with model:
                for rid in exchanges:
                    model.reactions.get_by_id(rid).lower_bound = UPTAKE if rid in open_ex else 0.0
                for b in reversed(range(len(phi_vals))):
                    with model:
                        for j in order[keep[b]:]:
                            model.reactions.get_by_id(internal[j]).bounds = (0, 0)
                        g = model.slim_optimize(error_value=0.0)
                    if g <= EPS:
                        break
                    mu[i, a_, b] = g / mu_full
        if log is not None:
            log(f"{i + 1}/{len(orders)} replicates")
    return mu


def logistic_fit(grid, p):
    """Fit P = 1 / (1 + exp(-(g - g_c) / s)); returns (g_c, s). (Cell 1; B4 printout only.)"""
    from scipy.optimize import curve_fit

    f = lambda g, gc, s: 1 / (1 + np.exp(-(g - gc) / s))
    (gc, s), _ = curve_fit(f, grid, p, p0=[np.interp(0.5, p, grid), 0.05],
                           bounds=([0, 1e-4], [1, 1]), maxfev=10_000)
    return gc, s


# ---------------------------------------------------------------- B3
def essentiality(ns):
    """B3: essential internal reactions on the complete (E_complete) and reference minimal
    (E_minimal) medium, and essential exchanges on the complete medium (E_m).
    Returns dict(E_complete, E_minimal, E_m) and the sorted reaction IDs behind each count
    (ids_complete, ids_minimal, ids_m)."""
    from cobra.flux_analysis import single_reaction_deletion

    from .model import EPS, grows_with_nutrients

    model, internal, exchanges = ns.model, ns.internal, ns.exchanges
    with model:
        ko = single_reaction_deletion(model, reaction_list=internal)
    E_complete = int((ko["growth"].fillna(0) < EPS).sum())
    with model:
        model.medium = ns.ref_medium
        ko_min = single_reaction_deletion(model, reaction_list=internal)
    E_minimal = int((ko_min["growth"].fillna(0) < EPS).sum())
    ids_m = [rxn_id for rxn_id in exchanges
             if not grows_with_nutrients(model, set(exchanges) - {rxn_id}, exchanges)]

    def ids(df):   # single_reaction_deletion's "ids" column holds one-element sets
        return sorted(next(iter(i)) for i in df.loc[df["growth"].fillna(0) < EPS, "ids"])

    return dict(E_complete=E_complete, E_minimal=E_minimal, E_m=len(ids_m),
                ids_complete=ids(ko), ids_minimal=ids(ko_min), ids_m=sorted(ids_m))


# ---------------------------------------------------------------- B4
def complexity_sweep(ns, n_reps=100, seed=1, log=None):
    """B4: one random order of internal reactions per replicate; keeping the first n is
    monotone, so phi*_i comes from ~log2(N) FBA solves.
    Returns (orders, nstar_fba): int arrays of shape (n_reps, N) and (n_reps,)."""
    from .model import grows_without

    model, internal = ns.model, ns.internal
    rng = np.random.default_rng(seed)
    N = len(internal)
    orders, nstar_fba = [], []
    for i in range(n_reps):
        order = rng.permutation(N)
        off_after = lambda n: [internal[j] for j in order[n:]]   # knock out all after n
        nstar_fba.append(bisect_threshold(lambda n: grows_without(model, off_after(n)), N))
        orders.append(order)
        if log is not None and (i + 1) % 10 == 0:
            log(f"{i + 1}/{n_reps} replicates")
    return np.array(orders), np.array(nstar_fba)


# ---------------------------------------------------------------- B7
def richness_sweep(ns, n_reps=100, seed=2, log=None):
    """B7: one random order of exchanges per replicate, all internal reactions present;
    threshold n*_f,i = fewest open exchanges (first in the order) that allow growth.
    Returns nstar_f, an int array of shape (n_reps,); f*_i = nstar_f / M."""
    from .model import grows_with_nutrients

    model, exchanges = ns.model, ns.exchanges
    rng = np.random.default_rng(seed)
    M = len(exchanges)
    nstar_f = []
    for i in range(n_reps):
        ex_order = [exchanges[j] for j in rng.permutation(M)]
        nstar_f.append(bisect_threshold(
            lambda n: grows_with_nutrients(model, ex_order[:n], exchanges), M))
        if log is not None and (i + 1) % 10 == 0:
            log(f"{i + 1}/{n_reps} replicates")
    return np.array(nstar_f)


# ---------------------------------------------------------------- B8
def joint_sweep(ns, f_vals, phi_vals, n_reps=20, seed=3, log=None):
    """B8: joint (phi, f) phase diagram. Each replicate draws one reaction order, then one
    nutrient order (in that RNG order); for each f the first int(f * M) exchanges are open
    and phi is bisected. The notebooks used f_vals = linspace(0, 1, 25) and
    phi_vals = linspace(0, 1, 25) (textbook) or linspace(0, 1, 50) (iML1515).
    Returns viable, shape (len(f_vals), len(phi_vals)): fraction of replicates that grow."""
    from .model import EPS, UPTAKE

    model, internal, exchanges = ns.model, ns.internal, ns.exchanges
    N, M = len(internal), len(exchanges)
    f_vals, phi_vals = np.asarray(f_vals), np.asarray(phi_vals)
    rng = np.random.default_rng(seed)
    viable = np.zeros((len(f_vals), len(phi_vals)))
    for i in range(n_reps):
        order = rng.permutation(N)
        ex_order = [exchanges[j] for j in rng.permutation(M)]
        for a_, f in enumerate(f_vals):
            open_ex = set(ex_order[:int(f * M)])

            def test(n):
                with model:
                    for rid in exchanges:
                        model.reactions.get_by_id(rid).lower_bound = UPTAKE if rid in open_ex else 0.0
                    for j in order[n:]:
                        model.reactions.get_by_id(internal[j]).bounds = (0, 0)
                    return model.slim_optimize(error_value=0.0) > EPS

            n_star = bisect_threshold(test, N)
            viable[a_] += np.floor(phi_vals * N + 1e-9) >= n_star
        if log is not None:
            log(f"{i + 1}/{n_reps} replicates")
    viable /= n_reps
    return viable


binom_ci = wilson               # notebook name (cell 1)
p_from_thresholds = p_grow      # notebook name (cell 1)
