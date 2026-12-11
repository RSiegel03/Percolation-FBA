"""Mean-field AND-OR percolation, empirical degree pmfs and the Zipf producer fit.

Copied from MOCS1_Project_Percolation_Sims_{ECcore,iML}.ipynb cells A2, B2 (cell 10)
and B2c. The only change: B2's cell body is wrapped in `degree_pmfs()`.
Needs only numpy and scipy.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import zipfian

# ---------------------------------------------------------------- A2
# Analytical (mean-field) AND-OR percolation
# y = phi * G_R(x)                       reaction works: present AND all substrates available
# x = f + (1 - f) * [1 - G_M(1 - y)]     metabolite available: supplied OR any producer works
# Iterate from x = f (the branch reachable by growing from the nutrients).
# At the fixed point the producible fraction S equals x.

def pmf_from_degrees(degrees):
    """Degree samples -> pmf array indexed by degree."""
    d = np.bincount(np.asarray(degrees, int))
    return d / d.sum()


def pgf(pmf):
    """Generating function G(z) = sum_k pmf[k] z^k. k is the degree value per discrete value, z is the degree to evaluate"""
    c = np.asarray(pmf, float)[::-1] / np.sum(pmf)
    return lambda z: np.polyval(c, z)


def mean_field(phi, f, G_R, G_M, tol=1e-12, max_iter=100_000):
    x = f
    for _ in range(max_iter):
        y = phi * G_R(x)
        x_new = f + (1 - f) * (1 - G_M(1 - y))
        if abs(x_new - x) < tol:
            break
        x = x_new
    return x_new, y    # (S, y)


def mean_field_trajectory(phi, f, G_R, G_M, tol=1e-12, max_iter=100_000):
    """All iterates x_0 = f, x_1, ... x_T. x_t = P(metabolite makeable by a
    synthesis tree at most t reaction layers deep)."""
    xs = [f]
    for _ in range(max_iter):
        xs.append(f + (1 - f) * (1 - G_M(1 - phi * G_R(xs[-1]))))
        if abs(xs[-1] - xs[-2]) < tol:
            break
    return np.array(xs)


def convergence_depth(xs, frac=0.01):
    """Steps until x_t is within frac of the way to the fixed point
    (tolerance-independent version of 'number of iterations')."""
    gap = xs[-1] - xs
    return int(np.argmax(gap <= frac * max(gap[0], 1e-300)))


def steepest_point(xs, S):
    """Threshold of S(x) on a sweep grid: the steepest point of S.

    Returns xs[i + 1] for the interval i with the largest discrete slope
    dS/dx = diff(S) / diff(xs) (the right end of the step, as in notebook B4), or None
    when that slope has no interior peak (the steepest interval is the first or last
    one, so S has no jump inside the sweep range).
    """
    xs, S = np.asarray(xs, float), np.asarray(S, float)
    slope = np.diff(S) / np.diff(xs)
    i = int(np.argmax(slope))
    if i == 0 or i == len(slope) - 1:
        return None
    return float(xs[i + 1])


def phi_c(phis, S):
    """Mean-field complexity threshold phi_c: steepest point of S(phi), or None."""
    return steepest_point(phis, S)


def f_c(fs, S):
    """Mean-field richness threshold f_c: steepest point of S(f), or None."""
    return steepest_point(fs, S)


def mean_field_curve(phis, f, sub_pmf, prod_pmf):
    """S(phi) on a grid at fixed f, plus the threshold phi_c(phis, S) (None if no interior peak)."""
    G_R, G_M = pgf(sub_pmf), pgf(prod_pmf)
    S = np.array([mean_field(p, f, G_R, G_M)[0] for p in phis])
    return S, phi_c(phis, S)


def mean_field_f_curve(fs, phi, sub_pmf, prod_pmf):
    """S(f) on a grid at fixed phi, plus the threshold f_c(fs, S) (None if no interior peak)."""
    G_R, G_M = pgf(sub_pmf), pgf(prod_pmf)
    S = np.array([mean_field(phi, f, G_R, G_M)[0] for f in fs])
    return S, f_c(fs, S)


def mean_field_grid(phi_vals, f_vals, f_supplied, sub_pmf, prod_pmf, k):
    """B8: mean-field S^k on the (f, phi) grid, shape (len(f_vals), len(phi_vals)).
    Richness f supplies the fraction f * f_supplied of metabolites."""
    G_R, G_M = pgf(sub_pmf), pgf(prod_pmf)
    return np.array([[mean_field(p, f * f_supplied, G_R, G_M)[0] ** k for p in phi_vals]
                     for f in f_vals])


# A3 / B2d: example substrate pmf. 0% rxns have 0 substrates, 30% have 1, 50% have 2, 20% have 3
SYNTHETIC_SUB_PMF = np.array([0, .3, .5, .2])

# ---------------------------------------------------------------- B2 (cell 10)
# Currency metabolites are treated as always available (proposal assumption),
# so they are dropped from substrate counts and from the metabolite set.
CURRENCY = {"atp", "adp", "amp", "nad", "nadh", "nadp", "nadph", "h2o", "h", "coa"}
is_currency = lambda m: m.rsplit("_", 1)[0] in CURRENCY

# k = non-currency biomass precursors, as printed by B2 (cached here so figure
# scripts need no model; scripts/compute_meanfield_inputs.py checks it)
K_PRECURSORS = {"textbook": 12, "iML1515": 61}


def degree_pmfs(G, model, internal, exchanges, objective_ids):
    """Empirical degree distributions -> mean-field model (B2 cell body).

    Returns dict(emp_sub_pmf, emp_prod_pmf, n_producers, f_supplied, k, k_all,
    mets, non_currency, halves).
    """
    from .model import reaction_nodes

    mets = [n for n, d in G.nodes(data=True) if d["bipartite"] == 0]
    non_currency = [m for m in mets if not is_currency(m)]

    # internal reaction nodes (R, or R_fwd / R_rev); the graph's "internal" kind
    # also contains ATPM, so filter by our own list
    internal_set = set(internal)
    halves = [n for n in reaction_nodes(G) if G.nodes[n]["source"] in internal_set and G.nodes[n]["ub"] > 0]

    # reaction in-degree = #non-currency substrates; metabolite in-degree = #producers
    emp_sub_pmf = pmf_from_degrees([sum(not is_currency(m) for m in G.predecessors(n)) for n in halves])
    n_producers = {m: 0 for m in non_currency}
    for n in halves:
        for m in G.successors(n):
            if m in n_producers:
                n_producers[m] += 1
    emp_prod_pmf = pmf_from_degrees(list(n_producers.values()))

    # f in the equations is the fraction of metabolites supplied. At richness 1
    # that is (#metabolites with an exchange) / (#non-currency metabolites).
    nutrient_mets = {next(iter(model.reactions.get_by_id(r).metabolites)).id for r in exchanges}
    f_supplied = len(nutrient_mets - {m for m in nutrient_mets if is_currency(m)}) / len(non_currency)

    biomass = model.reactions.get_by_id(next(iter(objective_ids)))
    k = sum(1 for m, c in biomass.metabolites.items() if c < 0 and not is_currency(m.id))
    k_all = sum(1 for m, c in biomass.metabolites.items() if c < 0)
    return dict(emp_sub_pmf=emp_sub_pmf, emp_prod_pmf=emp_prod_pmf, n_producers=n_producers,
                f_supplied=f_supplied, k=k, k_all=k_all, mets=mets,
                non_currency=non_currency, halves=halves)


# ---------------------------------------------------------------- B2c
# Fit A3's Zipf params (alpha, n) + zero-producer mass p0 to the real producers-per-met distn (B2)
# P(K=0) = p0,  P(K=j) = (1-p0) * j^-alpha / H(n, alpha),  j = 1..n,  H(n, alpha) = sum_{j=1}^{n} j^-alpha
# -> A3's zipfian(alpha, n) w/ a spike at 0, since some mets have no internal producer (can only be supplied). A3 had p0 = 0 -> every met producible
# MLEs:
#   p0_hat    = fraction w/ K = 0
#   n_hat     = max K (likelihood only drops as n grows past max K, since H grows)
#   alpha_hat = argmin NLL of the K >= 1 data = alpha * sum(log K_i) + N1 * log H(n, alpha)
#   alpha SE from the curvature of the NLL (observed Fisher info)
def zipf_nll(alpha, data, n):
    """Negative log-likelihood of truncated Zipf(alpha, n) for data >= 1"""
    H = np.sum(np.arange(1, n + 1, dtype=float) ** -alpha)   # normalization H(n, alpha)
    return alpha * np.log(data).sum() + len(data) * np.log(H)


def fit_zipf(data, n=None):
    """MLE alpha for fixed n (default n = max(data)) + its SE"""
    n = int(data.max()) if n is None else int(n)
    d = data[data <= n]                 # K > n is impossible under the model -> drop
    res = minimize_scalar(zipf_nll, bounds=(0.01, 10), args=(d, n), method="bounded")
    a, h = res.x, 1e-4
    curv = (zipf_nll(a + h, d, n) - 2 * zipf_nll(a, d, n) + zipf_nll(a - h, d, n)) / h**2   # 2nd derivative (finite diff)
    return a, 1 / np.sqrt(curv), n


def zipf_prod_pmf(alpha, n, p0):
    """pmf array indexed by K = 0..n -> can go straight into pgf()"""
    return np.concatenate([[p0], (1 - p0) * zipfian.pmf(np.arange(1, n + 1), alpha, n)])
