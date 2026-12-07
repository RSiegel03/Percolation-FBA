"""Sweep helpers: threshold bisection and P_grow from per-replicate thresholds.

`bisect_threshold` is notebook cell 1 verbatim. `p_grow` and `wilson` are cell 1's
`p_from_thresholds` and `binom_ci` as they were written in figures/fig03_complexity.py
(same maths); the notebook names are kept as aliases. The sweeps themselves
(B4-B8, C1) move here later.
"""
from __future__ import annotations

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


binom_ci = wilson               # notebook name (cell 1)
p_from_thresholds = p_grow      # notebook name (cell 1)
