"""Paper Tables 1 (tab:summary) and 2 (randomized vs real structure), built from values.json entries.

Every cell is looked up in the output of `percfba.values.collect()`, so a table can never
show a number that values.json / values.tex does not also hold. No data file is read here.

    from percfba import values, tables
    found = values.collect()
    tables.table1(found)          # pandas DataFrame, one row per table line
    tables.table2(found)
"""
from __future__ import annotations

import pandas as pd

SLUGS = {"core": "E. coli core", "iml1515": "iML1515"}


class _Lookup:
    """values.collect() output, read as `look("fig03", "phi_star_mean", "core")`."""

    def __init__(self, found: dict[str, dict]) -> None:
        self.found = found

    def __call__(self, group: str, name: str, slug: str | None = None):
        key = f"{group}.{slug}.{name}" if slug else f"{group}.{name}"
        if key not in self.found:
            raise KeyError(f"values.json has no key {key!r}; rerun `python -m percfba.values`")
        return self.found[key]["value"]


def by_model(group_values: dict[str, float | int | str]) -> pd.DataFrame:
    """One `percfba.values` group ({"core.n_nodes": 213, "iml1515.n_nodes": 5252, ...}) as a
    table: one row per statistic, one column per model.

    Parameters
    ----------
    group_values : dict
        Keys "<model slug>.<statistic>" -> value.

    Returns
    -------
    pandas.DataFrame
        Index = statistic, columns = model labels.
    """
    # split each "<model slug>.<statistic>" key into (statistic, model) and pivot the models
    rows: dict[str, dict[str, float | int | str]] = {}
    for key, value in group_values.items():
        slug, statistic = key.split(".", 1)
        rows.setdefault(statistic, {})[SLUGS[slug]] = value
    return pd.DataFrame.from_dict(rows, orient="index")[list(SLUGS.values())]


def _number(x: float | int | None, digits: int = 3) -> str:
    """A cell value: integers with thousands separators, floats to `digits` decimals,
    p-values below 1e-3 in scientific notation, None as 'none'."""
    if x is None:
        return "none"
    if isinstance(x, int):
        return f"{x:,}"
    if 0 < abs(x) < 1e-3:
        return f"{x:.0e}"
    return f"{x:.{digits}f}"


def _pm(mean: float, sd: float, digits: int = 3) -> str:
    """'mean ± sd' with the same number of decimals on both."""
    return f"{mean:.{digits}f} ± {sd:.{digits}f}"


def table1(found: dict[str, dict]) -> pd.DataFrame:
    """Table 1: network statistics, essentiality and thresholds, one column per model.

    Rows follow the paper's table; the "Reference media f" row is the mean-field supplied
    fraction at richness f = 1 (plan row M1), and the max-chi row is dropped (decision D2).

    Parameters
    ----------
    found : dict
        Output of `percfba.values.collect()`.

    Returns
    -------
    pandas.DataFrame
        Formatted cells (strings), one row per table line, one column per model.

    Raises
    ------
    KeyError
        If a needed key is missing from `found`.
    """
    look = _Lookup(found)
    rows: dict[str, dict[str, str]] = {}
    for slug, label in SLUGS.items():

        # network statistics and essentiality
        column = {
            "Internal reactions N / exchanges M":
                f"{look('fig03', 'N', slug):,} / {look('fig04', 'M', slug):,}",
            "Mean substrates per reaction / producers per metabolite":
                f"{look('meanfield', 'mean_substrates', slug):.2f} / "
                f"{look('meanfield', 'mean_producers', slug):.2f}",
            "Mean-field supplied fraction at f = 1; precursors k":
                f"{look('meanfield', 'f_supplied', slug):.3f}; {look('meanfield', 'k', slug)}",
            "Essential reactions E (complete / minimal)":
                f"{look('model', 'E_complete', slug)} / {look('model', 'E_minimal', slug)}",
            "Essential nutrients E_m": f"{look('fig04', 'E_m', slug)}",
        }

        # complexity thresholds (Fig. 3)
        column.update({
            "FBA φ* mean ± SD":
                _pm(look("fig03", "phi_star_mean", slug), look("fig03", "phi_star_sd", slug)),
            "Null Beta(E,1) mean ± SD; KS p":
                f"{_pm(look('fig03', 'null_mean', slug), look('fig03', 'null_sd', slug))}; "
                f"{_number(look('fig03', 'ks_p', slug), 2)}",
            "Mean-field φ_c (steepest point); gap Δ":
                f"{_number(look('fig03', 'phi_c_mf', slug))}; {_number(look('fig03', 'delta', slug))}",
        })

        # richness thresholds (Fig. 4)
        column.update({
            "FBA f* mean ± SD":
                _pm(look("fig04", "f_star_mean", slug), look("fig04", "f_star_sd", slug)),
            "Null Beta(E_m,1) mean ± SD; KS p":
                f"{_pm(look('fig04', 'null_mean', slug), look('fig04', 'null_sd', slug))}; "
                f"{_number(look('fig04', 'ks_p', slug), 2)}",
            "Mean-field f_c": _number(look("fig04", "f_c_mf", slug)),
        })

        # Zipf producer fit (Fig. 2) and randomized-network growth (Fig. 6)
        n_networks = look("fig06", "n")
        column.update({
            "Zipf fit α, n, p0":
                f"{look('fig02', 'alpha', slug):.2f} ± {look('fig02', 'alpha_se', slug):.2f}, "
                f"{look('fig02', 'n', slug)}, {look('fig02', 'p0', slug):.3f}",
            f"Randomized networks that grow (of {n_networks:,})":
                f"{100 * look('fig06', 'n_grow', slug) / n_networks:.1f}%",
        })
        rows[label] = column
    return pd.DataFrame(rows)


def table2(found: dict[str, dict]) -> pd.DataFrame:
    """Table 2: structure and viability of the real and the randomized networks.

    "Rand." cells are the mean over the D3 ensemble of degree-preserving randomized networks
    (decision U3: Table 2 uses the ensemble mean, not the seed-0 network of Fig. 7). Rows
    above the line are preserved by rewiring, so they hold one value for both columns.

    Parameters
    ----------
    found : dict
        Output of `percfba.values.collect()`.

    Returns
    -------
    pandas.DataFrame
        Formatted cells (strings), one row per table line; real and randomized columns per model.

    Raises
    ------
    KeyError
        If a needed key is missing from `found`.
    """
    look = _Lookup(found)
    columns: dict[tuple[str, str], dict[str, str]] = {}
    for slug, label in SLUGS.items():
        n_networks = look("fig06", "n")

        # statistics preserved by rewiring: same value for the real and randomized network
        preserved = {
            "Split nodes / directed edges":
                f"{look('network', 'n_nodes', slug):,} / {look('network', 'n_edges', slug):,}",
            "Biomass inputs": f"{look('fig06', 'n_prec', slug)}",
            "Metabolite degree (mean ± SD)":
                _pm(look("network", "met_degree_mean", slug), look("network", "met_degree_sd", slug), 2),
        }

        # structure and viability: real network vs ensemble mean
        real = {
            "Recycling core (SCC)": f"{look('network', 'pct_scc', slug):.1f}%",
            "Upstream of recycling core": f"{look('network', 'pct_source', slug):.1f}%",
            "Isolated from recycling core": f"{look('network', 'pct_isolated', slug):.1f}%",
            "Mean shortest path length (LCC)": f"{look('network', 'mean_path_length', slug):.2f}",
            "Network-expansion reachability": f"{look('randstruct', 'real_reach_pct', slug):.1f}%",
            # one curated network: it either grows on the complete medium (100%) or not (0%)
            "FBA viability (Sv = 0)": "100%" if look("model", "growth_complete", slug) > 0 else "0%",
        }
        randomized = {
            "Recycling core (SCC)": f"{look('randstruct', 'rand_pct_scc_mean', slug):.1f}%",
            "Upstream of recycling core": f"{look('randstruct', 'rand_pct_source_mean', slug):.1f}%",
            "Isolated from recycling core": f"{look('randstruct', 'rand_pct_isolated_mean', slug):.1f}%",
            "Mean shortest path length (LCC)":
                f"{look('randstruct', 'rand_mean_path_length_mean', slug):.2f}",
            "Network-expansion reachability":
                f"{look('randstruct', 'rand_reach_pct_mean', slug):.1f}%",
            "FBA viability (Sv = 0)": f"{100 * look('fig06', 'n_grow', slug) / n_networks:.1f}%",
        }
        columns[(label, "Real")] = {**preserved, **real}
        columns[(label, "Rand.")] = {**preserved, **randomized}
    return pd.DataFrame(columns)
