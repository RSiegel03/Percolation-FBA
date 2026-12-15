"""Every number the paper reports, in one place: out/paper/values.json and values.tex.

Reads only the data folder (data/, or $PERCFBA_DATA): the figure modules' summary(),
the mean-field inputs, data/network_stats_<model>.json (percfba.network_stats),
data/model_summary_<model>.json (`percfba.run essentiality`) and the randomized-structure
ensembles data/random_structure_ensemble_<model>.npz (`percfba.run random-structure`) and
the reaction centralities data/essential_centrality_iML1515.npz
(scripts/compute_essential_centrality.py). No FBA, no model loading.

    python -m percfba.values         # writes out/paper/values.{json,tex}, prints a count

values.json: {key: {"value": v, "source": [data files], "function": "module.function"}}.
values.tex:  one macro per key, e.g. \\PhiStarMeanCore{0.8919}. Macro names are the
CamelCase key (model slug iml1515 -> Iml) with digits spelled out (LaTeX names hold letters only); keys whose name
would clash get their group (figure) in front.
"""
from __future__ import annotations

import importlib
import json
import os
import re
from pathlib import Path
from typing import Callable

import numpy as np

from percfba import paths, style
from percfba.figures import FIGURES

OUT = paths.ROOT / "out" / "paper"
MODELS = ["textbook", "iML1515"]
DIGITS = "Zero One Two Three Four Five Six Seven Eight Nine".split()


Value = bool | int | float | str | None
Group = tuple[dict[str, Value], list[Path]]       # values by key, and the files they come from


def _relative(path: Path | str) -> str:
    return os.path.relpath(path, paths.ROOT)


def meanfield_inputs() -> Group:
    """Degree statistics behind the mean-field model (Table 1), per model."""
    values, sources = {}, []
    for model_id in MODELS:
        path = paths.data(f"meanfield_inputs_{model_id}.npz")
        data, slug = np.load(path), style.MODEL_SLUG[model_id]
        substrate_pmf, producer_pmf = data["sub_pmf"], data["prod_pmf"]
        values.update({
            f"{slug}.mean_substrates": float(np.dot(np.arange(len(substrate_pmf)), substrate_pmf)),
            f"{slug}.mean_producers": float(np.dot(np.arange(len(producer_pmf)), producer_pmf)),
            f"{slug}.pct_single_substrate": float(100 * substrate_pmf[1]),
            f"{slug}.k": int(data["k"]), f"{slug}.k_all": int(data["k_all"]),
            f"{slug}.f_supplied": float(data["f_supplied"])})
        sources.append(path)
    return values, sources


def network() -> Group:
    """§4.1 / Table 2 structure statistics (percfba.network_stats output files)."""
    values, sources = {}, []
    for model_id in MODELS:
        path = paths.data(f"network_stats_{model_id}.json")
        slug = style.MODEL_SLUG[model_id]
        values.update({f"{slug}.{key}": value for key, value in json.loads(path.read_text()).items()
                       if isinstance(value, (int, float))})
        sources.append(path)
    return values, sources


# E_m is left out: fig04.E_m already holds it, and a second key would rename its macro \EMCore
MODEL_SUMMARY_KEYS = ["growth_complete", "growth_minimal", "n_internal", "n_exchanges",
                      "E_complete", "E_minimal"]


def model_summary() -> Group:
    """Growth rates and essential-reaction counts per model (Table 1)."""
    values, sources = {}, []
    for model_id in MODELS:
        path = paths.data(f"model_summary_{model_id}.json")
        summary, slug = json.loads(path.read_text()), style.MODEL_SLUG[model_id]
        values.update({f"{slug}.{key}": summary[key] for key in MODEL_SUMMARY_KEYS})
        sources.append(path)
    return values, sources


def random_structure() -> Group:
    """Table 2 "Rand." columns: mean and SD (ddof = 1) of each statistic over the D3 ensemble
    of degree-preserving randomized networks, plus the real network's reachability, which
    network_stats_<model>.json does not hold."""
    values, sources = {}, []
    for model_id in MODELS:
        path = paths.data(f"random_structure_ensemble_{model_id}.npz")
        slug = style.MODEL_SLUG[model_id]
        with np.load(path, allow_pickle=True) as data:
            for key in data.files:
                if key.startswith("rand_"):
                    values[f"{slug}.{key}_mean"] = float(data[key].mean())
                    values[f"{slug}.{key}_sd"] = float(data[key].std(ddof=1))
            values[f"{slug}.real_reach_pct"] = float(data["real_reach_pct"])
            values[f"{slug}.real_stuck_mets"] = int(data["real_stuck_mets"])
            values[f"{slug}.n_networks"] = int(len(data["seeds"]))
        sources.append(path)
    return values, sources


ESSENTIAL_METRICS = {"Degree": "degree", "Excess Degree": "excess", "Betweenness": "betweenness",
                     "Closeness": "closeness"}     # targeted.py metric -> key part


def essential_centrality() -> Group:
    """§4.4 (U9): centrality of the 111 essential iML1515 reactions against all other internal
    reactions, per Fig. 8 metric (percfba.targeted.essential_centrality)."""
    from percfba.targeted import essential_centrality as compare

    path = paths.data("essential_centrality_iML1515.npz")
    values = {}
    with np.load(path) as data:
        for metric, scores in zip(data["metrics"], data["scores"]):
            for key, value in compare(scores, data["is_essential"]).items():
                values[f"iml1515.{ESSENTIAL_METRICS[str(metric)]}.{key}"] = value
    return values, [path]


def collect() -> dict[str, dict]:
    """{key: {value, source, function}} for every reported number.

    Keys are "<group>.<model slug>.<name>", the group being "meanfield", "network", "model",
    "randstruct", "essential" or the figure number (e.g. "fig03"); each figure module contributes its
    summary()."""
    groups: list[tuple[str, str, Callable[[], Group]]] = [
        ("meanfield", "percfba.values.meanfield_inputs", meanfield_inputs),
        ("network", "percfba.values.network", network),
        ("model", "percfba.values.model_summary", model_summary),
        ("randstruct", "percfba.values.random_structure", random_structure),
        ("essential", "percfba.values.essential_centrality", essential_centrality)]
    for name in FIGURES:
        module = importlib.import_module(f"percfba.figures.{name}")
        groups.append((name.split("_")[0], f"{module.__name__}.summary",
                       lambda module=module: (module.summary(), module.inputs())))
    values = {}
    for group, function, get in groups:
        group_values, sources = get()
        for key, value in group_values.items():
            values[f"{group}.{key}"] = dict(value=_plain(value),
                                            source=[_relative(p) for p in sources],
                                            function=function)
    return values


def _plain(value) -> Value:
    """A JSON-ready Python scalar (numpy scalars become their Python type)."""
    return value if value is None or isinstance(value, (bool, int, float, str)) else value.item()


def _camel(part: str) -> str:
    words = re.split(r"[^A-Za-z0-9]+", part)
    name = "".join(w[:1].upper() + w[1:] for w in words if w)
    return re.sub(r"\d", lambda digit: DIGITS[int(digit.group())], name)


def macro_names(keys: list[str]) -> dict[str, str]:
    """LaTeX macro name of every key, e.g. 'fig03.core.phi_star_mean' -> 'PhiStarMeanCore'.

    The group (figure) is put in front only when two keys would otherwise share a name.

    Parameters
    ----------
    keys : list of str
        values.json keys.

    Returns
    -------
    dict of str to str
        Key -> macro name (letters only, without the backslash).
    """
    def short(key: str) -> str:
        _group, *rest = key.split(".")
        rest = ["iml" if x == "iml1515" else x for x in rest]
        return _camel(rest[-1]) + "".join(_camel(x) for x in rest[:-1])
    names = [short(k) for k in keys]
    clash = {n for n in names if names.count(n) > 1}
    return {k: (_camel(k.split(".")[0]) + n if n in clash else n) for k, n in zip(keys, names)}


def _tex(value: Value) -> str:
    """A value as LaTeX: thousands separators for integers, 4 significant digits otherwise."""
    if value is None:
        return "none"
    if isinstance(value, (bool, int)):
        return f"{value:,}".replace(",", "{,}")
    if value != 0 and (abs(value) < 1e-3 or abs(value) >= 1e5):
        mantissa, exponent = f"{value:.2e}".split("e")
        return f"\\ensuremath{{{mantissa}\\times10^{{{int(exponent)}}}}}"
    return f"{value:.4g}"


def write(values: dict[str, dict]) -> list[Path]:
    """Write out/paper/values.json and values.tex (one \\newcommand per key).

    Parameters
    ----------
    values : dict
        Output of `collect()`.

    Returns
    -------
    list of pathlib.Path
        The two files written.

    Raises
    ------
    ValueError
        If two keys map to the same macro name.
    """
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "values.json").write_text(json.dumps(values, indent=1) + "\n")
    names = macro_names(list(values))
    if len(set(names.values())) != len(names):
        raise ValueError("two values.json keys map to the same LaTeX macro name; rename one key")
    lines = ["% Generated by `python -m percfba.values` from the data folder; do not edit."]
    lines += [f"\\newcommand{{\\{names[key]}}}{{{_tex(entry['value'])}}}  % {key}"
              for key, entry in values.items()]
    (OUT / "values.tex").write_text("\n".join(lines) + "\n")
    return [OUT / "values.json", OUT / "values.tex"]


def main() -> None:
    """Command line: `collect()` every value, `write()` the files and print the count."""
    values = collect()
    for path in write(values):
        print("wrote", path)
    print(f"{len(values)} values")


if __name__ == "__main__":
    main()
