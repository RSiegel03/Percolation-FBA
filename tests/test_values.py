"""R9 regression test: rebuild every paper number from data/ and compare with the committed copy.

The paper quotes its numbers through the macros in out/paper/values.tex, made by
`python -m percfba.values`. This test rebuilds the values with `percfba.values.collect()` and
compares them with out/paper/values.json as committed in git (HEAD), so any drift between code,
data and paper fails loudly. It also checks that every key still maps to the same LaTeX macro,
because a renamed macro breaks the paper silently.

Only `value` is compared: `source` and `function` change with file or function renames.
The rebuild draws no figures but takes about 2 minutes (it runs every figure's summary()).

After an intended change: run `python -m percfba.values`, review `git diff out/paper/values.json`,
and commit the new values.json and values.tex together with the code change.
"""
from __future__ import annotations

import json
import re
import subprocess

import pytest

from percfba import paths, values

VALUES_JSON = "out/paper/values.json"
VALUES_TEX = "out/paper/values.tex"


def _committed(path: str) -> str:
    """
    Text of a file as committed at HEAD, or the working copy when git is unavailable.

    Reading HEAD keeps the test honest: `python -m percfba.values` rewrites the working copy, so
    comparing against it would pass trivially after a rebuild.
    """
    try:
        return subprocess.run(["git", "show", f"HEAD:{path}"], cwd=paths.ROOT, check=True,
                              capture_output=True, text=True).stdout
    except (OSError, subprocess.CalledProcessError):
        return (paths.ROOT / path).read_text()


@pytest.fixture(scope="module")
def rebuilt() -> dict[str, dict]:
    """values.collect() from the data folder, built once for all tests in this module."""
    if paths.DATA_DIR.resolve() != (paths.ROOT / "data").resolve():
        pytest.skip("PERCFBA_DATA points away from data/; values.json describes data/ only")
    return values.collect()


def test_same_keys(rebuilt: dict[str, dict]) -> None:
    """No paper number appears or disappears."""
    committed = json.loads(_committed(VALUES_JSON))
    missing = sorted(set(committed) - set(rebuilt))
    added = sorted(set(rebuilt) - set(committed))
    assert not missing and not added, f"missing keys: {missing}\nnew keys: {added}"


def test_same_values(rebuilt: dict[str, dict]) -> None:
    """Every shared key has exactly the committed value (values.json is written from the same floats)."""
    committed = json.loads(_committed(VALUES_JSON))

    # collect every difference first, so one run lists them all
    changed = []
    for key in sorted(set(committed) & set(rebuilt)):
        old, new = committed[key]["value"], rebuilt[key]["value"]
        if old != new:
            changed.append(f"{key}: {old!r} -> {new!r}")
    assert not changed, f"{len(changed)} values changed:\n" + "\n".join(changed)


def test_same_macro_names(rebuilt: dict[str, dict]) -> None:
    """Every key keeps its LaTeX macro name, so the paper's \\Macro references still resolve."""
    # values.tex lines look like: \newcommand{\PhiStarMeanCore}{0.8919}  % fig03.core.phi_star_mean
    line = re.compile(r"\\newcommand\{\\(\w+)\}\{.*\}  % (\S+)$")
    committed = {}
    for text in _committed(VALUES_TEX).splitlines():
        match = line.match(text)
        if match:
            committed[match.group(2)] = match.group(1)

    names = values.macro_names(list(rebuilt))
    renamed = [f"{key}: \\{old} -> \\{names[key]}" for key, old in sorted(committed.items())
               if key in names and names[key] != old]
    assert not renamed, f"{len(renamed)} macros renamed:\n" + "\n".join(renamed)
