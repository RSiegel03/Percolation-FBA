"""Where each data file came from: the command, git hash and date stored in it.

Reads only the data folder (data/, or $PERCFBA_DATA). Every file written by
`python -m percfba.run` stores the exact command line, the git hash and the creation time;
the few files made another way get their command from FALLBACK_COMMAND below.

    from percfba import provenance
    provenance.inventory()                       # one row per data file
    provenance.commands(["complexity_textbook.npz"])
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from percfba import paths

M3_PYTHON = "$HOME/anaconda3/envs/M3/bin/python"

# Files that store no `command`: how each one was made.
FALLBACK_COMMAND = {
    "meanfield_inputs_textbook.npz": f"{M3_PYTHON} scripts/compute_meanfield_inputs.py textbook",
    "meanfield_inputs_iML1515.npz": f"{M3_PYTHON} scripts/compute_meanfield_inputs.py iML1515",
    "network_stats_textbook.json": "python -m percfba.network_stats textbook",
    "network_stats_iML1515.json": "python -m percfba.network_stats iML1515",
    "random_structure_iML1515.npz": "python -m percfba.run random-structure --model iML1515 --layout",
    "degree_fits_textbook.csv": "(table printed by the frozen notebook, cell B2b)",
    "degree_fits_iML1515.csv": "(table printed by the frozen notebook, cell B2b)",
    "joint_iML1515.npz": "(frozen notebook cell B8; not on the D10 grid, fig05 --full only)",
    "random_ensemble_1000_lists.json": "(per-seed lists copied from the Random_Network_Comparisons notebook, cell 6)",
}


@dataclass
class DataFile:
    """One file in the data folder and how it was made."""
    name: str
    size_kb: float
    command: str
    git_hash: str
    created: str


def _stamps(path: Path) -> dict[str, str]:
    """The command / git_hash / created stamps stored in a .npz or .json file, if any."""
    if path.suffix == ".npz":
        with np.load(path, allow_pickle=True) as data:
            return {key: str(data[key]) for key in ("command", "git_hash", "created")
                    if key in data.files}
    if path.suffix == ".json":
        content = json.loads(path.read_text())
        if isinstance(content, dict):
            return {key: str(content[key]) for key in ("command", "git_hash", "created")
                    if key in content}
    return {}


def describe(name: str) -> DataFile:
    """Size and provenance of one data file.

    Parameters
    ----------
    name : str
        File name in the data folder.

    Returns
    -------
    DataFile
        Size (KB) and the stored command, git hash and creation time; for files made before
        the stamps existed, the command comes from `FALLBACK_COMMAND`.

    Raises
    ------
    FileNotFoundError
        If the file is missing.
    """
    path = paths.data(name)
    stamps = _stamps(path)
    return DataFile(name=name, size_kb=round(path.stat().st_size / 1024, 1),
                    command=stamps.get("command", FALLBACK_COMMAND.get(name, "(unknown)")),
                    git_hash=stamps.get("git_hash", ""),
                    created=stamps.get("created", "")[:19])


def inventory() -> list[DataFile]:
    """Every file in the data folder (sub-folders such as smoke/ are skipped), sorted by name."""
    return [describe(path.name) for path in sorted(paths.DATA_DIR.iterdir()) if path.is_file()]


def commands(names: list[str]) -> str:
    """The commands that made some data files, one line each, for a notebook header.

    Parameters
    ----------
    names : list of str
        File names in the data folder.

    Returns
    -------
    str
        Lines "<name>  <command>", names padded to one width.
    """
    rows = [describe(name) for name in names]
    width = max(len(row.name) for row in rows)
    return "\n".join(f"{row.name:<{width}}  {row.command}" for row in rows)
