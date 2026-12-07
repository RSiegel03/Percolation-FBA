"""Where cached sweep results live.

The plan moves them to data/. Until that cleanup step, the .npz files still sit
at the repo root (the notebooks read/write them there), so look in data/ first
and fall back to the root.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIRS = [ROOT / "data", ROOT]


def data(name: str) -> Path:
    for d in DATA_DIRS:
        p = d / name
        if p.exists():
            return p
    raise FileNotFoundError(f"{name} not found in " + ", ".join(str(d) for d in DATA_DIRS))
