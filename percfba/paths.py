"""Where cached sweep results live: data/ at the repo root.

There is no fallback to the repo root, so a stray root .npz (for example one a
notebook writes) is never read silently; a missing file fails loudly instead.
The notebooks still read/write .npz at the repo root and are frozen; they do not
find the files in data/.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"


def data(name: str) -> Path:
    p = DATA_DIR / name
    if not p.exists():
        raise FileNotFoundError(f"{name} not found in {DATA_DIR}")
    return p
