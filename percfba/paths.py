"""Where cached sweep results live: data/ at the repo root, or the folder named by the
environment variable PERCFBA_DATA (a path relative to the repo root, or absolute), e.g.
PERCFBA_DATA=data/smoke to build figures and notebooks against smoke-run outputs.

There is no fallback to the repo root, so a stray root .npz (for example one a
notebook writes) is never read silently; a missing file fails loudly instead.
The notebooks still read/write .npz at the repo root and are frozen; they do not
find the files in data/.
"""
import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / os.environ.get("PERCFBA_DATA", "data")   # ROOT / absolute path = that path


def data(name: str) -> Path:
    """Path of a file in the data folder (data/, or $PERCFBA_DATA), which must exist.

    Parameters
    ----------
    name : str
        File name inside the data folder, e.g. "complexity_textbook.npz".

    Returns
    -------
    pathlib.Path
        DATA_DIR / name.

    Raises
    ------
    FileNotFoundError
        If the file is missing. There is no fallback to the repo root, so a stray .npz
        written there by an old notebook is never read.
    """
    p = DATA_DIR / name
    if not p.exists():
        raise FileNotFoundError(f"{name} not found in {DATA_DIR}")
    return p


def git_hash() -> str:
    """Short HEAD hash, with "-dirty" if tracked files differ from HEAD; "unknown" without git."""
    try:
        h = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                    stderr=subprocess.DEVNULL, text=True).strip()
        dirty = subprocess.run(["git", "diff", "--quiet", "HEAD"], cwd=ROOT,
                               stderr=subprocess.DEVNULL).returncode != 0
        return h + ("-dirty" if dirty else "")
    except Exception:
        return "unknown"
