"""Thin wrapper: `python figures/fig00_base_structure.py` runs percfba.figures.fig00_base_structure.main()."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba.figures.fig00_base_structure import main  # noqa: E402

if __name__ == "__main__":
    main()
