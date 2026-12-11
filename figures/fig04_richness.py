"""Thin wrapper: `python figures/fig04_richness.py` runs percfba.figures.fig04_richness.main()."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba.figures.fig04_richness import main  # noqa: E402

if __name__ == "__main__":
    main()
