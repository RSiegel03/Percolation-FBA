"""Thin wrapper: `python figures/fig03_complexity.py` runs percfba.figures.fig03_complexity.main()."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba.figures.fig03_complexity import main  # noqa: E402

if __name__ == "__main__":
    main()
