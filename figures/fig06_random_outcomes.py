"""Thin wrapper: `python figures/fig06_random_outcomes.py` runs percfba.figures.fig06_random_outcomes.main()."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba.figures.fig06_random_outcomes import main  # noqa: E402

if __name__ == "__main__":
    main()
