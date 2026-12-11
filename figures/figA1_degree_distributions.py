"""Thin wrapper: `python figures/figA1_degree_distributions.py` runs percfba.figures.figA1_degree_distributions.main()."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba.figures.figA1_degree_distributions import main  # noqa: E402

if __name__ == "__main__":
    main()
