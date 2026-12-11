"""Thin wrapper: `python figures/figA3_growth_rate.py` runs percfba.figures.figA3_growth_rate.main()."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba.figures.figA3_growth_rate import main  # noqa: E402

if __name__ == "__main__":
    main()
