"""Thin wrapper: `python figures/fig08_targeted.py` runs percfba.figures.fig08_targeted.main()."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba.figures.fig08_targeted import main  # noqa: E402

if __name__ == "__main__":
    main()
