"""Thin wrapper: `python figures/fig02_meanfield_fitted.py` runs percfba.figures.fig02_meanfield_fitted.main()."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba.figures.fig02_meanfield_fitted import main  # noqa: E402

if __name__ == "__main__":
    main()
