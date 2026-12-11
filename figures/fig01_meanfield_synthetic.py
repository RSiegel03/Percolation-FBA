"""Thin wrapper: `python figures/fig01_meanfield_synthetic.py` runs percfba.figures.fig01_meanfield_synthetic.main()."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba.figures.fig01_meanfield_synthetic import main  # noqa: E402

if __name__ == "__main__":
    main()
