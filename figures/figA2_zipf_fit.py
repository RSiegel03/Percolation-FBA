"""Thin wrapper: `python figures/figA2_zipf_fit.py` runs percfba.figures.figA2_zipf_fit.main()."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba.figures.figA2_zipf_fit import main  # noqa: E402

if __name__ == "__main__":
    main()
