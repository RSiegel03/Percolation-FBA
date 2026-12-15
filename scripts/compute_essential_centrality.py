"""Centrality of every internal reaction -> essential_centrality_<model>.npz (U9, step S8).

Reads the COBRA model (BiGG download through percfba.model.load) and the essential reaction
ids of data/model_summary_<model>.json (`python -m percfba.run essentiality`), and writes
essential_centrality_<model>.npz to the data folder (data/, or $PERCFBA_DATA): the four
centralities of percfba.targeted (the ones Fig. 8 targets) for each internal reaction, and
which reactions are essential in the complete medium. Graph only: no FBA (~80 s for iML1515,
mostly betweenness). percfba.values turns the file into the §4.4 numbers.

    python scripts/compute_essential_centrality.py [iML1515] [textbook] [--force]
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import networkx as nx
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from percfba import paths  # noqa: E402
from percfba import model as pm  # noqa: E402
from percfba.progress import log  # noqa: E402
from percfba.targeted import get_internal_centrality_scores  # noqa: E402


def compute(model_id: str) -> dict[str, np.ndarray]:
    """Scores (metric x reaction) and the essential mask for one model.

    Parameters
    ----------
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    dict of str to numpy.ndarray
        Arrays to save: reaction_ids, metrics, scores (n_metrics, n_internal), is_essential.
    """
    setup = pm.load(model_id)
    summary = json.loads(paths.data(f"model_summary_{model_id}.json").read_text())
    essential = set(summary["ids_complete"])
    missing = essential - set(setup.internal)
    if missing:
        raise ValueError(f"essential ids not among the internal reactions: {sorted(missing)[:5]}")
    log(f"{model_id}: {len(setup.internal)} internal reactions, {len(essential)} essential; "
        "computing centralities")
    scores = get_internal_centrality_scores(pm.model_to_graph(setup.model), setup.internal)
    metrics = list(scores)
    return dict(reaction_ids=np.array(setup.internal),
                metrics=np.array(metrics),
                scores=np.array([[scores[m][r] for r in setup.internal] for m in metrics]),
                is_essential=np.array([r in essential for r in setup.internal]))


def main() -> None:
    """Command line: compute and save each requested model (default iML1515)."""
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    force = "--force" in sys.argv
    for model_id in args or ["iML1515"]:
        out = paths.DATA_DIR / f"essential_centrality_{model_id}.npz"
        if out.exists() and not force:
            log(f"{out} exists; pass --force to overwrite")
            continue
        arrays = compute(model_id)
        import cobra
        np.savez(out, **arrays,
                 command=" ".join(["python", "scripts/compute_essential_centrality.py",
                                   *sys.argv[1:]]),
                 created=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                 cobra_version=cobra.__version__, networkx_version=nx.__version__,
                 numpy_version=np.__version__)
        log(f"wrote {out}")


if __name__ == "__main__":
    main()
