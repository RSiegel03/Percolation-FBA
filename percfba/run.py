"""Sweep CLI: every FBA parameter sweep and the randomized-network ensembles, one entry point.

    python -m percfba.run <sweep> --model {textbook,iML1515} [options]
    python -m percfba.run --help                       # every option, with the sweeps it applies to

sweep             notebook cell   writes (in $PERCFBA_DATA, default data/)       FBA?
essentiality      B1/B3           model_summary_<model>.json                     yes
complexity        B4              complexity_<model>.npz                         yes
richness          B7              richness_<model>.npz                            yes
joint             B8              joint_<model>[_zoomed].npz                      yes
mu --along complexity   B5        mu_<model>[_zoomed].npz       (reads complexity_<model>.npz)
mu --along richness     -         mu_richness_<model>.npz       (reads richness_<model>.npz)
mu --along joint        -         mu_joint_<model>[_zoomed].npz (reads joint_<model>[_zoomed].npz)
targeted          C1              targeted_<model>.npz                           yes
random-ensemble   Random nb 4     random_ensemble_<n>.npz (--model both)          yes
random-structure  (D3, new)       random_structure_ensemble_<model>.npz          no (graph only)
random-structure --layout  nb 2   random_structure_<model>.npz (fig07: seed-0 layout; FBA
                                  biomass check unless --no-biomass)

<model> is the model id (textbook or iML1515); "_zoomed"
is added when the phi or f range is not [0, 1]. Keys are those of the existing files (see
CLAUDE.md "Cached data keys"); every file also stores `command` (the exact command line),
`git_hash`, `created` and package/solver versions. essentiality's JSON holds the growth rates
on the complete and reference minimal medium, E_complete, E_minimal, E_m and the essential
reaction IDs behind each count (U5, U6).

Defaults (decision D10): 100 replicates for every FBA sweep; 101-point phi and f grids on
[0, 1] for complexity, richness and mu; mu on iML1515 zoomed to 51 points on phi in [0.95, 1];
joint 50 x 50, iML1515 zoomed to phi in [0.95, 1], f in [0.6, 1]. Seeds: complexity 1,
richness 2, joint 3, targeted 42; random sweeps use networks seeds --seed .. --seed+n-1
(default 0..999). mu --along richness/joint replays its source sweep's orders, so its seed
and n_reps default to the ones stored in the source file. random-structure path lengths are
exact (all sources) for textbook and a 200-source sample for iML1515, sampled with
random.Random(--path-seed) for the real network and --path-seed + 1 + s for network seed s.
Both models load as percfba.model.load / network_stats.load_graph: textbook from cobra's
bundle, iML1515 from BiGG (D7).

Safety: an existing output file is never overwritten without --force. --check recomputes
and compares with the existing file, writing nothing. --dry-run prints the resolved settings
and the output path, and loads nothing.

random-ensemble runs its seeds in chunks of --chunk (default 25), each in a fresh child process
(so the memory cobra/Gurobi leak per seed is returned when the child exits), and after each
chunk saves the records so far to <out>.partial.json. Rerunning the same command resumes from
that checkpoint; it is deleted once the .npz is written. Delete it by hand to start over.

Environments: random-structure (without --layout) is graph-only and runs in anaconda base.
Everything else imports cobra and solves LPs: run it in a fresh M3 process (Gurobi via the
gurobipy wheel, license ~/gurobi.lic; anaconda base has only GLPK). From the repo root:

    env -i HOME=$HOME LANG=C.UTF-8 PATH=$HOME/anaconda3/envs/M3/bin:/usr/bin:/bin \\
        PERCFBA_DATA=data/smoke \\
        $HOME/anaconda3/envs/M3/bin/python -s -u -m percfba.run complexity --model textbook \\
        --n-reps 2 > logs/complexity_textbook.log 2>&1

(-s, not -I: -I would drop the repo root from sys.path, so `-m percfba` would not import.)
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import shlex
import sys
from dataclasses import dataclass, fields
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

import numpy as np

from percfba import paths
from percfba.progress import Progress, log

SWEEPS = ("essentiality", "complexity", "richness", "joint", "mu", "targeted",
          "random-ensemble", "random-structure")
FBA_REPS = 100                 # D10
CHUNK = 25                     # random-ensemble: seeds per child process and per checkpoint
N_NETWORKS = 1000              # random-ensemble / random-structure
SEED = {"complexity": 1, "richness": 2, "joint": 3, "targeted": 42,
        "random-ensemble": 0, "random-structure": 0}
LAYOUT_SEED, LAYOUT_ITERATIONS = 42, 50
FULL_GRID = (0.0, 1.0)
# Short model names used as key prefixes in random_ensemble_<n>.npz.
ENSEMBLE_PREFIX = {"textbook": "core", "iML1515": "iml"}

# Which sweeps accept each option (checked after parsing, so a stray option fails loudly).
GRID_OPTIONS = ("phi_min", "phi_max", "n_phi", "f_min", "f_max", "n_f")
APPLIES = {
    "n_reps": {"complexity", "richness", "joint", "mu", "targeted", "random-ensemble",
               "random-structure"},
    "seed": {"complexity", "richness", "joint", "mu", "targeted", "random-ensemble",
             "random-structure"},
    "phi_min": {"complexity", "joint", "mu"}, "phi_max": {"complexity", "joint", "mu"},
    "n_phi": {"complexity", "joint", "mu"},
    "f_min": {"richness", "joint"}, "f_max": {"richness", "joint"}, "n_f": {"richness", "joint"},
    "along": {"mu"}, "source": {"mu"},
    "alpha": {"targeted"}, "pareto_shape": {"targeted"},
    "n_sources": {"random-structure"}, "path_seed": {"random-structure"},
    "layout": {"random-structure"}, "no_biomass": {"random-structure"},
    "chunk": {"random-ensemble"},
    "check": SWEEPS[1:],
}

Grid = tuple[float, float, int]       # (start, stop, number of points), for np.linspace


# ---------------------------------------------------------------- arguments
def build_parser() -> argparse.ArgumentParser:
    """The argument parser behind ``python -m percfba.run --help``.

    Returns
    -------
    argparse.ArgumentParser
        One positional `sweep` and every option of every sweep.
    """
    parser = argparse.ArgumentParser(
        prog="python -m percfba.run",
        description="Run one sweep and write its file to $PERCFBA_DATA (default data/).\n\n"
                    + __doc__[__doc__.index("sweep  "):__doc__.index("<model> is")],
        epilog="Defaults, seeds, naming and the M3 launch line: the module docstring "
               "(python -c 'import percfba.run as r; print(r.__doc__)').",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("sweep", choices=SWEEPS)
    parser.add_argument("--model", required=True, choices=["textbook", "iML1515", "both"],
                        help="'both' only for random-ensemble (its file holds both models)")
    parser.add_argument("--n-reps", type=int, help=f"replicates (FBA sweeps, default {FBA_REPS}) "
                        f"or networks (random sweeps, default {N_NETWORKS})")
    parser.add_argument("--seed", type=int, help="RNG seed (complexity 1, richness 2, joint 3, "
                        "targeted 42); first network seed for random sweeps (0)")

    group = parser.add_argument_group(
        "grids (D10 defaults; complexity, richness, joint, mu --along complexity)")
    group.add_argument("--phi-min", type=float, help="0; joint and mu on iML1515: 0.95")
    group.add_argument("--phi-max", type=float, help="1")
    group.add_argument("--n-phi", type=int, help="101; joint 50; mu on iML1515 51")
    group.add_argument("--f-min", type=float, help="0; joint on iML1515: 0.6")
    group.add_argument("--f-max", type=float, help="1")
    group.add_argument("--n-f", type=int, help="101; joint 50")

    group = parser.add_argument_group("mu")
    group.add_argument("--along", choices=["complexity", "richness", "joint"], default="complexity",
                       help="which sweep's orders mu is evaluated along (default complexity)")
    group.add_argument("--source", help="input file in the data folder (default: that sweep's file)")

    group = parser.add_argument_group("targeted")
    group.add_argument("--alpha", type=float, default=2.5,
                       help="centrality bias exponent (default 2.5)")
    group.add_argument("--pareto-shape", type=float, default=2.0,
                       help="Pareto noise shape (default 2.0)")

    group = parser.add_argument_group("random-structure")
    group.add_argument("--n-sources", type=int, help="path-length sources; 0 = all "
                       "(default: all for textbook, 200 for iML1515)")
    group.add_argument("--path-seed", type=int, default=42,
                       help="path sample seed of the real network; network seed s uses "
                            "path-seed + 1 + s (default 42)")
    group.add_argument("--layout", action="store_true",
                       help="write the fig07 file instead: real vs one randomized network (seed "
                            "--seed), layouts and per-node classes")
    group.add_argument("--no-biomass", action="store_true",
                       help="--layout without the biomass-precursor FBA check")

    group = parser.add_argument_group("random-ensemble")
    group.add_argument("--chunk", type=int, default=CHUNK,
                       help=f"seeds per child process and per checkpoint (default {CHUNK})")

    group = parser.add_argument_group("output")
    group.add_argument("--out", help="file name in the data folder (default: as in the table above)")
    group.add_argument("--force", action="store_true", help="overwrite an existing output file")
    group.add_argument("--check", action="store_true",
                       help="recompute and compare with the existing file; write nothing")
    group.add_argument("--dry-run", action="store_true",
                       help="print the resolved settings and output path, then stop")
    return parser


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse the command line and reject option combinations that do not apply.

    Parameters
    ----------
    argv : list of str, optional
        Arguments without the program name. Defaults to sys.argv[1:].

    Returns
    -------
    argparse.Namespace
        The parsed options (defaults still None; see `resolve`).
    """
    parser = build_parser()
    args = parser.parse_args(argv)
    defaults = vars(parser.parse_args([args.sweep, "--model", args.model]))
    for option, sweeps in APPLIES.items():
        if getattr(args, option) != defaults[option] and args.sweep not in sweeps:
            parser.error(f"--{option.replace('_', '-')} does not apply to {args.sweep}")
    if args.sweep == "mu" and args.along != "complexity":
        given = [o for o in GRID_OPTIONS if getattr(args, o) is not None]
        if given:
            parser.error(f"mu --along {args.along} takes its grid from --source, "
                         f"not --{given[0].replace('_', '-')}")
    if args.sweep == "mu" and args.along == "complexity" and args.seed is not None:
        parser.error("mu --along complexity reuses the stored orders and draws no random "
                     "numbers: no --seed")
    if args.sweep != "mu" and args.source:
        parser.error("--source applies to mu only")
    if args.model == "both" and args.sweep != "random-ensemble":
        parser.error("--model both applies to random-ensemble only")
    if args.sweep == "random-ensemble" and args.model != "both" and not (args.check or args.dry_run):
        parser.error("random-ensemble writes both models into one file: use --model both")
    if args.no_biomass and not args.layout:
        parser.error("--no-biomass needs --layout")
    if args.check and args.force:
        parser.error("--check and --force exclude each other")
    if args.chunk < 1:
        parser.error("--chunk must be >= 1")
    if args.n_reps is not None and args.n_reps < 1:
        parser.error("--n-reps must be >= 1")
    return args


# ---------------------------------------------------------------- resolved settings
@dataclass
class Settings:
    """Every setting of one sweep after defaults are filled in. None = does not apply.

    Attributes
    ----------
    sweep : str
        Sweep name, e.g. "complexity".
    model : str
        Model id, or "both" (random-ensemble).
    out : pathlib.Path or None
        Output file.
    n_reps : int or None
        Replicates, or randomized networks.
    seed : int or None
        RNG seed, or first network seed.
    complexity_grid : Grid or None
        phi and f grids.
    richness_grid : Grid or None
        phi and f grids.
    along : str or None
        mu: "complexity", "richness" or "joint".
    source : str or None
        mu: input file in the data folder.
    alpha : float or None
        targeted: centrality bias exponent.
    pareto_shape : float or None
        targeted: Pareto noise shape.
    models : list of str or None
        random-ensemble: model ids in the file.
    chunk : int or None
        random-ensemble: seeds per child process.
    n_sources : int or None
        random-structure: path sources, 0 = all.
    path_seed : int or None
        random-structure: path sample seed.
    layout : bool
        random-structure --layout (the Fig. 7 file).
    layout_seed : int or None
        --layout: spring-layout seed and iterations.
    layout_iterations : int or None
        --layout: spring-layout seed and iterations.
    biomass : bool or None
        --layout: run the biomass-precursor check.
    """
    sweep: str
    model: str                               # model id, or "both" (random-ensemble)
    out: Path | None = None                  # output file
    n_reps: int | None = None                # replicates, or randomized networks
    seed: int | None = None                  # RNG seed, or first network seed
    complexity_grid: Grid | None = None      # phi grid
    richness_grid: Grid | None = None        # f grid
    along: str | None = None                 # mu: complexity, richness or joint
    source: str | None = None                # mu: input file in the data folder
    alpha: float | None = None               # targeted: centrality bias exponent
    pareto_shape: float | None = None        # targeted: Pareto noise shape
    models: list[str] | None = None          # random-ensemble: model ids in the file
    chunk: int | None = None                 # random-ensemble: seeds per child process
    n_sources: int | None = None             # random-structure: path sources, 0 = all
    path_seed: int | None = None             # random-structure: path sample seed
    layout: bool = False                     # random-structure --layout (fig07 file)
    layout_seed: int | None = None
    layout_iterations: int | None = None
    biomass: bool | None = None              # --layout: run the biomass-precursor check

    def describe(self) -> str:
        """The settings that apply, as 'name=value' pairs (for the log).

        Returns
        -------
        str
            Comma-separated pairs, without `out` and without unset (None) fields.
        """
        return ", ".join(f"{f.name}={getattr(self, f.name)}" for f in fields(self)
                         if f.name != "out" and getattr(self, f.name) is not None
                         and not (f.name == "layout" and not self.layout))


def _grid(args: argparse.Namespace, axis: str, default: Grid) -> Grid:
    """The grid for `axis` ("phi" or "f"): command-line values where given, else `default`."""
    start = getattr(args, f"{axis}_min")
    stop = getattr(args, f"{axis}_max")
    n_points = getattr(args, f"n_{axis}")
    return (float(default[0] if start is None else start),
            float(default[1] if stop is None else stop),
            int(default[2] if n_points is None else n_points))


def _resolve_mu(args: argparse.Namespace, settings: Settings) -> str:
    """Fill in the mu settings (n_reps and seed default to the source file's). Returns the file name."""
    model_id, is_iml = args.model, args.model == "iML1515"
    settings.along = args.along
    if args.along == "complexity":
        settings.complexity_grid = _grid(args, "phi", (0.95, 1.0, 51) if is_iml else (0.0, 1.0, 101))
        settings.source = args.source or f"complexity_{model_id}.npz"
        zoomed = settings.complexity_grid[:2] != FULL_GRID
        name = f"mu_{model_id}{'_zoomed' if zoomed else ''}.npz"
    elif args.along == "richness":
        settings.source = args.source or f"richness_{model_id}.npz"
        name = f"mu_richness_{model_id}.npz"
    else:
        settings.source = args.source or ("joint_iML1515_zoomed.npz" if is_iml else "joint_textbook.npz")
        name = f"mu_joint_{model_id}{'_zoomed' if 'zoomed' in settings.source else ''}.npz"

    settings.n_reps, settings.seed = args.n_reps, args.seed
    source_path = paths.DATA_DIR / settings.source
    if not source_path.exists():
        if not args.dry_run:
            raise SystemExit(f"{settings.source} not found in {paths.DATA_DIR}")
        return name
    source = np.load(source_path)
    if args.along == "complexity":
        n_source_reps = len(source["nstar_fba"])
    elif args.along == "richness":
        n_source_reps = len(source["nstar_f"])
    else:                           # notebook B8 did not store n_reps; it used 20
        n_source_reps = int(source["n_reps"]) if "n_reps" in source.files else 20
    if settings.n_reps is None:
        settings.n_reps = n_source_reps
    if settings.seed is None and args.along != "complexity":
        settings.seed = int(source["seed"]) if "seed" in source.files else SEED[args.along]
    if args.along == "complexity" and settings.n_reps > n_source_reps:
        raise SystemExit(f"--n-reps {settings.n_reps} > {n_source_reps} orders in {settings.source}")
    return name


def resolve(args: argparse.Namespace) -> Settings:
    """Fill in every default, including the output file name.

    Parameters
    ----------
    args : argparse.Namespace
        Output of `parse_args`.

    Returns
    -------
    Settings
        Every setting that applies to the sweep.
    """
    sweep, model_id = args.sweep, args.model
    is_iml = model_id == "iML1515"
    settings = Settings(sweep=sweep, model=model_id)
    if sweep in ("complexity", "richness", "joint", "targeted"):
        settings.n_reps = args.n_reps or FBA_REPS
        settings.seed = SEED[sweep] if args.seed is None else args.seed

    if sweep == "essentiality":
        name = f"model_summary_{model_id}.json"
    elif sweep == "complexity":
        settings.complexity_grid = _grid(args, "phi", (0.0, 1.0, 101))
        name = f"complexity_{model_id}.npz"
    elif sweep == "richness":
        settings.richness_grid = _grid(args, "f", (0.0, 1.0, 101))
        name = f"richness_{model_id}.npz"
    elif sweep == "joint":
        settings.complexity_grid = _grid(args, "phi", (0.95 if is_iml else 0.0, 1.0, 50))
        settings.richness_grid = _grid(args, "f", (0.6 if is_iml else 0.0, 1.0, 50))
        zoomed = (settings.complexity_grid[:2] != FULL_GRID
                  or settings.richness_grid[:2] != FULL_GRID)
        name = f"joint_{model_id}{'_zoomed' if zoomed else ''}.npz"
    elif sweep == "targeted":
        settings.alpha, settings.pareto_shape = args.alpha, args.pareto_shape
        name = f"targeted_{model_id}.npz"
    elif sweep == "mu":
        name = _resolve_mu(args, settings)
    elif sweep == "random-ensemble":
        settings.n_reps = args.n_reps or N_NETWORKS
        settings.seed = SEED[sweep] if args.seed is None else args.seed
        settings.models = ["textbook", "iML1515"] if model_id == "both" else [model_id]
        settings.chunk = args.chunk
        name = f"random_ensemble_{settings.n_reps}.npz"
    elif sweep == "random-structure" and args.layout:
        settings.seed = SEED[sweep] if args.seed is None else args.seed
        settings.layout = True
        settings.layout_seed, settings.layout_iterations = LAYOUT_SEED, LAYOUT_ITERATIONS
        settings.biomass = not args.no_biomass
        name = f"random_structure_{model_id}.npz"
    else:                           # random-structure ensemble (D3)
        settings.seed = SEED[sweep] if args.seed is None else args.seed
        settings.n_reps = args.n_reps or N_NETWORKS
        settings.n_sources = args.n_sources if args.n_sources is not None else (200 if is_iml else 0)
        settings.path_seed = args.path_seed
        name = f"random_structure_ensemble_{model_id}.npz"
    settings.out = paths.DATA_DIR / (args.out or name)
    return settings


# ---------------------------------------------------------------- metadata, output
def command_line(argv: list[str]) -> str:
    """The command as typed, with PERCFBA_DATA in front when it is set.

    Parameters
    ----------
    argv : list of str
        Arguments without the program name.

    Returns
    -------
    str
        E.g. "python -m percfba.run complexity --model textbook".
    """
    env = (f"PERCFBA_DATA={shlex.quote(os.environ['PERCFBA_DATA'])} "
           if "PERCFBA_DATA" in os.environ else "")
    return env + "python -m percfba.run " + shlex.join(argv)


def stamps(argv: list[str], solver: str | None = None) -> dict:
    """Provenance stored in every output file: command, git hash, time and versions.

    Parameters
    ----------
    argv : list of str
        Arguments without the program name.
    solver : str, optional
        Module name of the LP solver interface that ran the FBA.

    Returns
    -------
    dict
        Stamp name -> string.
    """
    import networkx as nx
    stamp = dict(command=command_line(argv), git_hash=paths.git_hash(),
                 created=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                 python_version=platform.python_version(), numpy_version=np.__version__,
                 networkx_version=nx.__version__)
    try:
        import cobra
        stamp["cobra_version"] = cobra.__version__
    except ImportError:
        pass
    if solver is not None:
        stamp["solver"] = solver
    return stamp


def compare(path: Path, result: dict) -> bool:
    """Compare the keys `result` shares with the existing file, logging each mismatch.

    Parameters
    ----------
    path : pathlib.Path
        Existing .npz or .json output.
    result : dict
        The new result.

    Returns
    -------
    bool
        True if every shared key holds equal values.
    """
    existing = np.load(path, allow_pickle=False)
    all_same = True
    for key, value in result.items():
        if key not in existing.files:
            continue
        old, new = np.asarray(existing[key]), np.asarray(value)
        if old.dtype.kind in "fc" or new.dtype.kind in "fc":
            same = old.shape == new.shape and np.allclose(old, new, equal_nan=True)
        else:
            same = old.shape == new.shape and np.array_equal(old, new)
        log(f"  {key:16s} {'same' if same else 'DIFFERENT'}  existing {old.shape}, new {new.shape}")
        all_same &= bool(same)
    return all_same


def finish(args: argparse.Namespace, settings: Settings, result: dict, stamp: dict) -> int:
    """--check: compare with the existing file; else write it (npz, or json for essentiality).

    Parameters
    ----------
    args : argparse.Namespace
        Parsed options (for --check).
    settings : Settings
        Resolved settings (for the output path).
    result : dict
        Arrays or JSON fields to save.
    stamp : dict
        Provenance from `stamps`, saved with the result.

    Returns
    -------
    int
        Exit code: 0 on success, 1 if --check found a mismatch.
    """
    out = settings.out
    if args.check:
        all_same = compare(out, result)
        log(f"CHECK {'OK' if all_same else 'FAILED'}: {out}")
        return 0 if all_same else 1
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.suffix == ".json":
        with open(out, "w") as f:
            json.dump({**result, **stamp}, f, indent=1)
    else:
        np.savez_compressed(out, **result, **stamp)
    log(f"wrote {out}")
    return 0


def load_model(model_id: str):
    """Load the model on the complete medium.

    Parameters
    ----------
    model_id : str
        "textbook" or "iML1515".

    Returns
    -------
    setup : percfba.model.ModelSetup
        The model and its reaction lists.
    solver : str
        Module name of the LP solver interface.
    """
    from percfba.model import load
    setup = load(model_id, log=log)
    solver = setup.model.solver.interface.__name__
    log(f"{model_id}: {len(setup.internal)} internal reactions, {len(setup.exchanges)} exchanges; "
        f"solver {solver}; complete-medium growth {setup.model.slim_optimize():.3f}")
    if "gurobi" not in solver:
        log("WARNING: not Gurobi; the cached files were made with Gurobi in the M3 env")
    return setup, solver


# ---------------------------------------------------------------- FBA sweeps
def mean_field_inputs(setup):
    """Empirical degree pmfs, f_supplied and k of the model (no FBA).

    Parameters
    ----------
    setup : percfba.model.ModelSetup
        The loaded model.

    Returns
    -------
    percfba.meanfield.DegreeStats
    """
    from percfba import meanfield
    from percfba.model import model_to_graph

    stats = meanfield.degree_stats(model_to_graph(setup.model), setup.model, setup.internal,
                                   setup.exchanges, setup.objective_ids)
    expected = meanfield.K_PRECURSORS[setup.model_id]
    if stats.n_precursors != expected:
        log(f"WARNING: k = {stats.n_precursors}, K_PRECURSORS says {expected}")
    log(f"mean field: f_supplied {stats.f_supplied:.3f}, k {stats.n_precursors}")
    return stats


def essentiality_counts(setup):
    """Essential reactions and exchanges, logged.

    Parameters
    ----------
    setup : percfba.model.ModelSetup
        The loaded model.

    Returns
    -------
    percfba.sweeps.Essentiality
    """
    from percfba.sweeps import essentiality
    counts = essentiality(setup)
    log(f"essential reactions: complete medium E = {counts.n_essential_complete}, minimal medium "
        f"E = {counts.n_essential_minimal}; essential exchanges (complete medium) "
        f"E_m = {counts.n_essential_exchanges}")
    return counts


def run_essentiality(settings: Settings, setup) -> dict:
    """Growth rates and essential-reaction counts on the complete and minimal media.

    Parameters
    ----------
    settings : Settings
        Resolved settings (`resolve`).
    setup : percfba.model.ModelSetup
        Model on the complete medium (`load_model`).

    Returns
    -------
    dict
        Arrays under the data keys of model_summary_<model>.json (see docs/VARIABLES.md), as JSON fields.
    """
    counts = essentiality_counts(setup)
    model = setup.model
    growth_complete = model.slim_optimize()
    with model:
        model.medium = setup.ref_medium
        growth_minimal = model.slim_optimize()
    log(f"growth: complete medium {growth_complete:.3f}, reference minimal medium {growth_minimal:.3f}")
    return dict(model=settings.model, growth_complete=growth_complete,
                growth_minimal=growth_minimal, n_internal=len(setup.internal),
                n_exchanges=len(setup.exchanges), reference_medium=dict(setup.ref_medium),
                **counts.as_record())


def run_complexity(settings: Settings, setup) -> dict:
    """Complexity sweep (paper §4.2): FBA thresholds n*_phi and the mean-field curve S(phi).

    Parameters
    ----------
    settings : Settings
        Resolved settings (`resolve`).
    setup : percfba.model.ModelSetup
        Model on the complete medium (`load_model`).

    Returns
    -------
    dict
        Arrays under the data keys of complexity_<model>.npz (see docs/VARIABLES.md).
    """
    from percfba import meanfield
    from percfba.sweeps import complexity_sweep, logistic_fit, p_grow

    counts = essentiality_counts(setup)
    stats = mean_field_inputs(setup)
    n_internal = len(setup.internal)
    complexity_grid = np.linspace(*settings.complexity_grid)
    orders, threshold_index = complexity_sweep(setup, n_reps=settings.n_reps, seed=settings.seed,
                                               log=log)
    producible_fraction, critical_complexity = meanfield.complexity_curve(
        complexity_grid, stats.f_supplied, stats.substrate_pmf, stats.producer_pmf)
    complexity_threshold = threshold_index / n_internal
    log(f"FBA phi* mean {complexity_threshold.mean():.3f} width {complexity_threshold.std():.3f}; "
        f"mean-field phi_c {critical_complexity}")
    if critical_complexity is not None:
        log(f"theory gap Delta = {complexity_threshold.mean() - critical_complexity:.3f}")
    try:
        fit = logistic_fit(complexity_grid, p_grow(threshold_index, n_internal, complexity_grid))
        log(f"logistic fit FBA (phi_c, scale): {fit}")
    except (RuntimeError, TypeError, ValueError) as error:
        log(f"logistic fit failed: {error}")
    return dict(phis=complexity_grid, orders=orders, nstar_fba=threshold_index,
                S_mf=producible_fraction, N=n_internal, E=counts.n_essential_complete,
                n_reps=settings.n_reps, seed=settings.seed)


def run_richness(settings: Settings, setup) -> dict:
    """Richness sweep (paper §4.3): FBA thresholds n*_f and the mean-field curve S(f).

    Parameters
    ----------
    settings : Settings
        Resolved settings (`resolve`).
    setup : percfba.model.ModelSetup
        Model on the complete medium (`load_model`).

    Returns
    -------
    dict
        Arrays under the data keys of richness_<model>.npz (see docs/VARIABLES.md).
    """
    from percfba import meanfield
    from percfba.sweeps import richness_sweep

    counts = essentiality_counts(setup)
    stats = mean_field_inputs(setup)
    n_exchanges = len(setup.exchanges)
    richness_grid = np.linspace(*settings.richness_grid)
    threshold_index = richness_sweep(setup, n_reps=settings.n_reps, seed=settings.seed, log=log)
    producible_fraction, _ = meanfield.supply_curve(richness_grid * stats.f_supplied, 1.0,
                                                    stats.substrate_pmf, stats.producer_pmf)
    richness_threshold = threshold_index / n_exchanges
    log(f"FBA f* mean {richness_threshold.mean():.3f} width {richness_threshold.std():.3f}; "
        f"mean-field f_c {meanfield.critical_richness(richness_grid, producible_fraction)}")
    return dict(fs=richness_grid, nstar_f=threshold_index, S_mf_f=producible_fraction,
                M=n_exchanges, E_m=counts.n_essential_exchanges,
                n_reps=settings.n_reps, seed=settings.seed)


def run_joint(settings: Settings, setup) -> dict:
    """Joint (f, phi) sweep (paper §4.4): FBA P_grow and mean-field S^k on one grid.

    Parameters
    ----------
    settings : Settings
        Resolved settings (`resolve`).
    setup : percfba.model.ModelSetup
        Model on the complete medium (`load_model`).

    Returns
    -------
    dict
        Arrays under the data keys of joint_<model>.npz (see docs/VARIABLES.md).
    """
    from percfba import meanfield
    from percfba.sweeps import joint_sweep

    stats = mean_field_inputs(setup)
    richness_grid = np.linspace(*settings.richness_grid)
    complexity_grid = np.linspace(*settings.complexity_grid)
    p_grow = joint_sweep(setup, richness_grid, complexity_grid, n_reps=settings.n_reps,
                         seed=settings.seed, log=log)
    p_grow_meanfield = meanfield.p_grow_meanfield_grid(
        complexity_grid, richness_grid, stats.f_supplied, stats.substrate_pmf,
        stats.producer_pmf, stats.n_precursors)
    log(f"viable: {(p_grow > 0).sum()} of {p_grow.size} grid points grow in some replicate")
    return dict(f_vals=richness_grid, phi_vals=complexity_grid, viable=p_grow,
                mf=p_grow_meanfield, n_reps=settings.n_reps, seed=settings.seed)


def _mu_along_complexity(settings: Settings, setup, source, full_growth_rate: float) -> dict:
    """Growth rate along the complexity sweep's stored removal orders."""
    from percfba.sweeps import mu_sweep

    n_internal, n_reps = len(setup.internal), settings.n_reps
    orders, threshold_index = source["orders"][:n_reps], source["nstar_fba"][:n_reps]
    if int(source["N"]) != n_internal or orders.shape != (n_reps, n_internal):
        raise SystemExit(f"{settings.source}: N {int(source['N'])} / orders {orders.shape} do not "
                         f"fit {settings.model} (N = {n_internal}, n_reps {n_reps})")
    complexity_grid = np.linspace(*settings.complexity_grid)
    log(f"{settings.source}: {n_reps} replicates, phi* = {(threshold_index / n_internal).mean():.4f}")
    sweep = mu_sweep(setup.model, setup.internal, orders, threshold_index, n_internal,
                     complexity_grid, full_growth_rate, log=log)
    n_viable = np.isfinite(sweep.growth_rate).sum(axis=0)
    _log_mu_rows(complexity_grid, n_viable, sweep.mean_growth_rate, sweep.growth_rate_sd)
    return dict(phis_mu=complexity_grid, mu=sweep.growth_rate, mu_bar=sweep.mean_growth_rate,
                mu_std=sweep.growth_rate_sd, mu_n_nan=sweep.n_not_viable, n_viable=n_viable,
                mu_full=full_growth_rate, N=n_internal, n_reps=n_reps, source=settings.source)


def _mu_along_richness(settings: Settings, setup, source, full_growth_rate: float) -> dict:
    """Growth rate along the richness sweep, replaying its nutrient orders from the seed."""
    from percfba import sweeps

    n_exchanges, n_reps, seed = len(setup.exchanges), settings.n_reps, settings.seed
    if n_exchanges != int(source["M"]):
        raise SystemExit(f"{settings.source}: M = {int(source['M'])}, model has {n_exchanges} exchanges")
    richness_grid = source["fs"]
    log(f"richness: {n_reps} reps, seed {seed}, {len(richness_grid)} f values (from {settings.source})")
    nutrient_orders = sweeps.richness_orders(setup.exchanges, n_reps, seed)
    growth_rate = sweeps.mu_richness_sweep(setup.model, setup.exchanges, nutrient_orders,
                                           richness_grid, full_growth_rate, log=log)
    mean_growth_rate, growth_rate_sd, n_viable = sweeps.mu_stats(growth_rate)
    p_grow_replayed = n_viable / n_reps
    p_grow_source = sweeps.p_grow(source["nstar_f"], n_exchanges, richness_grid)
    _log_mu_rows(richness_grid, n_viable, mean_growth_rate, growth_rate_sd)
    _log_replay(settings.source, n_reps == len(source["nstar_f"])
                and np.allclose(p_grow_replayed, p_grow_source))
    return dict(fs=richness_grid, mu=growth_rate, mu_bar=mean_growth_rate, mu_std=growth_rate_sd,
                n_viable=n_viable, P_check=p_grow_replayed, P_cached=p_grow_source,
                mu_full=full_growth_rate, M=n_exchanges, n_reps=n_reps, seed=seed,
                source=settings.source)


def _mu_along_joint(settings: Settings, setup, source, full_growth_rate: float) -> dict:
    """Growth rate on the joint (f, phi) grid, replaying its orders from the seed."""
    from percfba import sweeps

    n_internal, n_exchanges = len(setup.internal), len(setup.exchanges)
    n_reps, seed = settings.n_reps, settings.seed
    richness_grid, complexity_grid = source["f_vals"], source["phi_vals"]
    p_grow_source = source["viable"]
    log(f"joint: {n_reps} reps, seed {seed}, grid {len(richness_grid)} f x {len(complexity_grid)} "
        f"phi (from {settings.source})")
    orders = sweeps.joint_orders(n_internal, setup.exchanges, n_reps, seed)
    growth_rate = sweeps.mu_joint_sweep(setup.model, setup.internal, setup.exchanges, orders,
                                        richness_grid, complexity_grid, full_growth_rate, log=log)
    mean_growth_rate, growth_rate_sd, n_viable = sweeps.mu_stats(growth_rate)
    p_grow_replayed = n_viable / n_reps
    _log_replay(settings.source, bool(np.allclose(p_grow_replayed, p_grow_source)))
    return dict(f_vals=richness_grid, phi_vals=complexity_grid, mu=growth_rate,
                mu_bar=mean_growth_rate, mu_std=growth_rate_sd, n_viable=n_viable,
                viable_check=p_grow_replayed, viable_cached=p_grow_source,
                mu_full=full_growth_rate, N=n_internal, M=n_exchanges, n_reps=n_reps, seed=seed,
                source=settings.source)


def _log_mu_rows(grid, n_viable, mean_growth_rate, growth_rate_sd) -> None:
    for value, n, mean, sd in zip(grid, n_viable, mean_growth_rate, growth_rate_sd):
        if n:
            log(f"  {value:.4f}  n_viable {n:4d}  mu_bar {mean:.4f}  mu_std {sd:.4f}")


def _log_replay(source: str, matches: bool) -> None:
    """Report whether the replayed orders give the source sweep's P_grow (they should: same seed)."""
    log(("viable fraction matches " if matches else
         "WARNING: replayed orders differ from the source sweep: viable fraction differs from ")
        + source)


def run_mu(settings: Settings, setup) -> dict:
    """Growth rate mu of the damaged networks along one sweep (paper §4.5).

    `settings.along` picks the sweep whose replicates are replayed: complexity (mu_<model>.npz),
    richness (mu_richness_<model>.npz) or joint (mu_joint_<model>.npz).

    Parameters
    ----------
    settings : Settings
        Resolved settings (`resolve`).
    setup : percfba.model.ModelSetup
        Model on the complete medium (`load_model`).

    Returns
    -------
    dict
        Arrays under the data keys of the output file (see docs/VARIABLES.md).
    """
    full_growth_rate = setup.model.slim_optimize()
    source = np.load(paths.data(settings.source))
    along = {"complexity": _mu_along_complexity, "richness": _mu_along_richness,
             "joint": _mu_along_joint}[settings.along]
    return along(settings, setup, source, full_growth_rate)


def run_targeted(settings: Settings, setup) -> dict:
    """Centrality-targeted removal: thresholds n* per centrality metric.

    Parameters
    ----------
    settings : Settings
        Resolved settings (`resolve`).
    setup : percfba.model.ModelSetup
        Model on the complete medium (`load_model`).

    Returns
    -------
    dict
        Arrays under the data keys of targeted_<model>.npz (see docs/VARIABLES.md).
    """
    from percfba.targeted import targeted_sweep

    n_internal = len(setup.internal)
    metrics, threshold_index = targeted_sweep(
        setup, n_reps=settings.n_reps, seed=settings.seed, alpha=settings.alpha,
        pareto_shape=settings.pareto_shape, log=log)
    for i, metric in enumerate(metrics):
        complexity_threshold = threshold_index[i] / n_internal
        log(f"  {metric:15s} mean phi* {complexity_threshold.mean():.4f} "
            f"(std {complexity_threshold.std():.4f})")         # np.std, ddof = 0
    return dict(metrics=np.array(metrics), nstar=threshold_index, N=n_internal,
                n_reps=settings.n_reps, alpha=settings.alpha,
                pareto_shape=settings.pareto_shape, seed=settings.seed)


# ---------------------------------------------------------------- random networks
def checkpoint_path(settings: Settings) -> Path:
    """Where random-ensemble keeps finished records between chunks: <out>.partial.json.

    Parameters
    ----------
    settings : Settings
        Resolved settings (for the output path).

    Returns
    -------
    pathlib.Path
    """
    return settings.out.with_name(settings.out.stem + ".partial.json")


def _checkpoint_settings(settings: Settings) -> dict:
    """What the records depend on; a checkpoint with other settings is never resumed."""
    return dict(seed=int(settings.seed), n_reps=int(settings.n_reps), models=list(settings.models))


def _load_checkpoint(path: Path, run_settings: dict) -> dict:
    if not path.exists():
        return {}
    with open(path) as f:
        checkpoint = json.load(f)
    if checkpoint["settings"] != run_settings:
        raise SystemExit(f"{path} holds a run with other settings ({checkpoint['settings']}, now "
                         f"{run_settings}); delete it to start over")
    log(f"checkpoint {path}: "
        + ", ".join(f"{k} {len(v)} seeds" for k, v in checkpoint["records"].items()))
    return checkpoint["records"]


def _save_checkpoint(path: Path, run_settings: dict, records: dict) -> None:
    """Write via a temporary file and os.replace, so a crash mid-write keeps the last checkpoint."""
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w") as f:
        json.dump({"settings": run_settings, "records": records}, f)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def _classify_seeds(settings: Settings, model_id: str, seeds: list[int], records: list,
                    save: Callable[[], None]) -> None:
    """Classify the seeds not yet in `records`, one chunk per fresh child process."""
    import multiprocessing as mp
    from percfba import randomize
    from percfba.network_stats import load_graph

    prefix = ENSEMBLE_PREFIX[model_id]
    todo = seeds[len(records):]
    if not todo:
        log(f"{prefix}: all {len(records)} seeds in checkpoint")
        return
    graph = load_graph(model_id)
    log(f"{prefix}: {graph.number_of_nodes()} nodes, {graph.number_of_edges()} edges; seeds "
        f"{todo[0]}..{todo[-1]}" + (f" (resuming; {len(records)} in checkpoint)" if records else "")
        + f"; {settings.chunk} per child process")
    progress = Progress(len(todo), f"[{prefix}] seeds", log)
    # A spawned child starts clean (no Gurobi state copied from this process) and returns the
    # memory cobra/Gurobi leak per seed when it exits.
    pool = mp.get_context("spawn").Pool(processes=1, maxtasksperchild=1)
    try:
        for i in range(0, len(todo), settings.chunk):
            chunk = todo[i:i + settings.chunk]
            records.extend(pool.apply(randomize.classify_chunk, (model_id, graph, chunk)))
            save()
            progress.step(len(chunk))
        pool.close()
    except BaseException:
        pool.terminate()
        raise
    finally:
        pool.join()


def run_random_ensemble(settings: Settings) -> tuple[dict, str]:
    """Classify the growth failure of every randomized network, per model (paper §4.6, Fig. 6).

    Seeds run in chunks, each chunk in a fresh child process (randomize.classify_chunk), and
    the records are checkpointed after every chunk; rerunning the same command resumes.

    Parameters
    ----------
    settings : Settings
        Resolved settings (models, seeds, chunk size, output path).

    Returns
    -------
    result : dict
        Arrays under the data keys of random_ensemble_1000.npz.
    solver : str
        Module name of the LP solver interface.
    """
    import cobra
    from percfba.randomize import OUTCOME_CATS

    seeds = [int(s) for s in range(settings.seed, settings.seed + settings.n_reps)]
    settings.out.parent.mkdir(parents=True, exist_ok=True)
    path, run_settings = checkpoint_path(settings), _checkpoint_settings(settings)
    done = _load_checkpoint(path, run_settings)

    result = dict(seeds=np.array(seeds),
                  categories=np.array(["grows", "fails Sv = 0 only", "fails missing path"]),
                  source="percfba.run random-ensemble (classify_randomized_runs, Random nb cell 4)")
    for model_id in settings.models:
        prefix = ENSEMBLE_PREFIX[model_id]
        records = done.setdefault(prefix, [])
        _classify_seeds(settings, model_id, seeds, records,
                        save=lambda: _save_checkpoint(path, run_settings, done))
        if [x["seed"] for x in records] != seeds:
            raise SystemExit(f"{prefix}: checkpoint seeds do not match {seeds[0]}..{seeds[-1]}")
        category = np.array([OUTCOME_CATS.index(x["plain_cat"]) for x in records], dtype=np.int8)
        result.update({
            f"{prefix}_cat": category,
            f"{prefix}_missing_sv0": np.array([x["missing_strict"] for x in records], dtype=np.int16),
            f"{prefix}_missing_paths": np.array([x["missing_paths_only"] for x in records],
                                                dtype=np.int16),
            f"{prefix}_mu_strict": np.array([x["mu_strict"] for x in records]),
            f"{prefix}_n_prec": int(records[0]["n_prec"])})
        for i, name in enumerate(OUTCOME_CATS):
            log(f"  {name:36s}: {int((category == i).sum()):4d}/{len(category)}")
    return result, cobra.Configuration().solver.__name__    # e.g. optlang.gurobi_interface


def run_random_structure(settings: Settings) -> dict:
    """D3: graph statistics of the real network and of every randomized network (no FBA).

    Parameters
    ----------
    settings : Settings
        Resolved settings (model, seeds, path sampling, output path).

    Returns
    -------
    dict
        Arrays under the data keys of random_structure_ensemble_<model>.npz.
    """
    from percfba import randomize
    from percfba.network_stats import MODEL_SOURCE, load_graph, structure_row

    model_id = settings.model
    graph, protect = load_graph(model_id), randomize.PROTECT[model_id]
    n_sources = settings.n_sources or None          # 0 = all sources (exact)
    seeds = np.arange(settings.seed, settings.seed + settings.n_reps)
    log(f"{model_id}: {graph.number_of_nodes()} nodes, {graph.number_of_edges()} edges; protect "
        f"{protect}; path sources {'all' if n_sources is None else n_sources}; "
        f"seeds {seeds[0]}..{seeds[-1]}")
    real = structure_row(graph, protect, n_sources, settings.path_seed)
    rows = []
    progress = Progress(len(seeds), "networks", log)
    for seed in seeds:
        randomized = randomize.randomize_graph(graph, protect=protect, seed=int(seed))
        rows.append(structure_row(randomized, protect, n_sources, settings.path_seed + 1 + int(seed)))
        progress.step()
    result = dict(seeds=seeds, protect=np.array(protect), n_sources=settings.n_sources,
                  path_seed=settings.path_seed, model_source=MODEL_SOURCE[model_id])
    for key in real:
        result[f"real_{key}"] = real[key]
        result[f"rand_{key}"] = np.array([row[key] for row in rows])
    for key in ("pct_scc", "pct_source", "pct_wcc", "mean_path_length", "reach_pct", "stuck_mets"):
        values = result[f"rand_{key}"]
        sd = values.std(ddof=1) if len(values) > 1 else 0
        log(f"  {key:18s} real {real[key]:9.3f}   randomized {values.mean():9.3f} +- {sd:.3f}")
    return result


def run_random_layout(settings: Settings) -> tuple[dict, str]:
    """Fig. 7 data: real vs one randomized network, layouts and per-node classes.

    Parameters
    ----------
    settings : Settings
        Resolved settings (model, seed, layout options, output path).

    Returns
    -------
    result : dict
        Arrays under the data keys of random_structure_<model>.npz.
    solver : str
        Module name of the LP solver interface.
    """
    import cobra
    from percfba import randomize
    from percfba.network_stats import MODEL_SOURCE, load_graph

    model_id = settings.model
    real, protect = load_graph(model_id), randomize.PROTECT[model_id]
    randomized = randomize.randomize_graph(real, protect=protect, seed=settings.seed)
    nodes = list(real.nodes)
    result = {}
    for name, graph in (("real", real), ("rand", randomized)):
        log(f"layout and structure: {name}")
        positions = randomize.distributed_spring_layout(graph, seed=settings.layout_seed,
                                                        iterations=settings.layout_iterations)
        data = randomize.figure_data(graph, positions, nodes, protect=protect,
                                     biomass=settings.biomass)
        log(f"  {name}: " + ", ".join(f"{zone} {data[f'pct_{zone}']:.1f} %"
                                      for zone in randomize.FIG_ZONES)
            + f"; reach {data['reach_pct']:.1f} %, {int(data['stuck_mets'])} stuck")
        result.update({f"{name}_{key}": np.asarray(value) for key, value in data.items()})
    result.update(nodes=np.array(nodes),
                  is_reaction=np.array([real.nodes[n]["bipartite"] == 1 for n in nodes]),
                  rand_seed=settings.seed, layout_seed=settings.layout_seed,
                  layout_iterations=settings.layout_iterations, biomass_check=settings.biomass,
                  model_source=MODEL_SOURCE[model_id])
    return result, cobra.Configuration().solver.__name__    # e.g. optlang.gurobi_interface


# ---------------------------------------------------------------- main
FBA_RUNNERS = {"essentiality": run_essentiality, "complexity": run_complexity,
               "richness": run_richness, "joint": run_joint, "mu": run_mu,
               "targeted": run_targeted}


def main(argv: list[str] | None = None) -> int:
    """Command line entry point: parse, resolve, run the sweep, then save or --check.

    Parameters
    ----------
    argv : list of str, optional
        Arguments without the program name. Defaults to sys.argv[1:].

    Returns
    -------
    int
        Exit code.
    """
    argv = sys.argv[1:] if argv is None else list(argv)
    args = parse_args(argv)
    settings = resolve(args)
    out = settings.out
    log("settings: " + settings.describe())
    log(f"output: {out}{' (check only, nothing written)' if args.check else ''}")
    if args.check and not out.exists():
        raise SystemExit(f"--check: {out} does not exist")
    if not args.check and out.exists() and not args.force:
        raise SystemExit(f"{out} exists; pass --force to overwrite (or --check to compare)")
    if args.dry_run:
        return 0

    solver = None
    if settings.sweep == "random-structure" and settings.layout:
        result, solver = run_random_layout(settings)
    elif settings.sweep == "random-structure":
        result = run_random_structure(settings)
    elif settings.sweep == "random-ensemble":
        result, solver = run_random_ensemble(settings)
    else:
        setup, solver = load_model(settings.model)
        result = FBA_RUNNERS[settings.sweep](settings, setup)
    exit_code = finish(args, settings, result, stamps(argv, solver))
    if settings.sweep == "random-ensemble" and exit_code == 0:
        checkpoint_path(settings).unlink(missing_ok=True)
        log(f"removed checkpoint {checkpoint_path(settings)}")
    return exit_code


if __name__ == "__main__":
    sys.exit(main())
