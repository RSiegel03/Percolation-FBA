"""Logging for long runs: a timestamped `log()`, a replicate progress bar, and a watcher
for the logs of a running sweep.

The sweeps write to log files (nohup), so the bar is one plain line per milestone instead of a
redrawn terminal bar:

    complexity   37/100  37% [#######.............] 18s elapsed, eta 31s

    python -m percfba.progress                 # latest bar of every logs/*.log
    python -m percfba.progress logs/joint_*.log
    watch -n 30 python -m percfba.progress     # refresh every 30 s during run_full_sweeps.sh
"""
import re
import sys
import time
from pathlib import Path

BAR = re.compile(r"\s(\d+)/(\d+)\s+(\d+)% \[")
_START = time.time()


def log(message: str) -> None:
    """Print `message` after the seconds since this module was imported, e.g. `[   12.3s] done`.

    Flushes at once so that logs written through nohup show progress while a sweep runs.
    """
    print(f"[{time.time() - _START:8.1f}s] {message}", flush=True)


def _dur(s):
    s = int(round(s))
    return f"{s // 3600}h{s % 3600 // 60:02d}m" if s >= 3600 else f"{s // 60}m{s % 60:02d}s" if s >= 60 else f"{s}s"


class Progress:
    """Count finished replicates and log a bar each time another `every` percent is done.

    `log` is the sweep's log function (None: silent, as when a notebook calls a sweep).
    `step(note=...)` appends `note` (for example the replicate's n*) to the line it logs."""

    def __init__(self, total, label="", log=None, every=5, width=20):
        self.total, self.label, self.log = max(int(total), 1), label, log
        self.every, self.width = every, width
        self.done, self.next_pct, self.t0 = 0, 0, time.time()

    def step(self, n=1, note=""):
        self.done += n
        pct = 100 * self.done // self.total
        if self.log is None or (pct < self.next_pct and self.done < self.total):
            return
        self.next_pct = (pct // self.every + 1) * self.every
        fill = self.width * self.done // self.total
        el = time.time() - self.t0
        eta = el * (self.total - self.done) / self.done
        self.log(f"{self.label:12s} {self.done:>{len(str(self.total))}}/{self.total} {pct:3d}% "
                 f"[{'#' * fill}{'.' * (self.width - fill)}] {_dur(el)} elapsed, eta {_dur(eta)}"
                 + (f"  {note}" if note else ""))


def status(path):
    """One line for a sweep log: its latest bar, or done / FAILED / no bar yet."""
    lines = Path(path).read_text(errors="replace").splitlines()
    name = Path(path).stem
    if any(l.startswith("Traceback") for l in lines):
        return f"{name:34s} FAILED   {lines[-1][:80]}"
    if any("wrote " in l or "CHECK " in l for l in lines):
        return f"{name:34s} done     {lines[-1][:12]}"
    bars = [l for l in lines if BAR.search(l)]
    if bars:
        return f"{name:34s} running  {bars[-1].split('] ', 1)[1]}"
    return f"{name:34s} started  {lines[-1][:80] if lines else ''}"


def main(argv=None):
    files = (argv if argv else None) or sorted(Path("logs").glob("*.log"), key=lambda p: p.stat().st_mtime)
    for f in files:
        print(status(f))


if __name__ == "__main__":
    main(sys.argv[1:])
