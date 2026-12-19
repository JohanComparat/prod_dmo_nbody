"""Running a command under ``/usr/bin/time -v`` and reading its report: wall time, CPU time and peak memory.

Ported from the feasibility study (``wp1feas/timing.py``).
The ledger records these numbers for every part of a run, and the cost model is refitted on them.
"""

import contextlib
import resource
import shutil
import subprocess
import time
from pathlib import Path

TIME = "/usr/bin/time"

KEYS = {
    "Elapsed (wall clock) time (h:mm:ss or m:ss)": "wall_time_s",
    "User time (seconds)": "user_time_s",
    "System time (seconds)": "system_time_s",
    "Percent of CPU this job got": "cpu_percent",
    "Maximum resident set size (kbytes)": "max_rss_kb",
    "Exit status": "exit_status",
}
"""Lines of the ``time -v`` report kept, and their names in the result."""


def seconds(hms):
    """Return the seconds of a ``h:mm:ss`` or ``m:ss`` duration."""
    s = 0.0
    for part in hms.split(":"):
        s = 60.0 * s + float(part)
    return s


def parse_time_v(text):
    """Return the numbers of a ``time -v`` report as a dictionary, with ``cpu_time_s`` = user + system."""
    out = {}
    for line in text.splitlines():
        key, _, val = line.strip().rpartition(": ")
        if key in KEYS:
            name = KEYS[key]
            val = val.strip().rstrip("%")
            out[name] = seconds(val) if name == "wall_time_s" else float(val)
    if "user_time_s" in out:
        out["cpu_time_s"] = out["user_time_s"] + out.get("system_time_s", 0.0)
    return out


def wrap(cmd, report):
    """Return `cmd` prefixed by ``time -v -o report``, or unchanged where ``/usr/bin/time`` is missing."""
    if shutil.which(TIME) is None:
        return [str(c) for c in cmd]
    return [TIME, "-v", "-o", str(report), *[str(c) for c in cmd]]


def report(path):
    """Return the parsed ``time -v`` report at `path`, or an empty dictionary if there is none."""
    path = Path(path)
    return parse_time_v(path.read_text()) if path.exists() else {}


def timed(cmd, cwd, log, env=None):
    """Run `cmd` in `cwd` with stdout and stderr to `log`; return its ``time -v`` report with ``returncode``."""
    log = Path(log)
    log.parent.mkdir(parents=True, exist_ok=True)
    rep_path = log.with_suffix(".time")
    rep_path.unlink(missing_ok=True)
    with open(log, "w") as fh:
        rc = subprocess.run(wrap(cmd, rep_path), cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, env=env).returncode
    rep = report(rep_path)
    rep.update({"returncode": rc, "command": " ".join(str(c) for c in cmd), "log": str(log)})
    return rep


def peak_rss_gib():
    """Return the peak resident memory of this process so far, in GiB (``ru_maxrss``, kB on Linux)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20


def cpu_s():
    """Return the CPU time of this process so far, user and system, over all its threads, in s."""
    ru = resource.getrusage(resource.RUSAGE_SELF)
    return ru.ru_utime + ru.ru_stime


class PhaseClock:
    """Wall time, CPU time and peak memory of the phases of a computation, summed over the times a phase is entered.

    ``with clock("fft"): ...`` adds the wall and CPU seconds of the block to phase ``fft`` and records the peak
    memory of the process at its end.
    The CPU time counts every thread of the process, so over the wall time it gives the cores the phase kept busy.
    The peak (``ru_maxrss``) never falls, so the first phase whose value jumps is the one that allocated the memory.
    A clock of None in :func:`phase` times nothing, so that a function takes an optional clock.
    """

    def __init__(self):
        self.seconds = {}
        self.cpu_s = {}
        self.rss_gib = {}

    @contextlib.contextmanager
    def __call__(self, name):
        t0, c0 = time.perf_counter(), cpu_s()
        try:
            yield
        finally:
            self.seconds[name] = self.seconds.get(name, 0.0) + time.perf_counter() - t0
            self.cpu_s[name] = self.cpu_s.get(name, 0.0) + cpu_s() - c0
            self.rss_gib[name] = peak_rss_gib()

    def as_info(self, comm=None):
        """Return ``phases_s`` and ``phases_rss_gib``, each phase at its largest over the ranks of `comm`, and
        ``phases_cpu_s``, each phase summed over them.

        Every rank of `comm` calls it; a phase a rank never entered counts as zero there.
        """
        out = {}
        for mine, key, digits, reduce in [(self.seconds, "phases_s", 3, max), (self.cpu_s, "phases_cpu_s", 1, sum),
                                          (self.rss_gib, "phases_rss_gib", 2, max)]:
            every = [mine] if comm is None else comm.allgather(mine)
            names = sorted({n for d in every for n in d}, key=lambda n: min(
                list(d).index(n) for d in every if n in d))
            out[key] = {n: round(reduce(d.get(n, 0.0) for d in every), digits) for n in names}
        return out


def phase(clock, name):
    """Return ``clock(name)``, or a context that times nothing when `clock` is None."""
    return contextlib.nullcontext() if clock is None else clock(name)
