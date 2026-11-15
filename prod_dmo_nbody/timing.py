"""Running a command under ``/usr/bin/time -v`` and reading its report: wall time, CPU time and peak memory.

Ported from the feasibility study (``wp1feas/timing.py``).
The ledger records these numbers for every part of a run, and the cost model is refitted on them.
"""

import shutil
import subprocess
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
