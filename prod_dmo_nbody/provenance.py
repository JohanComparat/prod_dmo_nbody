"""Provenance of every record: the code version and git hash, and the machine and job it ran on.

A checkout has its git hash, with ``-dirty`` when the work tree has changes.
A copy deployed without its history (``jobs/deploy.sh``) has no ``.git``; its hash is the one recorded in
``DEPLOYED_FROM``, with ``-deployed``.
Ported from the feasibility study (``wp1feas/provenance.py``, ``wp1feas/timing.py``).
"""

import os
import socket
import subprocess
import time
from pathlib import Path

from prod_dmo_nbody import __version__

ROOT = Path(__file__).resolve().parents[1]
"""The checkout (or deployed copy) this package runs from."""


def git_hash(root=ROOT):
    """Return the git hash of `root`: ``<hash>``, ``<hash>-dirty``, ``<hash>-deployed`` or ``unknown``."""
    root = Path(root)
    if not (root / ".git").exists():
        deployed = root / "DEPLOYED_FROM"
        return deployed.read_text().split()[0] + "-deployed" if deployed.exists() else "unknown"
    try:
        h = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True,
                           check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=root,
                               capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    return h + ("-dirty" if dirty else "")


def job_id(env=None):
    """Return the batch job id of this process (``OAR_JOB_ID`` or ``SLURM_JOB_ID``), or None."""
    env = os.environ if env is None else env
    return env.get("OAR_JOB_ID") or env.get("SLURM_JOB_ID") or None


def host():
    """Return the machine this process runs on: host name, CPU model, cores available, memory, job id."""
    cpu = mem = None
    try:
        with open("/proc/cpuinfo") as f:
            cpu = next((line.split(":", 1)[1].strip() for line in f if line.startswith("model name")), None)
        with open("/proc/meminfo") as f:
            mem = next((int(line.split()[1]) / 1024**2 for line in f if line.startswith("MemTotal")), None)
    except OSError:  # not Linux
        pass
    cores = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    return {"hostname": socket.gethostname(), "cpu_model": cpu, "cores": cores, "mem_total_gib": mem,
            "job_id": job_id()}


def stamp():
    """Return the provenance of a record: package version, git hash, host name, process, job id and time."""
    return {"package_version": __version__, "git_hash": git_hash(), "hostname": socket.gethostname(),
            "pid": os.getpid(), "job_id": job_id(), "time": time.strftime("%Y-%m-%dT%H:%M:%S")}
