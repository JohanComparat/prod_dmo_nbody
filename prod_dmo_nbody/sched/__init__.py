"""Batch schedulers behind one interface: local (the laptop) now, OAR (Kraken) in P3, Slurm behind the same calls."""

from prod_dmo_nbody.sched.base import Job, Scheduler
from prod_dmo_nbody.sched.local import Local

__all__ = ["Job", "Local", "Scheduler", "get"]


def get(name):
    """Return the scheduler named by ``PDN_SCHEDULER``; raise ValueError for one not available yet."""
    if name == "local":
        return Local()
    raise ValueError(f"scheduler {name!r} is not available yet: local only (OAR comes with phase P3)")
