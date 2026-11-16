"""Batch schedulers behind one interface: local (the laptop) and OAR (Kraken); Slurm would go behind the same calls."""

from prod_dmo_nbody.sched.base import Job, Scheduler
from prod_dmo_nbody.sched.local import Local
from prod_dmo_nbody.sched.oar import OAR

__all__ = ["OAR", "Job", "Local", "Scheduler", "get"]


def get(name, site=None, gpu=False):
    """Return the scheduler named by ``PDN_SCHEDULER``; OAR reads its project and constraints from `site`."""
    if name == "local":
        return Local()
    if name == "oar":
        if site is None:
            from prod_dmo_nbody import site as site_mod

            site = site_mod.resolve()
        return OAR(site, gpu=gpu)
    raise ValueError(f"scheduler {name!r} is not available: local or oar")
