"""The local scheduler of a laptop: each job runs at once, in the foreground, its walltime as its deadline."""

import os
import subprocess
from pathlib import Path

from prod_dmo_nbody.sched.base import Job, Scheduler


class Local(Scheduler):
    """Runs each job in the foreground and keeps the finished ones in memory."""

    name = "local"

    def __init__(self):
        self._jobs = []

    def submit(self, script, args, *, name, nodes, walltime_h, log, after=None, env=None, cores=None):
        """Run the job now and return it ended; ``PDN_WALLTIME_H`` tells the script its walltime.

        `nodes` must be 1 and `after`, if given, a job that has ended; `cores` sets ``PDN_CORES_PER_NODE``.
        """
        if int(nodes) != 1:
            raise ValueError(f"job {name}: the local scheduler runs one node, not {nodes}")
        if after is not None and not any(j.id == after and j.state == "ended" for j in self._jobs):
            raise ValueError(f"job {name}: the local scheduler runs after an ended job only, not {after!r}")
        full_env = {**os.environ, **(env or {}), "PDN_WALLTIME_H": str(walltime_h)}
        if cores is not None:
            full_env["PDN_CORES_PER_NODE"] = str(int(cores))
        Path(log).parent.mkdir(parents=True, exist_ok=True)
        with open(log, "w") as fh:
            rc = subprocess.run(["bash", str(script), *map(str, args)], stdout=fh, stderr=subprocess.STDOUT,
                                env=full_env).returncode
        job = Job(id=f"local-{len(self._jobs) + 1}", name=name, state="ended", exit_status=rc)
        self._jobs.append(job)
        return job

    def jobs(self, name=None):
        """Return the jobs run by this scheduler, only those named `name` if given."""
        return [j for j in self._jobs if name is None or j.name == name]
