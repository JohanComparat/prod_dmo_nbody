"""The OAR scheduler of GRICAD Kraken: ``oarsub`` and ``oarstat``, from the frontend.

Every job is charged to ``PDN_PROJECT`` and placed on the nodes of ``PDN_CPU_CONSTRAINT`` (or
``PDN_GPU_CONSTRAINT``), the CPU model the codes were built for with ``-march=native``.
OAR sends SIGUSR2 :data:`CHECKPOINT_S` seconds before the walltime (``--checkpoint``); the stages then end
their codes and release the run's lock, since at the walltime itself OAR kills without a signal.
A job runs its script with ``PDN_WALLTIME_H`` and any variables given, set on the command line of the job,
since OAR does not pass the environment of the submission.
A job on part of each of its nodes (``cores``, OAR's ``/nodes=N/core=C``) also gets ``PDN_CORES_PER_NODE`` and its
share of ``PDN_MEM_PER_NODE_GB``, because GADGET-4 allocates its ``MaxMemSize`` per rank at start-up.
On the GPU nodes OAR refuses a request without GPUs ("You must provide gpu or nodes descriptions"), so a job there
asks for :data:`GPUS_PER_JOB` GPUs of each node (``/nodes=N/gpu=G``) and gets the cores OAR attaches to them.

The compute nodes have neither ``oarsub`` nor ``oarstat``: a job cannot submit its successor, so the parts of a
run are queued from the frontend, each after the one before (``-a``).
OAR 3.0.3 starts a job whose anterior is itself still waiting (feasibility study, 13 November 2026), so at most
:data:`MAX_CHAIN` parts are queued at a time.
"""

import re
import shlex
import subprocess

from prod_dmo_nbody.sched.base import Job, Scheduler

GPUS_PER_JOB = 1
"""GPUs asked for on each node of a job of the GPU nodes: PKDGRAV3 runs on one GPU (R14 sizes the boxes)."""

CHECKPOINT_S = 300
"""Seconds before the walltime at which OAR sends SIGUSR2."""
MAX_CHAIN = 2
"""Parts of one run queued at a time."""
STATES = {"Waiting": "waiting", "Hold": "waiting", "toLaunch": "waiting", "Launching": "waiting",
          "toAckReservation": "waiting", "Running": "running", "Finishing": "running", "Suspended": "running",
          "Resuming": "running", "Terminated": "ended", "Error": "ended"}
"""OAR's job states and the states of :class:`~prod_dmo_nbody.sched.base.Job`."""


def walltime(hours):
    """Return `hours` as OAR's ``hh:mm:ss``, rounded up to the minute."""
    minutes = -(-round(float(hours) * 3600) // 60)
    if minutes <= 0:
        raise ValueError(f"a walltime of {hours} h")
    return f"{minutes // 60:02d}:{minutes % 60:02d}:00"


class OAR(Scheduler):
    """``oarsub`` and ``oarstat`` of the site `site` (a resolved :class:`~prod_dmo_nbody.site.Site`).

    `run` replaces :func:`subprocess.run` in the tests.
    """

    name = "oar"

    def __init__(self, site, gpu=False, run=subprocess.run):
        self.gpu = bool(gpu)
        self.project = site.require("PDN_PROJECT")
        self.constraint = site.get("PDN_GPU_CONSTRAINT" if gpu else "PDN_CPU_CONSTRAINT")
        self.cores_per_node = site.get("PDN_CORES_PER_NODE")
        self.mem_gb = site.get("PDN_MEM_PER_NODE_GB")
        self.max_walltime_h = site.get("PDN_MAX_WALLTIME_H")
        self._run = run

    def command(self, script, args, *, name, nodes, walltime_h, log, after=None, env=None, cores=None):
        """Return the ``oarsub`` command line of a job (see :meth:`submit`)."""
        if self.max_walltime_h is not None and walltime_h > self.max_walltime_h:
            raise ValueError(f"job {name}: {walltime_h} h is beyond the longest walltime, {self.max_walltime_h} h")
        job_env = {"PDN_WALLTIME_H": f"{float(walltime_h):g}", **(env or {})}
        if self.gpu:
            res = f"/nodes={int(nodes)}/gpu={GPUS_PER_JOB}"
        elif cores is not None:
            if not 0 < int(cores) <= self.cores_per_node:
                raise ValueError(f"job {name}: {cores} cores on a node of {self.cores_per_node}")
            job_env.setdefault("PDN_CORES_PER_NODE", str(int(cores)))
            job_env.setdefault("PDN_MEM_PER_NODE_GB", f"{self.mem_gb * int(cores) / self.cores_per_node:.1f}")
            res = f"/nodes={int(nodes)}/core={int(cores)}"
        else:
            res = f"/nodes={int(nodes)}"
        body = " ".join(["env", *(f"{k}={shlex.quote(str(v))}" for k, v in job_env.items()), "bash",
                         shlex.quote(str(script)), *map(shlex.quote, map(str, args))])
        cmd = ["oarsub", "--project", self.project, "--name", name, "-l", f"{res},walltime={walltime(walltime_h)}",
               "--checkpoint", str(CHECKPOINT_S), "--stdout", f"{log}.%jobid%.out", "--stderr", f"{log}.%jobid%.err"]
        if self.constraint:
            cmd += ["-p", self.constraint]
        if after is not None:
            cmd += ["-a", str(after)]
        return cmd + [body]

    def submit(self, script, args, *, name, nodes, walltime_h, log, after=None, env=None, cores=None):
        """Submit `script` with `args` as job `name`; return the Job, waiting.

        `log` is the stem of the job's output, ``<log>.<job id>.out`` and ``.err``; `after` the id of the job
        this one starts after; `env` variables set for the script; `cores`, the cores of each of the `nodes`
        nodes instead of whole nodes.
        """
        cmd = self.command(script, args, name=name, nodes=nodes, walltime_h=walltime_h, log=log, after=after,
                           env=env, cores=cores)
        out = self._run(cmd, capture_output=True, text=True)
        m = re.search(r"^OAR_JOB_ID=(\d+)", out.stdout or "", re.M)
        if out.returncode != 0 or m is None:
            raise RuntimeError(f"oarsub refused job {name} (exit {out.returncode}): "
                               f"{(out.stderr or out.stdout or '').strip()[-500:]}")
        return Job(id=m.group(1), name=name, state="waiting")

    def jobs(self, name=None):
        """Return this account's jobs that OAR still lists, only those named `name` if given, oldest first."""
        import json

        out = self._run(["oarstat", "-u", "-J"], capture_output=True, text=True)
        if out.returncode != 0:
            raise RuntimeError(f"oarstat failed (exit {out.returncode}): {(out.stderr or '').strip()[-500:]}")
        found = json.loads(out.stdout or "{}") or {}
        jobs = [Job(id=str(v["id"]), name=v.get("name") or "", state=STATES.get(v.get("state"), "waiting"),
                    exit_status=v.get("exit_code")) for v in found.values()]
        return sorted((j for j in jobs if name is None or j.name == name), key=lambda j: int(j.id))
