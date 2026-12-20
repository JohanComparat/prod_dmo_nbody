"""Submission of the jobs of a run through the site's scheduler, with the refusals that save core-hours.

:func:`submit` queues ``jobs/run_part.sh`` for up to :data:`~prod_dmo_nbody.sched.oar.MAX_CHAIN` parts
of a run, each after the one before, as job ``pdn_<run>`` with its output in
``$PDN_DATA/logs/pdn_<run>.<job id>.{out,err}``.
It refuses:

* a run of the frozen suite (``suite/suite.yaml``) without a certificate of the code's git hash in
  ``$PDN_DATA/certificates/<hash>.json`` (and, for a run on several nodes, the certificate of a job on several
  nodes, ``<hash>.multinode.json``; for a PKDGRAV3 run, that of a job on a GPU node, ``<hash>.gpu.json``), or from a
  tree with changes; a run of another specification, such as
  the test suite of ``prod-dmo-nbody suite tests``, needs none;
* a run that already has a job waiting or running, except with ``next``, which queues one part after the
  running job.
"""

from pathlib import Path

from prod_dmo_nbody import provenance
from prod_dmo_nbody.sched.oar import MAX_CHAIN
from prod_dmo_nbody.site import run_nodes
from prod_dmo_nbody.suite import spec

LIVE = ("waiting", "running")


class SubmitError(RuntimeError):
    """A job was not submitted, and why."""


def job_name(run_id):
    """Return the name of the jobs of a run: ``pdn_<run_id>``."""
    return f"pdn_{run_id}"


def certificate(data, git_hash, multinode=False, gpu=False):
    """Return the path of the certificate of a git hash in the data directory `data` (of a job on several nodes,
    with `multinode`; on a GPU node, with `gpu`)."""
    suffix = ".multinode.json" if multinode else ".gpu.json" if gpu else ".json"
    return Path(data) / "certificates" / f"{git_hash.removesuffix('-deployed')}{suffix}"


def submit(run_id, *, site, scheduler, suite_path=spec.DEFAULT_PATH, walltime_h=None, parts=1, cores=None,
           next_part=False, extra=(), dry=False, git_hash=None):
    """Submit the jobs of a run and return them (or, with `dry`, the commands they would be).

    Parameters
    ----------
    run_id : str
        A run of the specification `suite_path`.
    site : prod_dmo_nbody.site.Site
        The resolved site: ``PDN_DATA`` and ``PDN_MAX_WALLTIME_H``.
    scheduler : prod_dmo_nbody.sched.base.Scheduler
        The scheduler; `dry` needs one with a ``command`` method (OAR).
    walltime_h : float, optional
        Walltime of each part, in hours; ``PDN_MAX_WALLTIME_H`` by default.
    parts : int
        Parts queued, each after the one before; at most MAX_CHAIN.
    cores : int, optional
        Part of one node instead of the run's nodes (the test runs).
    next_part : bool
        Queue one part after the run's running job.
    extra : sequence of str
        Further options of ``prod-dmo-nbody run``.
    git_hash : str, optional
        The code's hash; :func:`prod_dmo_nbody.provenance.git_hash` by default.
    """
    suite_path = Path(suite_path).resolve()
    run = spec.run(spec.load(suite_path), run_id)
    data = site.require("PDN_DATA")
    if suite_path == Path(spec.DEFAULT_PATH).resolve():
        git_hash = git_hash or provenance.git_hash()
        if git_hash.endswith("-dirty") or git_hash == "unknown":
            raise SubmitError(f"{run_id}: the code is at {git_hash}; a production run needs a committed, deployed hash")
        cert = certificate(data, git_hash)
        if not cert.exists():
            raise SubmitError(f"{run_id}: no certificate of {git_hash} ({cert}); certify the deployed code first")
        multi = certificate(data, git_hash, multinode=True)
        if run_nodes(site, run) > 1 and not multi.exists():
            raise SubmitError(f"{run_id} runs on {run_nodes(site, run)} nodes: no certificate of {git_hash} on several "
                              f"nodes ({multi}); run `prod-dmo-nbody certify --submit --nodes 2` first")
        gpu = certificate(data, git_hash, gpu=True)
        if run["code"] == "pkdgrav3" and not gpu.exists():
            raise SubmitError(f"{run_id} is a PKDGRAV3 run: no certificate of {git_hash} on a GPU node ({gpu}); "
                              "run `prod-dmo-nbody certify --submit` on kraken-gpu first")
    walltime_h = float(walltime_h if walltime_h is not None else site.require("PDN_MAX_WALLTIME_H"))
    if not 1 <= int(parts) <= MAX_CHAIN:
        raise SubmitError(f"{run_id}: {parts} parts; between 1 and {MAX_CHAIN} are queued at a time")
    name = job_name(run_id)
    live = [j for j in scheduler.jobs(name) if j.state in LIVE]
    after = None
    if next_part:
        running = [j for j in live if j.state == "running"]
        if not running or len(live) > 1:
            raise SubmitError(f"{run_id}: --next needs one running job and none waiting; found "
                              f"{', '.join(f'{j.id} {j.state}' for j in live) or 'none'}")
        after, parts = running[-1].id, 1
    elif live:
        raise SubmitError(f"{run_id}: job {live[-1].id} is {live[-1].state}; nothing submitted "
                          f"(--next queues a part after a running job)")
    script = provenance.ROOT / "jobs" / "run_part.sh"
    args = [run_id, "--suite", str(suite_path), *extra]
    log = data / "logs" / name
    if not dry:
        log.parent.mkdir(parents=True, exist_ok=True)
    out = []
    for i in range(int(parts)):
        kw = dict(name=name, nodes=run_nodes(site, run), walltime_h=walltime_h, log=log, after=after, cores=cores)
        if dry:
            out.append(scheduler.command(script, args, **kw))
            after = f"<part {i + 1}>"
        else:
            job = scheduler.submit(script, args, **kw)
            out.append(job)
            after = job.id
    return out
