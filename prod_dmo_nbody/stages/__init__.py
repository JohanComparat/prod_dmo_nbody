"""The stages of a run: setup, nbody (GADGET-4 or PKDGRAV3 with the analysis of every output) and finalise.

Each stage is idempotent: it returns its ledger record at once if the record says ``done``.
:func:`run_stages` runs them in order under the run's lock and stops at the first that does not end ``done``.
"""

import contextlib
import signal

from prod_dmo_nbody import codes as codes_mod
from prod_dmo_nbody.lock import RunLock

STAGES = ("setup", "nbody", "finalise")


class Terminated(SystemExit):
    """The job received SIGTERM or SIGUSR2 (OAR's walltime and checkpoint signals)."""


def _on_signal(signum, frame):
    raise Terminated(128 + signum)


def scratch_lock(ctx):
    """Return the lock of the run's directory on the scratch disk, or a null context if it lies in the run's.

    Two jobs with different ``PDN_DATA`` (a check and production) hold different run locks but, on one node,
    the same scratch directory, where each would analyse and delete the other's snapshots: the second refuses.
    """
    scratch, run = ctx.layout.scratch.resolve(), ctx.layout.run.resolve()
    if scratch == run or run in scratch.parents:
        return contextlib.nullcontext()
    return RunLock(scratch.parent / f".{ctx.id}.lock")


def run_stages(ctx, stages, codes=None, deadline=None, chunk=None, pace=None, build=True, solver=None, lock=None,
               ctrees=None, keep=()):
    """Run `stages` of a run in order, under its lock; return {stage: ledger record}.

    `codes` is the :class:`~prod_dmo_nbody.codes.Codes` of the nbody stage, or a function returning it, called
    when that stage starts: the executables are found from the ``Config.sh`` that setup writes.
    `keep` lists the outputs whose snapshots the nbody stage keeps
    (:meth:`~prod_dmo_nbody.stages.nbody.Nbody.keep_snapshot`).

    On SIGTERM or SIGUSR2 every code of the job is ended, the stage running is recorded ``stopped`` and the
    lock released before :class:`Terminated` propagates.
    """
    from prod_dmo_nbody.stages import finalise, nbody, pkdgrav, setup

    stage_class = pkdgrav.Pkdgrav if ctx.run["code"] == "pkdgrav3" else nbody.Nbody

    old = {s: signal.signal(s, _on_signal) for s in (signal.SIGTERM, signal.SIGUSR2)}
    out = {}
    current = None
    try:
        with contextlib.ExitStack() as held:
            held.enter_context(lock or RunLock(ctx.layout.run / ".lock"))
            held.enter_context(scratch_lock(ctx))
            try:
                for stage in stages:
                    current = stage
                    if stage == "setup":
                        kw = {"solver": solver} if solver else {}
                        rec = setup.run(ctx, build=build, **kw)
                    elif stage == "nbody":
                        kw = {k: v for k, v in (("chunk", chunk), ("pace", pace)) if v is not None}
                        rec = stage_class(ctx, codes() if callable(codes) else codes, deadline=deadline, keep=keep,
                                          **kw).run()
                    elif stage == "finalise":
                        rec = finalise.run(ctx, ctrees=ctrees)
                    else:
                        raise ValueError(f"unknown stage {stage!r}: one of {', '.join(STAGES)}")
                    out[stage] = rec
                    if rec["state"] != "done":
                        break
            except Terminated:
                codes_mod.terminate_all()
                if current is not None:
                    ctx.ledger.finish(ctx.id, current, "stopped", error="the job received a termination signal")
                raise
            finally:
                codes_mod.terminate_all()
    finally:
        for s, h in old.items():
            signal.signal(s, h)
    return out
