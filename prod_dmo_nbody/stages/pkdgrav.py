"""The nbody stage of a PKDGRAV3 run: PKDGRAV3 in parts on one GPU node, each output analysed as GADGET-4's are.

The stage is that of GADGET-4 (:class:`~prod_dmo_nbody.stages.nbody.Nbody`): parts of ``chunk`` outputs, the
outputs analysed in order between the parts (Rockstar, products, gates), then deleted.
What differs is the code:

- PKDGRAV3 runs in ``$PDN_RESTART/<run>`` from ``run.par``, or, once it has written a checkpoint, from
  ``restart.py``, which restores the latest checkpoint with the wall time of the part
  (:func:`~prod_dmo_nbody.config.pkdgrav.restart_script`);
- a ``STOP`` file in that directory makes it write a checkpoint (in ``chk/``) and an output at the step it
  reached, then end; ``iWallRunTime`` does the same when the time of the part is up;
- it writes output k at step ``sum(nSteps[:k])`` (``output_steps`` of ``run.json``), output 0 being the initial
  conditions it makes, as ``$PDN_SCRATCH/<run>/pkd/snap.<step:05d>`` on the node-local disk;
- before the inventory of output k, that file is rewritten in GADGET-4's layout in ``snapdir_NNN``
  (:func:`prod_dmo_nbody.io.pkdgrav.to_gadget`), a link to the scratch disk as for GADGET-4, and deleted, so that
  Rockstar and the products read it unchanged;
- the outputs it writes at a stop, at a step that is no output of the run, are deleted unread, and so are the
  checkpoints older than the last one.

A part ends ``ended`` when PKDGRAV3 exits with 0 having written the last output, ``stop-file`` or ``time-limit`` when
it says so in its log, and fails otherwise.
"""

import json
import re
import time

from prod_dmo_nbody import codes as codes_mod
from prod_dmo_nbody import timing
from prod_dmo_nbody.config import pkdgrav as pkd_config
from prod_dmo_nbody.io import pkdgrav as pkd_io
from prod_dmo_nbody.io.atomic import write_text
from prod_dmo_nbody.stages.nbody import Nbody

CHECKPOINT = re.compile(r"^snap\.(\d{5})\.chk")


class Pkdgrav(Nbody):
    """The nbody stage of one PKDGRAV3 run; the parameters are those of :class:`~prod_dmo_nbody.stages.nbody.Nbody`."""

    CODE = "PKDGRAV3"
    END = "ended"

    def __init__(self, ctx, codes, **kw):
        super().__init__(ctx, codes, **kw)
        self.param = self.work / "run.par"
        self.restart = self.work / "restart.py"
        self.raw = ctx.layout.scratch / "pkd"
        self.chk = self.work / "chk"
        self.maps = self.work / "maps"
        self._steps = None

    # --- files -------------------------------------------------------------------------------------------
    @property
    def steps(self):
        """{step: output}: the step at which PKDGRAV3 writes each output of the run."""
        if self._steps is None:
            meta = json.loads((self.ctx.layout.config / "run.json").read_text())
            self._steps = {int(s): k for k, s in enumerate(meta["output_steps"])}
        return self._steps

    def prepare(self):
        """Create the directories of :meth:`Nbody.prepare` and PKDGRAV3's own (checkpoints, maps, snapshots)."""
        super().prepare()
        for d in (self.chk, self.maps, self.raw):
            d.mkdir(parents=True, exist_ok=True)

    def write_working_params(self):
        """Copy ``run.par`` from ``config/`` to the working directory unless PKDGRAV3 has written a checkpoint."""
        if self.latest_checkpoint() is None:
            write_text(self.param, (self.ctx.layout.config / "run.par").read_text())

    def gadget_logs(self):
        """Return the logs of the parts of PKDGRAV3, oldest first."""
        return sorted(self.logs.glob("pkdgrav.p[0-9][0-9][0-9].log"))

    def checkpoints(self):
        """Return {step: [files]} of the checkpoints in ``chk/``."""
        out = {}
        if self.chk.is_dir():
            for p in self.chk.iterdir():
                m = CHECKPOINT.match(p.name)
                if m:
                    out.setdefault(int(m.group(1)), []).append(p)
        return out

    def latest_checkpoint(self):
        """Return the ``.chk`` script of the last checkpoint whose writing finished, or None."""
        finished = set(codes_mod.pkdgrav_checkpoints(self.gadget_logs()))
        steps = [s for s in self.checkpoints() if s in finished and (self.chk / f"snap.{s:05d}.chk").exists()]
        return self.chk / f"snap.{max(steps):05d}.chk" if steps else None

    def behind_restart(self):
        """Return the outputs at or before the step of the last checkpoint: a restore does not write them again."""
        last = self.latest_checkpoint()
        if last is None:
            return set()
        step = int(CHECKPOINT.match(last.name).group(1))
        return {k for s, k in self.steps.items() if s <= step}

    def tidy_checkpoints(self):
        """Delete the checkpoints older than the last one finished; return how many were deleted."""
        last = self.latest_checkpoint()
        if last is None:
            return 0
        keep = int(CHECKPOINT.match(last.name).group(1))
        old = [p for s, files in self.checkpoints().items() if s != keep for p in files]
        for p in old:
            p.unlink()
        return len(old)

    def completed(self, current_only=False):
        """Return the outputs whose writing finished, in every part's log or in the last one only."""
        logs = self.gadget_logs()
        out = set()
        for path in codes_mod.pkdgrav_written(logs[-1:] if current_only else logs):
            m = pkd_io.RAW.match(path.rsplit("/", 1)[-1])
            if m and int(m.group(1)) in self.steps:
                out.add(self.steps[int(m.group(1))])
        return out

    def raw_outputs(self):
        """Return {output: path} of PKDGRAV3's own snapshots of the run's outputs on the scratch disk."""
        return {self.steps[s]: p for s, p in pkd_io.raw_outputs(self.raw).items() if s in self.steps}

    def on_disk(self):
        """Return the outputs with a snapshot on disk, PKDGRAV3's own or converted."""
        return super().on_disk() | set(self.raw_outputs())

    def drop_strays(self):
        """Delete PKDGRAV3's snapshots at steps that are no output of the run (written at a stop); return them."""
        stray = [p for s, p in pkd_io.raw_outputs(self.raw).items() if s not in self.steps]
        for p in stray:
            p.unlink()
        return stray

    def convert(self, k):
        """Rewrite PKDGRAV3's snapshot of output `k` in GADGET-4's layout and delete it; return the files."""
        src = self.raw_outputs().get(k)
        if src is None:
            return []
        d = self.snapdir(k)
        for p in d.glob("snapshot_*.hdf5"):  # a conversion cut short
            p.unlink()
        ctx = self.ctx
        _, files = pkd_io.to_gadget(src, d, k, ctx.box, ctx.particle_mass, ctx.resources.n_files,
                                    ctx.cosmo["omega_m"], ctx.cosmo["h"])
        src.unlink()
        return files

    def inventory(self, k):
        """Convert output `k` if PKDGRAV3's snapshot of it is on disk, then check it (:meth:`Nbody.inventory`).

        The conversion is timed as step ``convert`` of the output's ``steps_s``, within its step ``inventory``.
        """
        with timing.phase(self.step_clock, "convert"):
            self.convert(k)
        return super().inventory(k)

    def delete_snapshot(self, k):
        """Delete the files of output `k`, converted and PKDGRAV3's own; return the bytes freed."""
        freed = 0
        raw = self.raw_outputs().get(k)
        if raw is not None:
            freed += raw.stat().st_size
            raw.unlink()
        return freed + super().delete_snapshot(k)

    def analyse_pending(self):
        """Delete the stray snapshots and the old checkpoints, then analyse as :meth:`Nbody.analyse_pending`."""
        self.drop_strays()
        self.tidy_checkpoints()
        return super().analyse_pending()

    # --- the parts of PKDGRAV3 ---------------------------------------------------------------------------
    def wall_minutes(self):
        """Return ``iWallRunTime`` of the next part (0 without a deadline), or None if the time left is too short."""
        if self.deadline is None:
            return 0
        reserve = max(self.pace.reserve_s, 1.3 * self.chunk * self.output_wall_s() + self.pace.post_margin_s)
        left = self.deadline - time.time() - reserve
        if left < self.pace.min_part_s:
            return None
        return max(1, int(left // 60))

    def set_part_params(self, early):
        """Set the wall time of the next part in ``run.par`` or in ``restart.py``; return False if the time left is
        too short for a part.  `early` changes nothing: PKDGRAV3 has no early step."""
        minutes = self.wall_minutes()
        if minutes is None:
            return False
        chk = self.latest_checkpoint()
        if chk is None:
            write_text(self.param, pkd_config.set_param(self.param.read_text(), "iWallRunTime", minutes))
        else:
            write_text(self.restart, pkd_config.restart_script(chk, minutes))
        return True

    def run_part(self, early):
        """Run one part of PKDGRAV3 and return its summary (exit status, why it stopped, outputs written)."""
        n_part = len(self.gadget_logs()) + 1
        log = self.logs / f"pkdgrav.p{n_part:03d}.log"
        report = log.with_suffix(".time")
        stop = self.work / "STOP"
        stop.unlink(missing_ok=True)
        resume = self.latest_checkpoint() is not None
        t0 = time.time()
        stop_sent = False
        proc = codes_mod.spawn(self.codes.pkdgrav_cmd(self.restart if resume else self.param), self.work, log, report)
        while proc.poll() is None:
            time.sleep(self.pace.poll_s)
            if not stop_sent and len(self.completed(current_only=True)) >= self.chunk:
                stop.touch()
                stop_sent = True
        rc = codes_mod.wait(proc)
        stop.unlink(missing_ok=True)  # not read if PKDGRAV3 ended before its next step
        text = log.read_text(errors="replace")
        why = codes_mod.pkdgrav_stop_reason(text)
        if why is None and rc == 0 and self.ctx.n_outputs - 1 in self.completed():
            why = "ended"
        return {"part": n_part, "log": str(log), "resumed": resume, "early": early, "returncode": rc,
                "wall_s": time.time() - t0, "stop_sent": stop_sent, "stop": why,
                "outputs": sorted(self.completed(current_only=True)), "time_v": timing.report(report)}
