"""The nbody stage: GADGET-4 in parts, each output analysed in order between the parts, then deleted.

GADGET-4 writes `chunk` outputs, then a ``stop`` file in its ``OutputDir`` makes it write its restart files
and end.
Its outputs are then analysed one at a time, in order (:meth:`Nbody.analyse_output`):

1. Rockstar on that snapshot alone, linked to the one before (:func:`~prod_dmo_nbody.config.rockstar.snapshot_cfg`);
2. the products (:func:`prod_dmo_nbody.analysis.output.products`), written to ``products/out_<NNN>.h5``,
   which the store refuses to write unless every group follows its schema;
3. only then the snapshot files, the binary haloes of the output before, and (for a run that keeps no
   catalogue) the catalogues are deleted; a run that keeps its catalogues gzips ``out_<k-1>.list``, final once
   Rockstar has linked output k, into ``catalogues/``.

GADGET-4 then continues from its restart files.
An output that fails keeps its snapshot, is recorded ``failed`` in the ledger and stops the stage: Rockstar
links each output to the one before, and GADGET-4 waits rather than fill the disk.
With a deadline (the end of the job), each part's ``TimeLimitCPU`` makes GADGET-4 stop early enough for the
analysis of its outputs at the pace of the last ones, and no part starts with less than ``min_part_s`` left;
the stage then ends ``stopped`` and the next job continues.

The first part runs with the early ``MaxSizeTimestep`` and the shorter output list until output 1 (z = 5),
where nothing is analysed; the parts after it take the run's own step.
A snapshot that GADGET-4 writes again after a resume (its restart files are older than its last output) is
deleted unread.
Ported from the feasibility study (``wp1feas/onthefly.py``, ``run_chunks``), with the ledger in place of
``onthefly.json``, multi-file snapshots on the node-local disk (D12) and the light-cone shells.
"""

import gzip
import hashlib
import shutil
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from prod_dmo_nbody import codes as codes_mod
from prod_dmo_nbody import timing
from prod_dmo_nbody.analysis import halotable, output, profiles
from prod_dmo_nbody.config import gadget, rockstar
from prod_dmo_nbody.io import rockstar as rockstar_io
from prod_dmo_nbody.io import snapshots, store
from prod_dmo_nbody.io.atomic import write_text
from prod_dmo_nbody.ledger import output_item
from prod_dmo_nbody.stages import setup as setup_stage

STAGE = "nbody"
CHUNK = 10
"""Outputs per part of GADGET-4."""
NO_DEADLINE_LIMIT_S = 2_592_000
"""``TimeLimitCPU`` of a run without a deadline (30 days)."""
TIME_LIMIT_FRACTION = 0.85
"""GADGET-4 stops at this fraction of ``TimeLimitCPU`` (``run.cc``), so the limit set is the time left / 0.85."""


@dataclass(frozen=True)
class Pace:
    """The times of the stage, in seconds; the tests shorten them."""

    reserve_s: float = 2700.0      # kept at the end of a job for the analysis of the last part, at least
    min_part_s: float = 600.0      # shortest part of GADGET-4 worth starting
    post_margin_s: float = 600.0   # margin before the deadline when deciding to analyse one more output
    poll_s: float = 10.0           # period of the reads of GADGET-4's log
    poll_early_s: float = 0.2      # the same in the early part, which must stop at output 1


def sha256(path):
    """Return the sha256 of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


class Nbody:
    """The nbody stage of one run.

    Parameters
    ----------
    ctx : prod_dmo_nbody.stages.context.Context
        The run.
    codes : prod_dmo_nbody.codes.Codes
        The GADGET-4 and Rockstar commands.
    chunk : int
        Outputs per part.
    deadline : float, optional
        End of the job, in Unix time; None runs to the end.
    pace : Pace
        Reserves and polling periods.
    """

    def __init__(self, ctx, codes, chunk=CHUNK, deadline=None, pace=Pace()):
        self.ctx, self.codes, self.chunk, self.deadline, self.pace = ctx, codes, int(chunk), deadline, pace
        lay = ctx.layout
        self.work = lay.output
        self.param = self.work / "param.txt"
        self.logs = lay.logs

    # --- files -------------------------------------------------------------------------------------------
    def snapdir(self, k):
        """Return the directory of snapshot `k` under GADGET-4's ``OutputDir``."""
        return snapshots.snapshot_dir(self.work, k)

    def prepare(self):
        """Create the directories, the working parameter file and the ``snapdir_NNN`` links to the scratch disk.

        The parameter file is copied from ``config/`` until GADGET-4 has written restart files; from then on the
        stage edits only the parameters GADGET-4 accepts changed on a restart.
        Each ``snapdir_NNN`` of an output not done yet is a link to ``$PDN_SCRATCH/<run>/snapdir_NNN``
        (GADGET-4's rank 0 creates the directory and ignores that it exists).
        """
        lay = self.ctx.layout
        for d in (self.work, lay.rockstar, lay.products, lay.logs):
            d.mkdir(parents=True, exist_ok=True)
        if not (self.work / "restartfiles").exists():
            write_text(self.param, (lay.config / "param.txt").read_text())
        if lay.scratch.resolve() == self.work.resolve():
            return
        done = set(self.ctx.ledger.outputs(self.ctx.id, "done"))
        for k in range(self.ctx.n_outputs):
            link = self.snapdir(k)
            if k in done or link.is_symlink() or link.exists():
                continue
            target = lay.scratch / link.name
            target.mkdir(parents=True, exist_ok=True)
            link.symlink_to(target)

    def gadget_logs(self):
        """Return the logs of the parts of GADGET-4, oldest first."""
        return sorted(self.logs.glob("gadget.p[0-9][0-9][0-9].log"))

    def completed(self, current_only=False):
        """Return the snapshots whose writing finished, in every part's log or in the last one only."""
        logs = self.gadget_logs()
        return codes_mod.completed(logs[-1:] if current_only else logs)

    def on_disk(self):
        """Return the snapshots that have files on disk."""
        out = set()
        for d in self.work.glob("snapdir_[0-9][0-9][0-9]"):
            if any(d.glob("snapshot_*.hdf5")):
                out.add(int(d.name[8:]))
        return out

    def done(self):
        """Return the outputs recorded done in the ledger."""
        return set(self.ctx.ledger.outputs(self.ctx.id, "done"))

    def pending(self):
        """Return (to analyse, written again): complete snapshots on disk not done, and those done already."""
        ready = self.completed() & self.on_disk()
        done = self.done()
        return sorted(ready - done), sorted(ready & done)

    def failed(self):
        """Return {output: error} of the outputs recorded failed."""
        return {k: r["info"].get("error", "") for k, r in self.ctx.ledger.outputs(self.ctx.id, "failed").items()}

    def delete_snapshot(self, k):
        """Delete the files of snapshot `k` (the link and its empty target stay); return the bytes freed."""
        d = self.snapdir(k)
        freed = 0
        for p in d.glob("snapshot_*.hdf5"):
            freed += p.stat().st_size
            p.unlink()
        return freed

    # --- one output --------------------------------------------------------------------------------------
    def rockstar(self, k):
        """Run Rockstar on snapshot `k` alone and return the path of its catalogue and the timing reports."""
        lay = self.ctx.layout
        names = lay.rockstar / f"snapnames_{k:03d}.txt"
        write_text(names, rockstar.snapnames(k + 1))
        cfg = lay.rockstar / "rockstar_snap.cfg"
        write_text(cfg, rockstar.snapshot_cfg((lay.config / "rockstar.cfg").read_text(), k, names))
        rep = codes_mod.run_rockstar(self.codes, cfg, lay.rockstar, self.logs / "rockstar" / f"{k:03d}")
        names.unlink()
        return rockstar_io.out_list(lay.rockstar, k), rep

    def tidy_catalogues(self, k):
        """After output `k`: delete the binary haloes of k - 1, and keep (gzipped) or delete the catalogues."""
        lay = self.ctx.layout
        for p in lay.rockstar.glob(f"halos_{rockstar.snapname(k - 1)}.*"):
            p.unlink()
        if self.ctx.keep_catalogues:
            if k >= 2:
                gzip_into(lay.rockstar / f"out_{k - 1}.list", lay.catalogues)
        else:
            for p in lay.rockstar.glob("out_*.list"):
                if int(p.name[4:-5]) <= k:
                    p.unlink()

    def initial_field(self):
        """Return output 0 for beta^NL and the halo statistics: its scale factor, matter modes and spectrum.

        None if output 0 has no product file.
        """
        path = self.ctx.layout.products / "out_000.h5"
        if not path.exists():
            return None
        attrs, groups = store.read(path)
        by = {g.path: g for g in groups}
        return {"a": attrs["a"], "index": by["spectra/modes"].data["index"].data,
                "delta": by["spectra/modes"].data["delta"].data, "k": by["spectra/mm"].data["k"].data,
                "pk": by["spectra/mm"].data["pk"].data}

    def analyse_output(self, k):
        """Analyse output `k` (Rockstar, products) and delete its snapshot; return True on success."""
        ctx, lay = self.ctx, self.ctx.layout
        item = output_item(k)
        ctx.ledger.start(ctx.id, item)
        t0 = time.time()
        info = {}
        try:
            files = snapshots.snapshot_files(self.snapdir(k))
            snapshots.check_complete(files)
            a = float(snapshots.header(files[0])["Time"])
            catalogue = None
            if k >= 1:
                for f in files:
                    snapshots.add_rockstar_header(f)
                catalogue, rep = self.rockstar(k)
                info["rockstar_wall_s"] = rep["clients"].get("wall_time_s")
            extra = {"plin": setup_stage.read_plin(ctx), "initial": self.initial_field()} if k >= 1 else {}
            groups, pinfo = output.products(files, box=ctx.box, n=ctx.n, particle_mass=ctx.particle_mass,
                                            catalogue=catalogue, omega_m=ctx.cosmo["omega_m"],
                                            table_seed=halotable.seed(ctx.id, k),
                                            profile_seed=profiles.seed(ctx.id, k), **extra)
            path = lay.products / f"out_{k:03d}.h5"
            store.write(path, output.root_attrs(ctx.id, k, a, ctx.suite_sha256, ctx.code_version()), groups)
        except Exception as err:  # the snapshot stays for the next attempt
            ctx.ledger.finish(ctx.id, item, "failed", error=f"{type(err).__name__}: {err}", wall_s=time.time() - t0)
            return False
        if k >= 1:
            self.tidy_catalogues(k)
        freed = self.delete_snapshot(k)
        ctx.ledger.finish(ctx.id, item, "done", a=a, wall_s=time.time() - t0, snapshot_bytes=freed,
                          product=str(path), product_bytes=path.stat().st_size, sha256=sha256(path),
                          **info, **pinfo)
        return True

    def output_wall_s(self, n=3):
        """Return the mean analysis time of the last `n` outputs done after the first (0 before any)."""
        recs = sorted(self.ctx.ledger.outputs(self.ctx.id, "done").items())
        walls = [r["info"]["wall_s"] for k, r in recs if k > 0][-n:]
        return float(np.mean(walls)) if walls else 0.0

    def analyse_pending(self):
        """Analyse, in order, the complete snapshots not done; return the seconds spent.

        Stops at the first output that fails and, with a deadline, before an output that would not end
        ``post_margin_s`` before it at the pace of the last outputs.
        """
        todo, again = self.pending()
        for k in again:
            self.delete_snapshot(k)
        t0 = time.time()
        for k in todo:
            if self.deadline is not None and \
                    time.time() + 1.3 * self.output_wall_s() > self.deadline - self.pace.post_margin_s:
                break
            if not self.analyse_output(k):
                break
        return time.time() - t0

    # --- the parts of GADGET-4 ---------------------------------------------------------------------------
    def set_part_params(self, early):
        """Set ``TimeLimitCPU``, ``MaxSizeTimestep`` and ``OutputListFilename`` of the next part; return False if
        the time left is too short for a part."""
        out = self.ctx.suite["outputs"]
        text = self.param.read_text()
        if self.deadline is not None:
            reserve = max(self.pace.reserve_s, 1.3 * self.chunk * self.output_wall_s() + self.pace.post_margin_s)
            left = self.deadline - time.time() - reserve
            if left < self.pace.min_part_s:
                return False
            text = gadget.set_param(text, "TimeLimitCPU", int(left / TIME_LIMIT_FRACTION))
        else:
            text = gadget.set_param(text, "TimeLimitCPU", NO_DEADLINE_LIMIT_S)
        cfg = self.ctx.layout.config
        text = gadget.set_param(text, "MaxSizeTimestep",
                                out["max_size_timestep_early"] if early else out["max_size_timestep"])
        text = gadget.set_param(text, "OutputListFilename", cfg / ("outputs_early.txt" if early else "outputs.txt"))
        write_text(self.param, text)
        return True

    def run_part(self, early):
        """Run one part of GADGET-4 and return its summary (exit status, why it stopped, outputs written)."""
        n_part = len(self.gadget_logs()) + 1
        log = self.logs / f"gadget.p{n_part:03d}.log"
        report = log.with_suffix(".time")
        stop = self.work / "stop"
        stop.unlink(missing_ok=True)
        resume = (self.work / "restartfiles").exists()
        part_chunk = 2 - len(self.completed() & {0, 1}) if early else self.chunk
        poll = min(self.pace.poll_s, self.pace.poll_early_s) if early else self.pace.poll_s
        t0 = time.time()
        stop_sent = False
        proc = codes_mod.spawn(self.codes.gadget_cmd(self.param, resume), self.work, log, report)
        while proc.poll() is None:
            time.sleep(poll)
            if not stop_sent and len(self.completed(current_only=True)) >= part_chunk:
                stop.touch()
                stop_sent = True
        rc = codes_mod.wait(proc)
        return {"part": n_part, "log": str(log), "resumed": resume, "early": early, "returncode": rc,
                "wall_s": time.time() - t0,
                "stop_sent": stop_sent, "stop": codes_mod.stop_reason(log.read_text(errors="replace")),
                "outputs": sorted(self.completed(current_only=True)), "time_v": timing.report(report)}

    def run(self):
        """Run the stage to its end or to the deadline; record it in the ledger and return the record."""
        ctx = self.ctx
        if ctx.ledger.state(ctx.id, STAGE) == "done":
            return ctx.ledger.get(ctx.id, STAGE)
        ctx.ledger.start(ctx.id, STAGE, chunk=self.chunk, deadline=self.deadline)
        self.prepare()
        n_done_start = len(self.done())
        post_s = self.analyse_pending()
        parts, state, error = [], None, None
        while not self.failed():
            if self.pending()[0]:  # outputs left by the deadline: the next job goes on
                state = "stopped"
                break
            early = not any(k >= 1 for k in self.completed())
            if not self.set_part_params(early):
                state = "stopped"
                break
            part = self.run_part(early)
            part["post_s"] = self.analyse_pending()
            post_s += part["post_s"]
            parts.append(part)
            if part["returncode"]:
                state, error = "failed", f"GADGET-4 exited with {part['returncode']} in part {part['part']}"
                break
            if part["stop"] == "ended":
                break
            if part["stop"] == "time-limit":
                state = "stopped"
                break
            if part["stop"] != "stop-file":  # GADGET-4 refuses some settings and still exits with 0
                tail = " | ".join(Path(part["log"]).read_text(errors="replace").strip().splitlines()[-4:])
                state, error = "failed", f"GADGET-4 stopped without a reason in part {part['part']}: {tail}"
                break
        if state is None and self.failed():
            state, error = "failed", f"outputs failed: {self.failed()}"
        if state == "stopped" and not parts and len(self.done()) == n_done_start:
            state = "failed"
            error = f"the job left less than {self.pace.min_part_s:.0f} s for GADGET-4 and finished no output"
        if state is None:  # GADGET-4 reached TimeMax: every output must be done
            missing = sorted(set(range(ctx.n_outputs)) - self.done())
            if missing:
                state, error = "failed", f"GADGET-4 reached TimeMax, but outputs {missing} are not done"
            else:
                state = "done"
        cpu = sum(p["time_v"].get("cpu_time_s", 0.0) for p in parts)
        info = {"parts": parts, "post_s": post_s, "gadget_cpu_s": cpu, "n_done": len(self.done())}
        if error:
            info["error"] = error
        return ctx.ledger.finish(ctx.id, STAGE, state, **info)


def gzip_into(path, directory):
    """Gzip `path` into `directory` atomically (``<name>.gz``) and delete it; return the new path or None."""
    path = Path(path)
    if not path.exists():
        return None
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    dest = directory / (path.name + ".gz")
    tmp = directory / f".{dest.name}.tmp"
    with open(path, "rb") as src, gzip.open(tmp, "wb") as dst:
        shutil.copyfileobj(src, dst)
    tmp.replace(dest)
    path.unlink()
    return dest
