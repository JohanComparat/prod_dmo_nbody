"""The nbody stage: GADGET-4 in parts, each output analysed in order between the parts, then deleted.

GADGET-4 writes `chunk` outputs, then a ``stop`` file in its ``OutputDir`` makes it write its restart files
and end.
Its outputs are then analysed one at a time, in order (:meth:`Nbody.analyse_output`):

1. Rockstar on that snapshot alone, linked to the one before (:func:`~prod_dmo_nbody.config.rockstar.snapshot_cfg`);
2. the products (:func:`prod_dmo_nbody.analysis.output.products`), written to ``products/out_<NNN>.h5``,
   which the store refuses to write unless every group follows its schema; the accretion groups take
   ``out_<k-1>.list``, which Rockstar has written again with the descendants, and the state of the main branches
   of output k - 1 (:mod:`prod_dmo_nbody.analysis.accretion`);
3. only then the snapshot files, the binary haloes and the state of the output before, and (for a run that keeps no
   catalogue) the catalogues are deleted; a run that keeps its catalogues gzips ``out_<k-1>.list``, final once
   Rockstar has linked output k, into ``catalogues/``.

GADGET-4 then continues from its restart files.
The outputs in ``keep`` are copied to ``runs/<id>/snapshots/snapdir_NNN`` before their deletion: output 0 of a
run that a twin starts from (:func:`~prod_dmo_nbody.config.run.kept_outputs`, D36), and those asked for by a check.
Before the snapshot is deleted, every output after the first passes the physics gates of
:mod:`prod_dmo_nbody.gates` (the growth of the largest scales, the mass function); an output that fails one is
recorded ``failed-gate``, keeps its snapshot and ends the stage ``failed-gate``, which no later job clears.
Before GADGET-4 runs, the disk gate checks that the scratch disk holds the snapshots of a part.
An output that fails keeps its snapshot, is recorded ``failed`` in the ledger and stops the stage: Rockstar
links each output to the one before, and GADGET-4 waits rather than fill the disk.
With a deadline (the end of the job), each part's ``TimeLimitCPU`` makes GADGET-4 stop early enough for the
analysis of its outputs at the pace of the last ones, and no part starts with less than ``min_part_s`` left;
the stage then ends ``stopped`` and the next job continues.

The first part runs with the early ``MaxSizeTimestep`` and the shorter output list until output 1 (z = 5),
where nothing is analysed; the parts after it take the run's own step.
A snapshot that GADGET-4 writes again after a resume (its restart files are older than its last output) is
deleted unread.
On several nodes (``codes.nodes``, a :class:`~prod_dmo_nbody.nodes.Launcher`), each snapshot file lies on the
disk of the node that wrote it, so what touches the files runs on every node: the scratch directories are
created and the files listed, given Rockstar's header and deleted by :mod:`prod_dmo_nbody.nodeops`, Rockstar's
clients start on every node with the server on this one, and the products are computed by
:mod:`prod_dmo_nbody.stages.analyse`, each rank reading the files of its own node.
Ported from the feasibility study (``wp1feas/onthefly.py``, ``run_chunks``), with the ledger in place of
``onthefly.json``, multi-file snapshots on the node-local disk (D12) and the light-cone shells.
"""

import gzip
import hashlib
import json
import os
import shutil
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from prod_dmo_nbody import codes as codes_mod
from prod_dmo_nbody import gates, nodeops, parallel, timing
from prod_dmo_nbody import nodes as nodes_mod
from prod_dmo_nbody.analysis import accretion, halotable, output, profiles
from prod_dmo_nbody.config import gadget, rockstar
from prod_dmo_nbody.config import pkdgrav as pkd_config
from prod_dmo_nbody.config import run as run_config
from prod_dmo_nbody.io import rockstar as rockstar_io
from prod_dmo_nbody.io import snapshots, store
from prod_dmo_nbody.io.atomic import atomic_path, write_json, write_text
from prod_dmo_nbody.ledger import output_item
from prod_dmo_nbody.stages import setup as setup_stage
from prod_dmo_nbody.stages.analyse import accretion_task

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
    silent_s: float = 3600.0       # a part whose log stays unchanged this long is stopped as hung (R20)
    io_wait_s: tuple = (300.0, 900.0)  # waits before each new try of a failed output or I/O-failed part (R22)


def sha256(path):
    """Return the sha256 of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def initial_field(ctx):
    """Return output 0 of a run for beta^NL and the halo statistics: its scale factor, matter modes and power spectrum.

    None if output 0 has no product file.
    """
    path = ctx.layout.products / "out_000.h5"
    if not path.exists():
        return None
    attrs, groups = store.read(path)
    by = {g.path: g for g in groups}
    return {"a": attrs["a"], "index": by["spectra/modes"].data["index"].data,
            "delta": by["spectra/modes"].data["delta"].data, "k": by["spectra/mm"].data["k"].data,
            "pk": by["spectra/mm"].data["pk"].data}


ANALYSIS_RANKS_ONE_NODE = 16
"""Ranks of the analysis of an output with haloes in a run on one node, started by ``PDN_MPIRUN``; the variable
``PDN_ANALYSIS_RANKS`` overrides it (1: in the job's own process, as the tests of the stages do)."""


def analysis_ranks():
    """Return the ranks of the analysis of an output on one node (:data:`ANALYSIS_RANKS_ONE_NODE`)."""
    return int(os.environ.get("PDN_ANALYSIS_RANKS", ANALYSIS_RANKS_ONE_NODE))
OOM_EXIT = 137
"""Exit code of ``mpirun`` when the kernel kills a rank for memory (SIGKILL, 128 + 9): the analysis of the output is
run again at once with half the ranks, its snapshot still on the node (c04, c06, c07, c21, c26 L0480_N0752 lost
theirs to three tries at 16 ranks, 2026-12-04 and 5)."""
ANALYSIS_RANKS_PER_NODE = 16
"""Ranks of the analysis on each node of a run on several nodes, each with cores / ranks threads: the halo meshes
are spread over them (a 752^3 mesh takes 0.19 s per mesh on a Kraken node so, 0.76 s on one rank of 192 threads,
``tools/bench_mesh.py``, OAR 1724181).  ``PDN_ANALYSIS_RANKS_PER_NODE`` overrides it: every rank holds every fold
of the matter meshes, 69 GB at 1024^3 with four folds (the reference boxes) against 14 GB at 752^3 with two, so
16 ranks would need more than the 672 GB of a node there."""


def _rounded(seconds):
    """Return {step: seconds} rounded to the millisecond, for a record."""
    return {k: round(v, 3) for k, v in seconds.items()}


def analysis_ranks_per_node():
    """Return the ranks of the analysis on each node of a run on several nodes (:data:`ANALYSIS_RANKS_PER_NODE`)."""
    return int(os.environ.get("PDN_ANALYSIS_RANKS_PER_NODE", ANALYSIS_RANKS_PER_NODE))


def previous_ranks(ledger, run, k, used, killed):
    """Return the ranks the last output done before `k` ended with, or None if no record says.

    The memory of the analysis grows with the haloes of the run, so an output starts at the ranks its predecessor
    ended with: `used` is the key of the ranks of its last try, `killed` that of the ranks killed for memory before
    it (records written before `used`, 2026-12-17, give half the last of them).
    Without this, every output of ``c00_L2713_N1875`` from 66 on was killed at 4 and at 2 ranks per node before it
    ran at 1: about 5 700 of the 8 730 s of output 67 (OAR 1965028).
    """
    for j in range(int(k) - 1, -1, -1):
        rec = ledger.get(run, output_item(j))
        if rec is None or rec["state"] != "done":
            continue
        info = rec.get("info", {})
        if used in info:
            return int(info[used])
        if info.get(killed):
            return max(1, int(info[killed][-1]) // 2)
        return None
    return None


def start_ranks(default, previous):
    """Return the ranks to start an analysis with: `default`, or fewer if the previous output ended with fewer."""
    return default if previous is None else max(1, min(default, previous))


class Nbody:
    """The nbody stage of one run (GADGET-4; :class:`prod_dmo_nbody.stages.pkdgrav.Pkdgrav` for PKDGRAV3).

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

    CODE = "GADGET-4"
    """The name of the N-body code in the messages of the ledger."""
    END = "reached TimeMax"
    """What the code did when it ended without a stop file or a time limit."""

    def __init__(self, ctx, codes, chunk=CHUNK, deadline=None, pace=Pace(), keep=()):
        self.ctx, self.codes, self.chunk, self.deadline, self.pace = ctx, codes, int(chunk), deadline, pace
        self.keep = {int(k) for k in keep} | run_config.kept_outputs(ctx.suite, ctx.id)
        self.nodes = codes.nodes if codes is not None else None
        lay = ctx.layout
        self.work = lay.output
        self.param = self.work / "param.txt"
        self.logs = lay.logs
        self.step_clock = None
        """The :class:`~prod_dmo_nbody.timing.PhaseClock` of the output being analysed (``steps_s``)."""

    # --- files -------------------------------------------------------------------------------------------
    def snapdir(self, k):
        """Return the directory of snapshot `k` under GADGET-4's ``OutputDir``."""
        return snapshots.snapshot_dir(self.work, k)

    def prepare(self):
        """Create the directories, the working parameter file and the ``snapdir_NNN`` links to the scratch disk.

        The parameter file is copied from ``config/`` until GADGET-4 has written restart files; from then on the
        stage edits only the parameters GADGET-4 accepts changed on a restart.
        Each ``snapdir_NNN`` is a link to ``$PDN_SCRATCH/<run>/snapdir_NNN``, that of an output done as well: a run
        started again from its initial conditions writes those snapshots again (c00, c04 L1334_N0315, 2026-12-04)
        (GADGET-4's rank 0 creates the directory and ignores that it exists); the targets are created on every
        call, and a link to another scratch directory is replaced, since a part may start on another node.
        """
        lay = self.ctx.layout
        for d in (self.work, lay.rockstar, lay.products, lay.logs):
            d.mkdir(parents=True, exist_ok=True)
        self.write_working_params()
        if lay.scratch.resolve() == self.work.resolve():
            return
        todo = list(range(self.ctx.n_outputs))
        for k in todo:
            link = self.snapdir(k)
            target = lay.scratch / link.name
            # the target is made on every start: a part of the run on another node finds the links of the
            # previous part, whose targets are on that node's disk
            target.mkdir(parents=True, exist_ok=True)
            if link.is_symlink():
                if link.readlink() == target:
                    continue
                link.unlink()
            elif link.exists():
                continue
            link.symlink_to(target)
        if self.nodes is not None and todo:  # the targets of the links, on the disk of every node
            self.on_nodes("prod_dmo_nbody.nodeops", ["mkdir", *(f"{self.ctx.id}/snapdir_{k:03d}" for k in todo)],
                          "mkdir")

    def write_working_params(self):
        """Copy the parameter file from ``config/`` to ``OutputDir`` unless GADGET-4 has written restart files."""
        if not (self.work / "restartfiles").exists():
            write_text(self.param, (self.ctx.layout.config / "param.txt").read_text())

    def on_nodes(self, module, args, name, per_node=1):
        """Run the module `module` of this package with `args` on `per_node` ranks of every node of the job."""
        cmd = self.nodes.command([sys.executable, "-m", "mpi4py", "-m", module, *map(str, args)], per_node)
        codes_mod.run_checked(cmd, self.work, self.logs / "nodes" / f"{name}.log", f"{module} {args[0]}")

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

    def failed(self, state="failed"):
        """Return {output: error} of the outputs recorded `state` (failed, or failed-gate)."""
        return {k: r["info"].get("error", "") for k, r in self.ctx.ledger.outputs(self.ctx.id, state).items()}

    def physics_gates(self, k, path):
        """Return the verdicts of the physics gates on the product file `path` of output `k`."""
        attrs, groups = store.read(path)
        attrs0, groups0 = store.read(self.ctx.layout.products / "out_000.h5")
        ctx = self.ctx
        f_nu = pkd_config.omega_nu(ctx.run.get("m_nu_eV", 0.0), ctx.cosmo["h"]) / ctx.cosmo["omega_m"]
        return gates.physics(groups, groups0, attrs["a"], attrs0["a"], ctx.cosmo, setup_stage.read_plin(ctx), f_nu,
                             hmf_cosmo=self.gate_cosmology())

    def gate_cosmology(self):
        """Return the cosmology the mass-function gate compares with: that of the run, or with massive neutrinos
        the cb field's (Omega_cb, and sigma_8 times :func:`~prod_dmo_nbody.config.pkdgrav.sigma8_cb_ratio` of the
        run's CLASS table over the 0 eV one, as the runs share A_s)."""
        ctx = self.ctx
        m_nu = float(ctx.run.get("m_nu_eV", 0.0))
        if m_nu <= 0:
            return ctx.cosmo
        if getattr(self, "_gate_cosmo", None) is None:
            c = ctx.cosmo
            ratio = pkd_config.sigma8_cb_ratio(pkd_config.class_table_path(ctx.layout.linear, m_nu),
                                               pkd_config.class_table_path(ctx.layout.linear, 0.0), c["h"], c["n_s"])
            self._gate_cosmo = {**c, "sigma8": c["sigma8"] * ratio,
                                "omega_m": pkd_config.omega_cb_at_fixed_omega_m(c["omega_m"], m_nu, c["h"])}
        return self._gate_cosmo

    def keep_snapshot(self, k):
        """Copy the files of snapshot `k`, each atomically, to ``runs/<id>/snapshots/snapdir_NNN``; return them.

        Raise RuntimeError on several nodes, where the files lie on the disks of the nodes.
        """
        if self.nodes is not None:
            raise RuntimeError(f"output {k} of {self.ctx.id} is to be kept, and its files lie on several nodes")
        dest = self.ctx.layout.snapshots / f"snapdir_{k:03d}"
        out = []
        for p in sorted(self.snapdir(k).glob("snapshot_*.hdf5")):
            with atomic_path(dest / p.name) as tmp:
                shutil.copyfile(p, tmp)
            out.append(dest / p.name)
        return out

    def delete_snapshot(self, k):
        """Delete the files of snapshot `k` (the link and its empty target stay); return the bytes freed."""
        if self.nodes is not None:
            out = self.work / f"deleted_{k:03d}.json"
            self.on_nodes("prod_dmo_nbody.nodeops", ["delete", f"{self.ctx.id}/snapdir_{k:03d}", "--out", out],
                          f"delete_{k:03d}")
            freed = json.loads(out.read_text())["bytes"]
            out.unlink()
            return freed
        d = self.snapdir(k)
        freed = 0
        for p in d.glob("snapshot_*.hdf5"):
            freed += p.stat().st_size
            p.unlink()
        return freed

    # --- one output --------------------------------------------------------------------------------------
    def rockstar(self, k):
        """Run Rockstar on snapshot `k` alone and return the path of its catalogue and the timing reports.

        Snapshot `k` is linked to the binary haloes of k - 1.  When they are gone or one of them is shorter than its
        header while k - 1 is done (destroyed on /bettik, or deleted by an analysis of k that left no record), `k`
        is run as the first snapshot of the run: its haloes have no progenitors in k - 1 and the report says
        ``linked`` False.
        """
        lay = self.ctx.layout
        names = lay.rockstar / f"snapnames_{k:03d}.txt"
        write_text(names, rockstar.snapnames(k + 1))
        cfg = lay.rockstar / "rockstar_snap.cfg"
        prev = list(lay.rockstar.glob(f"halos_{rockstar.snapname(k - 1)}.*"))
        # a file shorter than Rockstar's header of 256 bytes is as good as gone (c00, c08, c17 L1334_N0315)
        linked = k <= 1 or (k - 1) not in self.done() or (prev and all(p.stat().st_size >= 256 for p in prev))
        text = rockstar.snapshot_cfg((lay.config / "rockstar.cfg").read_text(), k, names, first=1 if linked else k)
        if self.nodes is not None:  # the server listens on this node
            text = text.replace(run_config.HEAD_NODE, self.nodes.head_address())
        write_text(cfg, text)
        rep = codes_mod.run_rockstar(self.codes, cfg, lay.rockstar, self.logs / "rockstar" / f"{k:03d}")
        names.unlink()
        rep["linked"] = linked
        return rockstar_io.out_list(lay.rockstar, k), rep

    def previous_catalogue(self, k, linked=True):
        """Return ``out_<k-1>.list`` with the descendants Rockstar wrote when it linked output `k`, or None."""
        path = self.ctx.layout.rockstar / f"out_{k - 1}.list"
        return path if linked and k >= 2 and path.exists() else None

    def tidy_catalogues(self, k):
        """After output `k`: delete the binary haloes and the state of the main branches of the outputs before, and
        keep (gzipped) or delete the catalogues."""
        lay = self.ctx.layout
        for p in lay.rockstar.glob(f"halos_{rockstar.snapname(k - 1)}.*"):
            p.unlink()
        for p in lay.rockstar.glob("mainbranch_[0-9][0-9][0-9].h5"):
            if p != accretion.state_path(lay.rockstar, k):
                p.unlink()
        if self.ctx.keep_catalogues:
            if k >= 2:
                gzip_into(lay.rockstar / f"out_{k - 1}.list", lay.catalogues)
        else:
            for p in lay.rockstar.glob("out_*.list"):
                if int(p.name[4:-5]) <= k:
                    p.unlink()

    def initial_field(self):
        """Return output 0 for beta^NL and the halo statistics (:func:`initial_field`)."""
        return initial_field(self.ctx)

    def inventory(self, k):
        """Check that snapshot `k` is complete and give its files Rockstar's header; return its scale factor.

        On several nodes, the inventory of every node's files is written to ``inventory_<NNN>.json`` in
        ``OutputDir`` for :mod:`~prod_dmo_nbody.stages.analyse`.
        Raise RuntimeError if the snapshot has another number of files than the run's configuration (as when
        GADGET-4 lowers ``NumFilesPerSnapshot`` to its compute ranks), or if a file lies on another node than the
        one whose Rockstar reader reads it.
        """
        want = self.ctx.resources.n_files
        if self.nodes is None:
            files = snapshots.snapshot_files(self.snapdir(k))
            snapshots.check_complete(files)
            if len(files) != want:
                raise RuntimeError(f"snapshot {k} has {len(files)} files and the configuration {want}")
            if k >= 1:
                for f in files:
                    snapshots.add_rockstar_header(f)
            return float(snapshots.header(files[0])["Time"])
        out = self.work / f"inventory_{k:03d}.json"
        args = ["inventory", f"{self.ctx.id}/snapdir_{k:03d}", "--out", out]
        if self.nodes.hostfile is not None:
            args += ["--hostfile", self.nodes.hostfile]
        self.on_nodes("prod_dmo_nbody.nodeops", args, f"inventory_{k:03d}")
        inv = json.loads(out.read_text())
        if inv["n_files"] != want:
            raise RuntimeError(f"snapshot {k} has {inv['n_files']} files and the configuration {want}: "
                               "Rockstar would read files that do not exist")
        n_nodes = len(self.nodes.nodes)
        away = sorted(int(name.split(".")[-2]) for name, f in inv["files"].items()
                      if f["node"] != nodes_mod.reader_node(int(name.split(".")[-2]), want, n_nodes))
        if away:
            raise RuntimeError(f"files {away} of snapshot {k} lie on another node than their Rockstar reader")
        return inv["a"]

    def products(self, k, a, catalogue, previous=None):
        """Compute and write the products of output `k`; return (path, info).

        `previous` is :meth:`previous_catalogue` of `k`, for the accretion groups.
        """
        ctx, lay = self.ctx, self.ctx.layout
        if self.nodes is not None:
            info_path = self.work / f"products_{k:03d}.json"
            inv = self.work / f"inventory_{k:03d}.json"
            args = [ctx.id, k, "--suite", ctx.suite_path.resolve(), "--inventory", inv, "--info", info_path,
                    *(["--catalogue", catalogue] if catalogue is not None else []),
                    *(["--previous", previous] if previous is not None else [])]
            per_node = start_ranks(analysis_ranks_per_node(),
                                   previous_ranks(ctx.ledger, ctx.id, k, "ranks_per_node", "ranks_killed_per_node"))
            killed = []
            while True:
                try:
                    self.on_nodes("prod_dmo_nbody.stages.analyse", args, f"products_{k:03d}", per_node=per_node)
                    break
                except RuntimeError as err:
                    if getattr(err, "returncode", None) != OOM_EXIT or per_node == 1:
                        raise
                    killed.append(per_node)  # out of memory: the snapshot files are still on the nodes
                    per_node //= 2
            out = json.loads(info_path.read_text())
            info_path.unlink()
            inv.unlink()
            out["info"]["ranks_per_node"] = per_node
            if killed:
                out["info"]["ranks_killed_per_node"] = killed
            return Path(out["product"]), out["info"]
        if catalogue is not None and analysis_ranks() > 1:
            return self.products_mpi(k, catalogue, previous)
        files = snapshots.snapshot_files(self.snapdir(k))
        clock = timing.PhaseClock()
        with clock("inputs"):
            extra = {"plin": setup_stage.read_plin(ctx), "initial": self.initial_field()} if k >= 1 else {}
        groups, pinfo = output.products(files, box=ctx.box, n=ctx.n, particle_mass=ctx.particle_mass,
                                        catalogue=catalogue, omega_m=ctx.cosmo["omega_m"],
                                        table_seed=halotable.seed(ctx.id, k),
                                        profile_seed=profiles.seed(ctx.id, k), workers=parallel.cores(),
                                        accretion=accretion_task(ctx, k, catalogue, previous), clock=clock,
                                        **extra)
        path = lay.products / f"out_{k:03d}.h5"
        with clock("write"):
            store.write(path, output.root_attrs(ctx.id, k, a, ctx.suite_sha256, ctx.code_version()), groups)
        pinfo.update(clock.as_info())
        return path, pinfo

    def products_mpi(self, k, catalogue, previous=None):
        """Compute the products of output `k` of a run on one node with :func:`analysis_ranks` ranks."""
        ctx = self.ctx
        inv_path, info_path = self.work / f"inventory_{k:03d}.json", self.work / f"products_{k:03d}.json"
        write_json(inv_path, nodeops.inventory(self.snapdir(k)))
        ranks = start_ranks(analysis_ranks(), previous_ranks(ctx.ledger, ctx.id, k, "analysis_ranks", "ranks_killed"))
        killed = []
        while True:
            cmd = [str(ctx.site.require("PDN_MPIRUN")), "-np", str(ranks), "--oversubscribe",
                   "--bind-to", "none", sys.executable, "-m", "mpi4py", "-m", "prod_dmo_nbody.stages.analyse",
                   ctx.id, str(k), "--suite", str(ctx.suite_path.resolve()), "--inventory", str(inv_path), "--info",
                   str(info_path), "--catalogue", str(catalogue), "--local-dir", str(self.snapdir(k)),
                   *(["--previous", str(previous)] if previous is not None else [])]
            try:
                codes_mod.run_checked(cmd, self.work, self.logs / "nodes" / f"products_{k:03d}.log",
                                      f"prod_dmo_nbody.stages.analyse {ctx.id}")
                break
            except RuntimeError as err:
                if getattr(err, "returncode", None) != OOM_EXIT or ranks == 1:
                    raise
                killed.append(ranks)  # out of memory: the same snapshot, still on this node, with half the ranks
                ranks //= 2
        out = json.loads(info_path.read_text())
        info_path.unlink()
        inv_path.unlink()
        out["info"]["analysis_ranks"] = ranks
        if killed:
            out["info"]["ranks_killed"] = killed
        return Path(out["product"]), out["info"]

    def analyse_output(self, k):
        """Analyse output `k` (Rockstar, products) and delete its snapshot; return True on success."""
        ctx = self.ctx
        item = output_item(k)
        ctx.ledger.start(ctx.id, item)
        t0 = time.time()
        steps = self.step_clock = timing.PhaseClock()  # inventory holds PKDGRAV3's convert (stages.pkdgrav)
        info = {}
        try:
            with steps("inventory"):
                a = self.inventory(k)
            catalogue = previous = None
            if k >= 1:
                with steps("rockstar"):
                    catalogue, rep = self.rockstar(k)
                info["rockstar_wall_s"] = rep["clients"].get("wall_time_s")
                # the server starts before the clients; their CPU time and memory are not measured, since the
                # clients' forked readers and writers are not waited for (time -v gives about 0)
                info["rockstar_server_wall_s"] = rep["server"].get("wall_time_s")
                if not rep["linked"]:
                    info["rockstar_linked"] = False
                previous = self.previous_catalogue(k, rep["linked"])
            with steps("products"):
                path, pinfo = self.products(k, a, catalogue, previous)
            with steps("gates"):
                verdicts = self.physics_gates(k, path) if k >= 1 else []
        except Exception as err:  # the snapshot stays for the next attempt
            ctx.ledger.finish(ctx.id, item, "failed", error=f"{type(err).__name__}: {err}", wall_s=time.time() - t0,
                              steps_s=_rounded(steps.seconds))
            return False
        if verdicts:
            info["gates"] = [v.as_dict() for v in verdicts]
        bad = [v for v in verdicts if v.passed is False]
        if bad:  # the snapshot stays, for a look at what went wrong
            error = "; ".join(f"{v.gate} gate: {v.value if v.value is None else round(v.value, 4)} against 1 "
                              f"within {v.limit if v.limit is None else round(v.limit, 4)} ({v.detail})" for v in bad)
            ctx.ledger.finish(ctx.id, item, "failed-gate", error=error, wall_s=time.time() - t0, product=str(path),
                              **info)
            return False
        if k >= 1:
            with steps("tidy"):
                self.tidy_catalogues(k)
        try:
            if k in self.keep:
                with steps("keep"):
                    self.keep_snapshot(k)
            with steps("delete"):
                freed = self.delete_snapshot(k)
        except RuntimeError as err:  # the products are written again by the next attempt
            ctx.ledger.finish(ctx.id, item, "failed", error=f"deleting the snapshot: {err}", wall_s=time.time() - t0,
                              steps_s=_rounded(steps.seconds))
            return False
        with steps("sha256"):
            digest = sha256(path)
        ctx.ledger.finish(ctx.id, item, "done", a=a, wall_s=time.time() - t0, snapshot_bytes=freed,
                          product=str(path), product_bytes=path.stat().st_size, sha256=digest,
                          steps_s=_rounded(steps.seconds), **info, **pinfo)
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
            if k in self.keep:
                self.keep_snapshot(k)
            self.delete_snapshot(k)
        t0 = time.time()
        for k in todo:
            lost = self.lost_before(k, todo)
            if lost:  # R21: Rockstar links k to k - 1, whose snapshot is gone and whose restart files are past it
                self.ctx.ledger.start(self.ctx.id, output_item(k))
                self.ctx.ledger.finish(self.ctx.id, output_item(k), "failed",
                                       error=f"outputs {lost} before {k} were never analysed and their snapshots are "
                                             "gone: the restart files are past them (R21); start the run again from "
                                             "older restart files or from its initial conditions")
                break
            if self.deadline is not None and \
                    time.time() + 1.3 * self.output_wall_s() > self.deadline - self.pace.post_margin_s:
                break
            ok = self.analyse_output(k)
            waits = list(self.pace.io_wait_s)
            while not ok and waits and self.ctx.ledger.state(self.ctx.id, output_item(k)) == "failed" \
                    and self.time_for(waits[0] + 1.3 * self.output_wall_s()):
                time.sleep(waits.pop(0))  # the snapshot stays on the node: a fault of /bettik may have passed (R22)
                ok = self.analyse_output(k)
            if not ok:
                break
        return time.time() - t0

    def lost_before(self, k, todo):
        """Return the outputs before `k` that are neither done nor waiting on disk to be analysed (R21)."""
        done = self.done()
        return [j for j in range(k) if j not in done and j not in todo]

    def behind_restart(self):
        """Return the outputs the restart files lie past, which the code will not write again.

        None for GADGET-4: its restart files do not give their time in a form read here, and the outputs it
        loses are found by :meth:`lost_before` after its first part, which holds ``chunk`` outputs.
        """
        return set()

    def lost_at_start(self):
        """Return the outputs behind the restart files that are neither done nor waiting on disk (R21).

        Checked before the first part of a job, so that a job on another node than the one that wrote them
        fails before the code runs.
        """
        return sorted(self.behind_restart() - self.done() - set(self.pending()[0]))

    def time_for(self, seconds):
        """Return True if `seconds` of work still end ``post_margin_s`` before the deadline (always without one)."""
        return self.deadline is None or time.time() + seconds <= self.deadline - self.pace.post_margin_s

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
        stop_sent = hung = False
        proc = codes_mod.spawn(self.codes.gadget_cmd(self.param, resume), self.work, log, report)
        size, t_change = -1, time.time()
        while proc.poll() is None:
            time.sleep(poll)
            if not stop_sent and len(self.completed(current_only=True)) >= part_chunk:
                stop.touch()
                stop_sent = True
            now_size = log.stat().st_size if log.exists() else 0
            if now_size != size:
                size, t_change = now_size, time.time()
            elif time.time() - t_change > self.pace.silent_s:
                codes_mod.stop([proc])
                hung = True
                break
        rc = codes_mod.wait(proc)
        reason = "silent" if hung else codes_mod.stop_reason(log.read_text(errors="replace"))
        return {"part": n_part, "log": str(log), "resumed": resume, "early": early, "returncode": rc,
                "wall_s": time.time() - t0,
                "stop_sent": stop_sent, "stop": reason,
                "outputs": sorted(self.completed(current_only=True)), "time_v": timing.report(report)}

    def run(self):
        """Run the stage to its end or to the deadline; record it in the ledger and return the record."""
        ctx = self.ctx
        if ctx.ledger.state(ctx.id, STAGE) == "done":
            return ctx.ledger.get(ctx.id, STAGE)
        if self.failed("failed-gate"):  # a physics failure: no job goes on with the run
            return ctx.ledger.finish(ctx.id, STAGE, "failed-gate",
                                     error=f"outputs failed a physics gate: {self.failed('failed-gate')}")
        ctx.ledger.start(ctx.id, STAGE, chunk=self.chunk, deadline=self.deadline,
                         earlier_parts=earlier_parts(ctx.ledger.get(ctx.id, STAGE)))
        self.prepare()
        n_done_start = len(self.done())
        post_s = self.analyse_pending()
        parts, state, error = [], None, None
        lost = self.lost_at_start()
        if lost and not self.failed() and not self.failed("failed-gate"):
            state, error = "failed", (f"outputs {lost} were never analysed and their snapshots are not on this node: "
                                      "the restart files are past them (R21); run the job on the node that wrote "
                                      "them, or start the run again from older restart files or from its initial "
                                      "conditions")
        room = gates.disk(ctx, self.chunk)
        if state is None and not room.passed and not self.failed("failed-gate"):
            state, error = "failed", f"disk gate: {room.detail}"
        while state is None and not self.failed() and not self.failed("failed-gate"):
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
            if part["stop"] == "silent":  # hung (R20): one more part from the restart files, then the next job
                if len(parts) > 1 and parts[-2]["stop"] == "silent":
                    state = "stopped"
                    break
                continue
            io = codes_mod.io_error(Path(part["log"]).read_text(errors="replace")) if part["returncode"] else None
            n_io = sum(p.get("io_error") is not None for p in parts[:-1])
            if io and n_io < len(self.pace.io_wait_s):  # a fault of /bettik (R22): wait, then from the restart files
                part["io_error"] = io
                time.sleep(self.pace.io_wait_s[n_io])
                continue
            if part["returncode"]:
                state, error = "failed", f"{self.CODE} exited with {part['returncode']} in part {part['part']}"
                break
            if part["stop"] == "ended":
                break
            if part["stop"] == "time-limit":
                state = "stopped"
                break
            if part["stop"] != "stop-file":  # GADGET-4 refuses some settings and still exits with 0
                tail = " | ".join(Path(part["log"]).read_text(errors="replace").strip().splitlines()[-4:])
                state, error = "failed", f"{self.CODE} stopped without a reason in part {part['part']}: {tail}"
                break
        if self.failed("failed-gate"):
            state, error = "failed-gate", f"outputs failed a physics gate: {self.failed('failed-gate')}"
        elif state is None and self.failed():
            state, error = "failed", f"outputs failed: {self.failed()}"
        if state == "stopped" and not parts and len(self.done()) == n_done_start:
            state = "failed"
            error = f"the job left less than {self.pace.min_part_s:.0f} s for {self.CODE} and finished no output"
        if state is None:  # GADGET-4 reached TimeMax: every output must be done
            missing = sorted(set(range(ctx.n_outputs)) - self.done())
            if missing:
                state, error = "failed", f"{self.CODE} {self.END}, but outputs {missing} are not done"
            else:
                state = "done"
        cpu = sum(p["time_v"].get("cpu_time_s", 0.0) for p in parts)
        info = {"parts": parts, "post_s": post_s, "gadget_cpu_s": cpu, "n_done": len(self.done()),
                "disk_gate": room.as_dict()}
        if error:
            info["error"] = error
        return ctx.ledger.finish(ctx.id, STAGE, state, **info)


def earlier_parts(record):
    """Return the parts of the jobs before this one from the stage's last `record` (None before any): its
    ``earlier_parts`` then its ``parts``, each part with the OAR job and the git hash that ran it.

    :meth:`Ledger.start <prod_dmo_nbody.ledger.Ledger.start>` replaces the record of a new job, so the parts would
    otherwise be lost; the timing report (``tools/timing_report.py``) sums them.
    """
    if not record:
        return []
    info, prov = record.get("info", {}), record.get("provenance", {})
    stamp = {"job_id": prov.get("job_id"), "git_hash": prov.get("git_hash")}
    return list(info.get("earlier_parts", [])) + [{**stamp, **p} for p in info.get("parts", [])]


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
