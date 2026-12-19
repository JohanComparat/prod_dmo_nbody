"""Tier 1: the stages with the fake codes, on a 16^3 run of six outputs (the scenarios of the feasibility study's
tests/pipeline/run_series.sh)."""

import contextlib
import dataclasses
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest
from conftest import FAKES, RUN, fake_solver

from prod_dmo_nbody import cli
from prod_dmo_nbody.io import store
from prod_dmo_nbody.lock import LockHeld, RunLock
from prod_dmo_nbody.stages import finalise, run_stages, scratch_lock, setup
from prod_dmo_nbody.stages.nbody import Nbody, Pace

FAST = Pace(io_wait_s=(), poll_s=0.05, poll_early_s=0.02)
ALL = ("setup", "nbody", "finalise")


def run_all(tiny, ctx=None, **kw):
    ctx = ctx or tiny.ctx()
    kw = {"codes": tiny.codes, "chunk": 2, "pace": FAST, "build": False, "solver": fake_solver, "ctrees": tiny.ctrees,
          **kw}
    return ctx, run_stages(ctx, kw.pop("stages", ALL), **kw)


def test_run_to_the_end_then_rerun(tiny, monkeypatch):
    from prod_dmo_nbody import parallel
    from prod_dmo_nbody.analysis import output

    seen, products = [], output.products
    monkeypatch.setattr(parallel, "cores", lambda: 3)
    monkeypatch.setattr(output, "products", lambda *a, **k: seen.append(k["workers"]) or products(*a, **k))
    ctx, out = run_all(tiny)
    assert seen == [3] * 6  # the FFTs of the analysis on one node take every core of the node
    assert [out[s]["state"] for s in ALL] == ["done"] * 3
    lay, n_out = ctx.layout, ctx.n_outputs
    assert n_out == 6
    parts = out["nbody"]["info"]["parts"]
    assert parts[0]["early"] and parts[0]["outputs"] == [0, 1] and parts[-1]["stop"] == "ended"
    assert sum(p["stop"] == "stop-file" for p in parts) >= 2
    files = sorted(lay.products.glob("out_*.h5"))
    assert [f.name for f in files] == [f"out_{k:03d}.h5" for k in range(n_out)]
    assert all(store.check(f) == [] for f in files)
    attrs, groups = store.read(files[-1])
    assert attrs["run_id"] == RUN and attrs["output"] == 5 and attrs["a"] == pytest.approx(1.0)
    halo = ("hmf", "spectra/hm", "spectra/hh", "bias", "spectra/hm_thr", "spectra/hh_thr", "bias_thr",
            "conc", "bnl", "halotable/mc")
    tables = {"halotable/table", "halotable/mxs/vir", "halotable/mxs/200m", "halostats/bias2", "halostats/modes",
              "halostats/secondary", "subhalos", "alignments", "profiles/200m"}
    assert {g.path for g in groups} == {"spectra/mm", "spectra/modes", "bnl/sigma", "accretion_dyn/200m"} | tables | {
        f"{grp}/{m}" for grp in (*halo, "accretion") for m in ("vir", "200m", "200c", "500c")}
    bn = next(g for g in groups if g.path == "bnl/200m")
    assert bn.attrs["n_low"] > 0 and np.isfinite(bn.data["p_lin_box"].data).all()
    assert {g.path for g in store.read(files[0])[1]} == {"spectra/mm", "spectra/modes"}
    assert sorted(p.name for p in lay.catalogues.glob("out_*")) == sorted(f"out_{k}.list.gz" for k in range(1, n_out))
    assert [p.name for p in (lay.catalogues / "trees").iterdir()] == ["tree_0_0_0.dat.gz"]
    assert len(list((lay.catalogues / "hlists").glob("hlist_*.list.gz"))) == n_out - 1
    info = out["finalise"]["info"]
    assert info["trees"] == 1 and info["hlists"] == n_out - 1 and info["tree_scales"] == n_out - 1
    assert info["tree_first_output"] == 1
    hist = out["nbody"]["info"]
    assert hist["n_done"] == n_out
    assert not lay.scratch.exists() and not (lay.output / "restartfiles").exists() and not lay.rockstar.exists()
    assert not lay.output.exists() and (lay.logs / "gadget" / "param.txt").exists()
    assert sorted(p.name for p in lay.lightcone.iterdir()) == [f"mapsdir_{k:03d}" for k in range(n_out - 1)]
    assert out["finalise"]["info"]["n_shells"] == n_out - 1
    man = (lay.run / "manifest.json").read_text()
    assert man.count("products/out_") == n_out and man.count("catalogues/out_") == n_out - 1
    assert man.count("catalogues/hlists/") == n_out - 1
    rec = ctx.ledger.get(RUN, "output_003")
    assert rec["state"] == "done" and rec["info"]["n_particles"] == 16**3 and rec["info"]["snapshot_bytes"] > 0
    steps = rec["info"]["steps_s"]  # every step of the output is timed, and they fill its wall time
    assert list(steps) == ["inventory", "rockstar", "products", "gates", "tidy", "delete", "sha256"]
    assert sum(steps.values()) <= rec["info"]["wall_s"] + 5e-4 * len(steps)  # rounded to the millisecond
    assert steps["products"] >= rec["info"]["products_wall_s"]
    assert rec["info"]["rockstar_server_wall_s"] > 0 and rec["info"]["rockstar_wall_s"] > 0
    phases = rec["info"]["phases_s"]
    assert {"inputs", "catalogue", "accretion", "sample", "read", "paint", "reduce", "fft", "halo_spectra", "hmf_conc",
            "halotable", "halostats", "bnl", "join", "write"} <= set(phases)
    assert set(rec["info"]["phases_rss_gib"]) == set(rec["info"]["phases_cpu_s"]) == set(phases)
    assert sum(phases.values()) <= steps["products"]
    assert set(ctx.ledger.get(RUN, "output_000")["info"]["steps_s"]) == {"inventory", "products", "gates", "delete",
                                                                       "sha256"}
    stamps = {f: f.stat().st_mtime_ns for f in files}
    _, again = run_all(tiny)
    assert again == out and {f: f.stat().st_mtime_ns for f in files} == stamps


def test_accretion_groups_of_a_run(tiny):
    """The accretion groups of the stage are those of the kept catalogues; one state file waits for the next
    output, and finalise deletes it."""
    from prod_dmo_nbody.analysis import accretion

    ctx, out = run_all(tiny, stages=("setup", "nbody"))
    lay = ctx.layout
    assert [p.name for p in lay.rockstar.glob("mainbranch_*.h5")] == ["mainbranch_005.h5"]
    ctx, out = run_all(tiny, ctx)
    assert out["finalise"]["state"] == "done" and not lay.rockstar.exists()
    kept = {k: groups for k, _, groups, _ in accretion.from_catalogues(
        lay.catalogues, box=ctx.box, omega_m=ctx.cosmo["omega_m"], h=ctx.cosmo["h"],
        particle_mass=ctx.particle_mass)}
    assert list(kept) == [1, 2, 3, 4, 5]
    paths = {}
    for k in range(1, 6):
        got = [g for g in store.read(lay.products / f"out_{k:03d}.h5")[1] if g.path.startswith("accretion")]
        paths[k] = sorted(g.path for g in got)
        assert paths[k] == sorted(g.path for g in kept[k])
        for g in kept[k]:
            mine = next(x for x in got if x.path == g.path)
            assert mine.attrs == g.attrs
            for name, col in g.data.items():
                np.testing.assert_array_equal(mine.data[name].data, col.data, err_msg=f"{k} {g.path}/{name}")
        info = ctx.ledger.get(RUN, f"output_{k:03d}")["info"]
        assert "accretion_history_reset" not in info and info["accretion_state_bytes"] > 0
        assert info.get("accretion_linked") == (info["n_distinct_haloes"] if k >= 2 else None)
    interval = [f"accretion/{m}" for m in ("200c", "200m", "500c", "vir")]
    # outputs 0, 1, 33, 66, 99 and 131 of the suite: output 66 is 0.88 crossing times before output 99 and 1.23
    # before the last; no output lies within 0.25 crossing times of one before outputs 33 and 66
    assert paths == {1: [], 2: interval, 3: interval, 4: [*interval, "accretion_dyn/200m"],
                     5: [*interval, "accretion_dyn/200m"]}
    lags = {k: next(g for g in kept[k] if g.path == "accretion_dyn/200m").attrs for k in (4, 5)}
    assert lags[4]["output_previous"] == 3 and lags[4]["lag_over_t_dyn"] == pytest.approx(0.884, abs=1e-3)
    assert lags[5]["output_previous"] == 3 and lags[5]["lag_over_t_dyn"] == pytest.approx(1.226, abs=1e-3)


def test_backfill_of_the_accretion_groups(tiny, monkeypatch, capsys):
    """The kept catalogues give the accretion groups of a finished run back, and the refusals."""
    import json

    from prod_dmo_nbody.analysis import accretion
    from prod_dmo_nbody.stages.nbody import sha256

    for k, v in tiny.env.items():
        monkeypatch.setenv(k, v)
    s = ["--suite", str(tiny.suite_path)]
    ctx = tiny.ctx()
    with pytest.raises(RuntimeError, match=f"run {RUN}: the finalise stage is pending, not done"):
        accretion.backfill(ctx)
    ctx, _ = run_all(tiny, ctx)
    lay = ctx.layout
    files = {k: lay.products / f"out_{k:03d}.h5" for k in range(1, 6)}
    first = {k: store.read(p) for k, p in files.items()}
    stamps = {k: p.stat().st_mtime_ns for k, p in files.items()}
    with pytest.raises(RuntimeError, match="out_002.h5 already holds accretion groups; --force replaces those that"):
        accretion.backfill(ctx)
    same = {1: "none", 2: "same", 3: "same", 4: "same", 5: "same"}
    assert accretion.backfill(ctx, dry_run=True) == same == accretion.backfill(ctx, force=True)
    assert {k: p.stat().st_mtime_ns for k, p in files.items()} == stamps  # nothing to replace: nothing written
    assert cli.main(["accretion", RUN, *s]) == 1
    assert capsys.readouterr().err.startswith(f"accretion groups not added: run {RUN}: out_002.h5 already holds")
    for k, (attrs, groups) in first.items():  # the product files as an older version wrote them
        store.write(files[k], attrs, [g for g in groups if not g.path.startswith("accretion")])
    added = {1: "none", 2: "added", 3: "added", 4: "added", 5: "added"}
    assert cli.main(["accretion", RUN, *s, "--dry-run"]) == 0
    assert capsys.readouterr().out == f"{RUN} (nothing written): 4 added, 1 none\n"
    assert not any(g.path.startswith("accretion") for g in store.read(files[5])[1])
    assert accretion.backfill(ctx) == added
    man = json.loads((lay.run / "manifest.json").read_text())["files"]
    for k, p in files.items():
        assert store.check(p) == []
        got = {g.path: g for g in store.read(p)[1]}
        assert set(got) == {g.path for g in first[k][1]}
        assert all(accretion.same_group(got[g.path], g) for g in first[k][1])
        info = ctx.ledger.get(RUN, f"output_{k:03d}")["info"]
        if k >= 2:
            assert info["sha256"] == sha256(p) == man[f"products/out_{k:03d}.h5"]["sha256"]
            assert info["accretion_backfill"] == ctx.code_version() and info["product_bytes"] == p.stat().st_size
        else:
            assert "accretion_backfill" not in info
    assert cli.main(["accretion", RUN, *s, "--force"]) == 0
    assert capsys.readouterr().out == f"{RUN}: 1 none, 4 same\n"
    # in a job on a share of a node, too small for the N-body of the run: the stages refuse, this command runs
    monkeypatch.setenv("PDN_MEM_PER_NODE_GB", "0.0001")
    assert cli.main(["run", RUN, *s, "--stage", "finalise"]) == 2
    assert f"run {RUN} needs 0.0 GB (250 B per particle) and its 1 node(s) of site laptop have 0.0 GB" in \
        capsys.readouterr().err
    assert cli.main(["accretion", RUN, *s, "--dry-run"]) == 0
    assert capsys.readouterr().out == f"{RUN} (nothing written): 1 none, 4 same\n"
    monkeypatch.delenv("PDN_MEM_PER_NODE_GB")
    ctx.run["catalogues"] = "none"
    with pytest.raises(RuntimeError, match=f"run {RUN} keeps no catalogue: its accretion groups cannot be computed"):
        accretion.backfill(ctx)
    ctx.run["catalogues"] = "full"
    for p in lay.catalogues.glob("out_*.list.gz"):
        p.unlink()
    with pytest.raises(RuntimeError, match=f"run {RUN}: no catalogue in "):
        accretion.backfill(ctx)


def test_chain_of_jobs_by_deadline(tiny, monkeypatch):
    monkeypatch.setenv("FAKE_STEP_S", "0.02")
    monkeypatch.setattr(Nbody, "output_wall_s", lambda self, n=3: 0.0)  # the reserve is reserve_s alone
    pace = Pace(io_wait_s=(), reserve_s=0.5, min_part_s=0.3, post_margin_s=0.05, poll_s=0.05, poll_early_s=0.02)
    set_part_params = Nbody.set_part_params

    def deadline_after_early(self, early):  # the deadline counts from the end of the early part, whatever its speed
        if not early and self.deadline > time.time() + 100.0:
            self.deadline = time.time() + 3.0
        return set_part_params(self, early)

    monkeypatch.setattr(Nbody, "set_part_params", deadline_after_early)
    ctx, _ = run_all(tiny, stages=("setup",))
    ctx, out = run_all(tiny, ctx, deadline=time.time() + 1e4, pace=pace, chunk=50, stages=("nbody", "finalise"))
    assert out["nbody"]["state"] == "stopped" and "finalise" not in out
    assert out["nbody"]["info"]["parts"][-1]["stop"] == "time-limit"
    done_first, first_parts = out["nbody"]["info"]["n_done"], out["nbody"]["info"]["parts"]
    assert 0 < done_first < ctx.n_outputs
    monkeypatch.setenv("FAKE_STEP_S", "0.002")
    monkeypatch.setattr(Nbody, "set_part_params", set_part_params)
    ctx, out = run_all(tiny)
    assert out["finalise"]["state"] == "done" and out["nbody"]["info"]["parts"][0]["resumed"]
    assert ctx.ledger.get(RUN, "nbody")["attempts"] == 2
    earlier = out["nbody"]["info"]["earlier_parts"]  # the parts of the first job stay in the record of the second
    assert [p["part"] for p in earlier] == [p["part"] for p in first_parts] and earlier[-1]["stop"] == "time-limit"
    assert all("job_id" in p and "git_hash" in p for p in earlier)


def test_failed_rockstar_keeps_the_snapshot_then_the_next_job_recovers(tiny, monkeypatch):
    monkeypatch.setenv("FAKE_ROCKSTAR_FAIL", "3")
    ctx, out = run_all(tiny)
    assert out["nbody"]["state"] == "failed" and "outputs failed" in out["nbody"]["info"]["error"]
    rec = ctx.ledger.get(RUN, "output_003")
    assert rec["state"] == "failed" and "the Rockstar server stopped before writing" in rec["info"]["error"]
    assert list((ctx.layout.output / "snapdir_003").glob("snapshot_003.*.hdf5"))
    assert not (ctx.layout.products / "out_003.h5").exists()
    assert [p.name for p in ctx.layout.rockstar.glob("halos_*")] == ["halos_002.0.bin"]
    with pytest.raises(RuntimeError, match="the nbody stage is failed, not done"):
        finalise.run(ctx)
    monkeypatch.delenv("FAKE_ROCKSTAR_FAIL")
    ctx, out = run_all(tiny)
    assert out["finalise"]["state"] == "done" and ctx.ledger.get(RUN, "output_003")["attempts"] == 2


def test_a_snapshot_with_other_files_than_configured_fails_before_rockstar(tiny, monkeypatch):
    """GADGET-4 lowers NumFilesPerSnapshot to its compute ranks; Rockstar would then wait for files that do not
    exist (job 1718867), so the inventory refuses the snapshot first."""
    ctx = tiny.ctx()
    monkeypatch.setenv("FAKE_FILES", "1")
    _, out = run_all(tiny, ctx)
    rec = ctx.ledger.get(RUN, "output_000")
    assert out["nbody"]["state"] == "failed"
    assert rec["state"] == "failed" and rec["info"]["error"] == \
        f"RuntimeError: snapshot 0 has 1 files and the configuration {ctx.resources.n_files}"


def test_gadget_crash_fails_the_stage(tiny, monkeypatch):
    monkeypatch.setenv("FAKE_CRASH_AFTER", "2")
    _, out = run_all(tiny)
    assert out["nbody"]["state"] == "failed"
    assert out["nbody"]["info"]["error"].startswith("GADGET-4 exited with 1 in part")


def test_an_output_never_written_fails_the_run(tiny, monkeypatch):
    ctx = tiny.ctx()
    monkeypatch.setenv("FAKE_SKIP", f"{ctx.suite['outputs']['a'][3]:.6f}")
    _, out = run_all(tiny, ctx)
    assert out["nbody"]["state"] == "failed"
    assert out["nbody"]["info"]["error"].startswith("outputs failed: {4: 'outputs [3] before 4 were never analysed")


def test_a_job_too_short_for_any_part_fails_at_once(tiny):
    ctx, out = run_all(tiny, deadline=time.time() + 5.0, pace=Pace(io_wait_s=()))
    assert out["setup"]["state"] == "done" and out["nbody"]["state"] == "failed"
    assert out["nbody"]["info"]["error"] == "the job left less than 600 s for GADGET-4 and finished no output"
    assert not (ctx.layout.run / ".lock").exists()


def test_finalise_and_lock_refusals(tiny):
    ctx = tiny.ctx()
    with pytest.raises(RuntimeError, match=f"run {RUN}: the nbody stage is pending, not done"):
        finalise.run(ctx)
    setup.run(ctx, build=False, solver=fake_solver)
    ctx.ledger.finish(RUN, "nbody", "done")
    with pytest.raises(RuntimeError, match=r"outputs \[0, 1, 2, 3, 4, 5\] are not done"):
        finalise.run(ctx)
    holder = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"])
    try:
        lk = RunLock(ctx.layout.run / ".lock", owner=f"{os.uname().nodename} {holder.pid} -")
        lk.acquire()
        with pytest.raises(LockHeld, match="holds"):
            run_all(tiny, ctx, stages=("nbody",))
        lk.release()
    finally:
        holder.kill()
        holder.wait()


def test_a_run_of_another_data_root_on_the_same_scratch_refuses(tiny):
    ctx = tiny.ctx()
    lock = scratch_lock(ctx)
    assert lock.path == ctx.layout.scratch.parent / f".{RUN}.lock"
    holder = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"])
    try:
        lk = RunLock(lock.path, owner=f"{os.uname().nodename} {holder.pid} -")
        lk.acquire()
        with pytest.raises(LockHeld, match=f"holds {lock.path}"):
            run_all(tiny, ctx, stages=("setup",))
        lk.release()
    finally:
        holder.kill()
        holder.wait()


def test_no_scratch_lock_when_the_scratch_is_in_the_run(tiny):
    ctx = tiny.ctx()
    inside = dataclasses.replace(ctx.layout, scratch=ctx.layout.run / "scratch")
    assert isinstance(scratch_lock(type("C", (), {"layout": inside, "id": RUN})()), contextlib.nullcontext)


def test_unknown_stage(tiny):
    with pytest.raises(ValueError, match="unknown stage 'ics'"):
        run_all(tiny, stages=("ics",))


def test_a_part_on_another_node_makes_the_targets_of_the_links(tiny, tmp_path):
    """The links of a previous part point to the scratch disk of its node: the next part makes the targets again."""
    import shutil

    ctx = tiny.ctx()
    run_all(tiny, ctx, stages=("setup",))
    nb = Nbody(ctx, tiny.codes, chunk=2, pace=FAST)
    nb.prepare()
    scratch = ctx.layout.scratch
    assert nb.snapdir(0).is_symlink() and nb.snapdir(0).readlink() == scratch / "snapdir_000"
    shutil.rmtree(scratch)  # the disk of another node: the targets are not there
    nb.snapdir(1).unlink()
    nb.snapdir(1).symlink_to(tmp_path / "elsewhere" / "snapdir_001")  # a link of another scratch directory
    nb.prepare()
    assert all(nb.snapdir(k).resolve() == (scratch / f"snapdir_{k:03d}").resolve() and nb.snapdir(k).is_dir()
               for k in range(ctx.n_outputs))


def test_the_link_of_an_output_done_points_to_the_scratch_of_this_part(tiny, tmp_path):
    """c00, c04 L1334_N0315 (2026-12-04): a run started again from its initial conditions writes the snapshots of
    its outputs done again, through links that pointed to the disk of the node of an earlier part."""
    ctx = tiny.ctx()
    run_all(tiny, ctx, stages=("setup",))
    nb = Nbody(ctx, tiny.codes, chunk=2, pace=FAST)
    nb.prepare()
    ctx.ledger.finish(RUN, "output_000", "done")
    nb.snapdir(0).unlink()
    nb.snapdir(0).symlink_to(tmp_path / "other_node" / "snapdir_000")
    nb.prepare()
    assert nb.snapdir(0).readlink() == ctx.layout.scratch / "snapdir_000" and nb.snapdir(0).is_dir()


def test_written_again_after_a_resume_is_deleted_unread(tiny):
    ctx = tiny.ctx()
    run_all(tiny, ctx, stages=("setup",))
    nb = Nbody(ctx, tiny.codes, chunk=2, pace=FAST)
    nb.prepare()
    ctx.ledger.finish(RUN, "output_000", "done")
    import numpy as np

    from prod_dmo_nbody.io.snapshots import write_snapshot
    write_snapshot(nb.snapdir(0), 0, 0.02, 100.0, 1e10, np.zeros((8, 3)), np.zeros((8, 3)), np.arange(8), 2, 0.3, 0.7)
    (ctx.layout.logs / "gadget.p001.log").write_text(
        "SNAPSHOT: writing snapshot file #0 @ time 0.02 ...\nSNAPSHOT: done with writing snapshot.\n")
    assert nb.pending() == ([], [0])
    nb.analyse_pending()
    assert not list(nb.snapdir(0).glob("*.hdf5")) and nb.on_disk() == set()


def test_sigterm_ends_the_codes_and_releases_the_lock(tiny, monkeypatch):
    ctx = tiny.ctx()
    setup.run(ctx, build=False, solver=fake_solver)
    env = {**os.environ, **tiny.env, "FAKE_STEP_S": "0.05"}
    cmd = [sys.executable, "-m", "prod_dmo_nbody.cli", "run", RUN, "--suite", str(tiny.suite_path), "--stage", "nbody",
           "--gadget-cmd", f"{sys.executable} {FAKES / 'fake_gadget.py'}",
           "--rockstar-cmd", f"{sys.executable} {FAKES / 'fake_rockstar.py'}", "--poll-s", "0.05", "--chunk", "50"]
    proc = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log = ctx.layout.logs / "gadget.p001.log"
    t_end = time.time() + 60
    while not (log.exists() and "SNAPSHOT: done" in log.read_text()) and time.time() < t_end:
        time.sleep(0.1)
    proc.send_signal(signal.SIGTERM)
    assert proc.wait(timeout=60) == 143
    assert not (ctx.layout.run / ".lock").exists()
    rec = ctx.ledger.get(RUN, "nbody")
    assert rec["state"] == "stopped" and rec["info"]["error"] == "the job received a termination signal"
    ps = subprocess.run(["pgrep", "-f", str(ctx.layout.output / "param.txt")], capture_output=True, text=True).stdout
    assert ps.strip() == ""
    monkeypatch.setenv("FAKE_STEP_S", "0.002")
    _, out = run_all(tiny)
    assert out["finalise"]["state"] == "done"


def test_cli_status_next_and_ledger(tiny, monkeypatch, capsys, tmp_path):
    for k, v in tiny.env.items():
        monkeypatch.setenv(k, v)
    s = ["--suite", str(tiny.suite_path)]
    assert cli.main(["next", *s]) == 0
    assert capsys.readouterr().out.split() == [RUN, "c00_L0100_N0032", "c00_L0100_N0064"]
    assert cli.main(["ledger", RUN]) == 1 and "no record" in capsys.readouterr().out
    run_all(tiny)
    assert cli.main(["status", *s, "--json", str(tmp_path / "status.json")]) == 0
    out = capsys.readouterr().out
    assert f"{RUN:<24} planck     done" in out and "planck     1/3 runs done, 6/18 outputs" in out
    assert '"outputs_done": 6' in (tmp_path / "status.json").read_text()
    assert cli.main(["next", *s, "-n", "1"]) == 0 and capsys.readouterr().out.split() == ["c00_L0100_N0032"]
    assert cli.main(["ledger", RUN]) == 0
    out = capsys.readouterr().out
    assert "finalise     done" in out and "output_005   done" in out
    rc = cli.main(["run", RUN, *s, "--stage", "all", "--no-build"])
    assert rc == 0 and capsys.readouterr().out.splitlines() == [f"{RUN}: {st} done" for st in ALL]


def test_sigterm_in_process_records_the_stage_stopped(tiny, monkeypatch):
    import threading

    from prod_dmo_nbody.stages import Terminated

    monkeypatch.setenv("FAKE_STEP_S", "0.05")
    ctx = tiny.ctx()
    setup.run(ctx, build=False, solver=fake_solver)
    timer = threading.Timer(1.0, os.kill, (os.getpid(), signal.SIGTERM))
    timer.start()
    with pytest.raises(Terminated) as err:
        run_all(tiny, ctx, stages=("nbody",))
    timer.join()
    assert err.value.code == 143 and ctx.ledger.state(RUN, "nbody") == "stopped"
    assert not (ctx.layout.run / ".lock").exists() and signal.getsignal(signal.SIGTERM) == signal.SIG_DFL


def test_setup_with_builds_and_the_codes_of_the_cli(tiny, monkeypatch, capsys):
    import argparse

    from prod_dmo_nbody import build

    for k, v in tiny.env.items():
        monkeypatch.setenv(k, v)
    ctx = tiny.ctx()
    setup.run(ctx, build=False, solver=fake_solver)
    args = argparse.Namespace(gadget_cmd=None, rockstar_cmd=None, mpi_extra="--bind-to none")
    with pytest.raises(FileNotFoundError, match="build it with nbody/gadget4/build.sh"):
        cli._codes(args, ctx)
    s = ["--suite", str(tiny.suite_path)]
    assert cli.main(["run", RUN, *s, "--stage", "nbody"]) == 1
    assert "build it with nbody/gadget4/build.sh" in capsys.readouterr().err
    codes_dir = ctx.site.require("PDN_CODES")
    config_sh = (ctx.layout.config / "Config.sh").read_text()
    exe = build.gadget_exe(codes_dir, config_sh)
    exe.parent.mkdir(parents=True)
    exe.touch()
    (exe.parent / "Config.sh").write_text(config_sh)
    build.rockstar_exe(codes_dir).parent.mkdir(parents=True)
    build.rockstar_exe(codes_dir).touch()
    c = cli._codes(args, ctx)
    assert c.gadget == ("mpirun", "-np", "4", "--bind-to", "none", str(exe))
    assert c.rockstar == (str(build.rockstar_exe(codes_dir)),)
    rec = setup.run(ctx, force=True, solver=fake_solver)
    assert rec["info"]["gadget"] == str(exe) and rec["info"]["rockstar"] == str(build.rockstar_exe(codes_dir))
    assert cli.main(["setup", RUN, *s, "--no-build"]) == 0 and capsys.readouterr().out == f"{RUN}: setup done\n"


def test_a_failed_merger_tree_fails_finalise_then_the_retry_ends_it(tiny, monkeypatch):
    monkeypatch.setenv("FAKE_CTREES_FAIL", "1")
    ctx, out = run_all(tiny)
    rec = out["finalise"]
    assert rec["state"] == "failed" and "consistent-trees failed in do_merger_tree.pl (exit" in rec["info"]["error"]
    assert not list((ctx.layout.catalogues).glob("trees/*"))
    monkeypatch.delenv("FAKE_CTREES_FAIL")
    ctx, out = run_all(tiny)
    assert out["finalise"]["state"] == "done" and out["finalise"]["info"]["trees"] == 1
    assert not (ctx.layout.output / "ctrees").exists()


def test_finalise_needs_consistent_trees_built(tiny):
    ctx = tiny.ctx()
    setup.run(ctx, build=False, solver=fake_solver)
    ctx.ledger.finish(RUN, "nbody", "done")
    for k in range(ctx.n_outputs):
        ctx.ledger.finish(RUN, f"output_{k:03d}")
    with pytest.raises(FileNotFoundError, match="gravitational_consistency is missing: build it with nbody/consistent"):
        finalise.run(ctx)


def test_no_tree_from_fewer_than_two_large_catalogues(tiny):
    import gzip

    import numpy as np

    from prod_dmo_nbody.io import rockstar

    ctx = tiny.ctx()
    ctx.layout.catalogues.mkdir(parents=True)
    n = 500
    cat = {c: np.ones(n) for c in rockstar.COLUMNS}
    plain = rockstar.write_out_list(ctx.layout.catalogues / "out_5.list", 1.0, cat)
    assert plain.stat().st_size >= 20000
    with open(plain, "rb") as src, gzip.open(ctx.layout.catalogues / "out_5.list.gz", "wb") as dst:
        dst.write(src.read())
    plain.unlink()
    assert finalise.merger_trees(ctx, tiny.ctrees) == {"trees": "none: 1 catalogue(s) of at least 20000 bytes"}
    assert not (ctx.layout.output / "ctrees").exists()


@pytest.mark.mpi
def test_one_node_analysis_on_two_ranks_equals_the_run_in_process(tiny, monkeypatch):
    """Every output with haloes goes through mpirun on two ranks, then again in process: the files agree."""
    import shutil as sh


    mpirun = sh.which("mpirun", path=str(Path(sys.executable).parent))
    if mpirun is None:
        pytest.skip("no mpirun")
    monkeypatch.setenv("PDN_MPIRUN", mpirun)
    for k, v in tiny.env.items():  # the ranks started by mpirun resolve the site from the environment, as in a job
        if k not in ("HOME", "PDN_ANALYSIS_RANKS"):
            monkeypatch.setenv(k, v)
    monkeypatch.setenv("PDN_ANALYSIS_RANKS", "2")
    checked, original = [], Nbody.products_mpi

    def both(self, k, catalogue, previous=None):
        path, info = original(self, k, catalogue, previous)
        got = {g.path: g for g in store.read(path)[1]}
        monkeypatch.setenv("PDN_ANALYSIS_RANKS", "1")
        from prod_dmo_nbody.io import snapshots

        a = float(snapshots.header(snapshots.snapshot_files(self.snapdir(k))[0])["Time"])
        ref_path, _ = self.products(k, a, catalogue, previous)
        monkeypatch.setenv("PDN_ANALYSIS_RANKS", "2")
        for g in store.read(ref_path)[1]:
            for col, c in g.data.items():
                np.testing.assert_allclose(np.asarray(got[g.path].data[col].data, float), np.asarray(c.data, float),
                                           rtol=1e-9, atol=1e-12, equal_nan=True, err_msg=f"{k} {g.path}/{col}")
        checked.append((k, info["ranks"]))
        assert {"bcast_haloes", "bcast_modes", "halo_spectra", "bnl", "write"} <= set(info["phases_s"])  # spread
        assert set(info["phases_rss_gib"]) == set(info["phases_s"])
        return path, info

    monkeypatch.setattr(Nbody, "products_mpi", both)
    ctx, out = run_all(tiny)
    assert out["nbody"]["state"] == "done", out["nbody"].get("info")
    assert checked == [(k, 2) for k in range(1, 6)]
    assert (ctx.layout.logs / "nodes" / "products_005.log").exists()


def test_a_part_hung_after_its_restart_load_is_stopped_and_the_next_job_resumes(tiny, monkeypatch):
    monkeypatch.setenv("FAKE_STEP_S", "0.02")
    monkeypatch.setattr(Nbody, "output_wall_s", lambda self, n=3: 0.0)
    pace = Pace(io_wait_s=(), reserve_s=0.5, min_part_s=0.3, post_margin_s=0.05, poll_s=0.05, poll_early_s=0.02)
    ctx, _ = run_all(tiny, stages=("setup",))
    ctx, out = run_all(tiny, ctx, deadline=time.time() + 6.0, pace=pace, chunk=50, stages=("nbody",))
    monkeypatch.setenv("FAKE_STEP_S", "0.002")
    first = out["nbody"]["info"]["n_done"]
    assert 0 < first < ctx.n_outputs
    monkeypatch.setenv("FAKE_HANG_ON_RESUME", "1")
    pace = dataclasses.replace(FAST, silent_s=0.5)
    ctx, out = run_all(tiny, ctx, pace=pace, stages=("nbody",))
    parts = out["nbody"]["info"]["parts"]
    assert out["nbody"]["state"] == "stopped"
    assert [p["stop"] for p in parts] == ["silent", "silent"] and all(p["resumed"] for p in parts)
    assert out["nbody"]["info"]["n_done"] == first
    monkeypatch.delenv("FAKE_HANG_ON_RESUME")
    ctx, out = run_all(tiny)
    assert out["finalise"]["state"] == "done" and out["nbody"]["info"]["parts"][0]["resumed"]


def test_resume_from_an_older_restart_rewrites_done_outputs_and_finishes(tiny, monkeypatch):
    """A part crashes after an output whose restart files are lost (c06, c07 752³ on /bettik, 2026-11-30):
    the next job resumes from the restart files written before that output, which GADGET-4 writes again."""
    monkeypatch.setenv("FAKE_CRASH_AFTER", "3")
    ctx, out = run_all(tiny, chunk=2)
    assert out["nbody"]["state"] == "failed"
    done = out["nbody"]["info"]["n_done"]
    assert done >= 3
    monkeypatch.delenv("FAKE_CRASH_AFTER")
    ctx, out = run_all(tiny, ctx)
    assert out["finalise"]["state"] == "done" and out["nbody"]["info"]["parts"][0]["resumed"]
    assert out["nbody"]["info"]["n_done"] == ctx.n_outputs
    assert {2, 3} <= set(out["nbody"]["info"]["parts"][0]["outputs"])  # written again after the older restart


def test_a_part_ended_by_an_io_error_waits_and_resumes_in_the_same_job(tiny, monkeypatch, tmp_path):
    """GADGET-4 stops on a transient fault of /bettik (c06, c07 752³, 2026-12-01): the job waits and runs the part
    again from its restart files instead of ending (R22)."""
    monkeypatch.setenv("FAKE_CRASH_AFTER", "3")
    monkeypatch.setenv("FAKE_CRASH_ONCE", str(tmp_path / "crashed"))
    monkeypatch.setenv("FAKE_CRASH_MSG", "my_H5Fcreate(): Error detected in HDF5: Remote I/O error")
    ctx, out = run_all(tiny, pace=dataclasses.replace(FAST, io_wait_s=(0.01,)))
    parts = out["nbody"]["info"]["parts"]
    assert out["finalise"]["state"] == "done" and out["nbody"]["info"]["n_done"] == ctx.n_outputs
    assert [p.get("io_error") for p in parts if p["returncode"]] == ["Remote I/O error"]


def test_a_part_ended_by_io_errors_twice_fails_once_the_waits_are_spent(tiny, monkeypatch):
    monkeypatch.setenv("FAKE_CRASH_AFTER", "3")
    monkeypatch.setenv("FAKE_CRASH_MSG", "my_fwrite: Remote I/O error")
    ctx, out = run_all(tiny, pace=dataclasses.replace(FAST, io_wait_s=(0.01,)))
    assert out["nbody"]["state"] == "failed"
    assert out["nbody"]["info"]["error"].startswith("GADGET-4 exited with 1 in part")
    assert sum(p.get("io_error") is not None for p in out["nbody"]["info"]["parts"]) == 1


def test_an_output_whose_previous_haloes_are_gone_runs_rockstar_unlinked(tiny, monkeypatch):
    """c04, c11 L1334_N0315 (2026-12-04): the binary haloes of the output before the next one were destroyed
    while it is done; Rockstar runs the next one as the first snapshot of the run, without progenitors."""
    monkeypatch.setenv("FAKE_ROCKSTAR_FAIL", "3")
    ctx, out = run_all(tiny)
    for p in ctx.layout.rockstar.glob("halos_002.*"):
        p.unlink()
    monkeypatch.delenv("FAKE_ROCKSTAR_FAIL")
    ctx, out = run_all(tiny)
    assert out["finalise"]["state"] == "done"
    assert ctx.ledger.get(RUN, "output_003")["info"]["rockstar_linked"] is False
    assert "rockstar_linked" not in ctx.ledger.get(RUN, "output_004")["info"]
    info = out["finalise"]["info"]  # the trees start at the unlinked output: 3, 4 and 5 of the 6
    assert info["tree_first_output"] == 3 and info["tree_scales"] == 3 and info["hlists"] == 3
    # no accretion group at the unlinked output; the history of the main branches starts again there
    has = {k: any(g.path.startswith("accretion/") for g in store.read(ctx.layout.products / f"out_{k:03d}.h5")[1])
           for k in range(1, 6)}
    assert has == {1: False, 2: True, 3: False, 4: True, 5: True}
    assert all("accretion_history_reset" not in ctx.ledger.get(RUN, f"output_{k:03d}")["info"] for k in range(1, 6))
    last = {g.path: g for g in store.read(ctx.layout.products / "out_005.h5")[1]}
    assert last["accretion_dyn/200m"].attrs["output_previous"] == 3  # the branches reach back to the unlinked output


def test_an_empty_halo_file_of_the_previous_output_runs_rockstar_unlinked(tiny, monkeypatch):
    """c00, c08, c17 L1334_N0315 (2026-12-04): one of the binary halo files of the output before is empty."""
    monkeypatch.setenv("FAKE_ROCKSTAR_FAIL", "3")
    ctx, out = run_all(tiny)
    (ctx.layout.rockstar / "halos_002.1.bin").write_bytes(b"")
    monkeypatch.delenv("FAKE_ROCKSTAR_FAIL")
    ctx, out = run_all(tiny)
    assert out["finalise"]["state"] == "done"
    assert ctx.ledger.get(RUN, "output_003")["info"]["rockstar_linked"] is False


def test_a_failed_output_is_tried_again_after_a_wait(tiny, monkeypatch):
    """Rockstar stops on a network IO failure once (L1334 runs, 2026-12-01): the output is analysed again (R22)."""
    from prod_dmo_nbody.stages import nbody as nbody_mod

    calls, rockstar = [], Nbody.rockstar

    def flaky(self, k):
        calls.append(k)
        if k == 2 and calls.count(2) == 1:
            raise RuntimeError("Rockstar stopped on '[Warning] Network IO Failure'")
        return rockstar(self, k)

    monkeypatch.setattr(nbody_mod.Nbody, "rockstar", flaky)
    ctx, out = run_all(tiny, pace=dataclasses.replace(FAST, io_wait_s=(0.01,)))
    assert out["finalise"]["state"] == "done"
    assert calls.count(2) == 2 and ctx.ledger.get(RUN, "output_002")["attempts"] == 2


def test_wait_survives_a_failed_close_of_the_log(tmp_path):
    from prod_dmo_nbody import codes

    proc = codes.spawn([sys.executable, "-c", "pass"], tmp_path, tmp_path / "log")

    class Broken:
        def close(self):
            raise OSError(121, "Remote I/O error")

    proc._pdn_log.close()
    proc._pdn_log = Broken()
    assert codes.wait(proc) == 0
    assert codes.io_error("TERMINATE: my_fread failed") == "my_fread" and codes.io_error("all fine") is None


def test_an_output_lost_before_a_resume_fails_the_next_one_before_rockstar(tiny):
    """R21 (c00, c03 L1334_N0315, 2026-12-03): output 3 was never analysed and its snapshot is gone, while the
    restart files are past it; output 4 is written after the resume and must not reach Rockstar."""
    ctx = tiny.ctx()
    run_all(tiny, ctx, stages=("setup",))
    nb = Nbody(ctx, tiny.codes, chunk=2, pace=FAST)
    nb.prepare()
    for k in range(3):
        ctx.ledger.finish(RUN, f"output_{k:03d}", "done")
    from prod_dmo_nbody.io.snapshots import write_snapshot
    write_snapshot(nb.snapdir(4), 4, 0.5, 100.0, 1e10, np.zeros((8, 3)), np.zeros((8, 3)), np.arange(8), 2, 0.3, 0.7)
    (ctx.layout.logs / "gadget.p001.log").write_text(
        "SNAPSHOT: writing snapshot file #4 @ time 0.5 ...\nSNAPSHOT: done with writing snapshot.\n")
    assert nb.pending() == ([4], [])
    assert nb.lost_before(4, [4]) == [3]
    nb.analyse_pending()
    assert nb.failed() == {4: "outputs [3] before 4 were never analysed and their snapshots are gone: the restart "
                              "files are past them (R21); start the run again from older restart files or from its "
                              "initial conditions"}
    assert nb.on_disk() == {4}  # kept, as for any failed output
