"""Status, the next runs, the local scheduler, the test suite and the setup stage."""

import json
import os
import time

import pytest
from conftest import RUN, fake_solver

from prod_dmo_nbody import sched, status
from prod_dmo_nbody.config import rockstar
from prod_dmo_nbody.ledger import Ledger
from prod_dmo_nbody.stages import setup
from prod_dmo_nbody.suite import spec


def test_status_rows_and_summary(tiny, tmp_path):
    suite = spec.load(tiny.suite_path)
    led = Ledger(tmp_path / "ledger")
    led.finish(RUN, "setup")
    led.start(RUN, "nbody")
    led.finish(RUN, "output_000")
    led.finish(RUN, "output_001", "failed", error="x")
    led.finish("c00_L0100_N0064", "setup", "failed", error="y")
    rows = status.table(suite, led)
    assert [r["state"] for r in rows] == ["running", "pending", "failed"]
    r = rows[0]
    got = (r["setup"], r["nbody"], r["finalise"], r["outputs_done"], r["outputs"])
    assert got == ("done", "running", "pending", 1, 6)
    assert r["failed_outputs"] == [1] and not r["stale"]
    assert status.table(suite, led, now=time.time() + 3600)[0]["stale"]
    hb = tmp_path / "runs" / RUN / ".lock" / "heartbeat"  # a long part: no record, the lock's heartbeat fresh
    hb.parent.mkdir(parents=True)
    hb.touch()
    later = time.time() + 3600
    os.utime(hb, (later - 30, later - 30))
    assert not status.table(suite, led, now=later)[0]["stale"]
    hb.unlink()
    assert status.next_runs(rows) == ["c00_L0100_N0032"] and status.next_runs(rows, "axial") == []
    summ = status.summary(rows)
    assert summ["all"] == {"runs": 3, "done": 0, "outputs_done": 1, "outputs": 18, "core_hours_done": 0.0,
                           "core_hours": 0.0}
    text = status.format_table(rows, only_active=True)
    assert "c00_L0100_N0032" not in text and "failed outputs [1]" in text
    assert "STALE" in status.format_table(status.table(suite, led, now=time.time() + 3600))
    led.finish(RUN, "nbody", "stopped")
    assert status.row(suite, suite["runs"][0], led)["state"] == "in progress"
    led.finish(RUN, "finalise")
    assert status.row(suite, suite["runs"][0], led)["state"] == "done"


def test_local_scheduler(tmp_path):
    loc = sched.get("local")
    script = tmp_path / "job.sh"
    script.write_text('echo "$1 $PDN_WALLTIME_H $FOO"; exit 3\n')
    job = loc.submit(script, ["run1"], name="j", nodes=1, walltime_h=2.5, log=tmp_path / "l" / "j.log",
                     env={"FOO": "x"})
    assert job.state == "ended" and job.exit_status == 3 and job.id == "local-1"
    assert (tmp_path / "l" / "j.log").read_text() == "run1 2.5 x\n"
    job = loc.submit(script, [], name="k", nodes=1, walltime_h=1, log=tmp_path / "k.log", after="local-1")
    assert job.id == "local-2"
    assert [j.name for j in loc.jobs()] == ["j", "k"] and [j.id for j in loc.jobs("k")] == ["local-2"]
    with pytest.raises(ValueError, match="the local scheduler runs one node, not 2"):
        loc.submit(script, [], name="m", nodes=2, walltime_h=1, log=tmp_path / "m.log")
    with pytest.raises(ValueError, match="runs after an ended job only, not 'oar-7'"):
        loc.submit(script, [], name="m", nodes=1, walltime_h=1, log=tmp_path / "m.log", after="oar-7")
    with pytest.raises(ValueError, match="scheduler 'slurm' is not available: local or oar"):
        sched.get("slurm")
    (tmp_path / "cores.sh").write_text('echo "$PDN_CORES_PER_NODE"\n')
    job = loc.submit(tmp_path / "cores.sh", [], name="c", nodes=1, walltime_h=1, log=tmp_path / "c.log", cores=3)
    assert job.exit_status == 0 and (tmp_path / "c.log").read_text() == "3\n"


def test_test_suite():
    base = spec.load()
    t = spec.test_suite(base, every=33)
    assert [r["id"] for r in t["runs"]] == [RUN, "c00_L0100_N0032", "c00_L0100_N0064"]
    assert t["outputs"]["n"] == 6 and t["outputs"]["a"][-1] == base["outputs"]["a"][-1]
    assert t["policies"]["lightcone"]["nside"] == 64 and t["geometries"][0]["eps"] == pytest.approx(156.25)
    assert t["runs"][2]["particle_mass"] == pytest.approx(64**-3 * 1e6 * 0.3089 * 2.775366e11, rel=1e-4)
    assert len(spec.test_suite(base)["outputs"]["a"]) == 132


def test_setup_stage(tiny):
    ctx = tiny.ctx()
    rec = setup.run(ctx, build=False, solver=fake_solver)
    assert rec["state"] == "done" and rec["info"]["sigma8_camb"] == pytest.approx(ctx.cosmo["sigma8"])
    cfg = ctx.layout.config
    assert sorted(p.name for p in cfg.iterdir()) == sorted(
        ["Config.sh", "param.txt", "outputs.txt", "outputs_early.txt", "snapnames.txt", "rockstar.cfg", "run.json"])
    assert f'OUTBASE = "{ctx.layout.rockstar}"' in (cfg / "rockstar.cfg").read_text()
    assert json.loads((ctx.layout.linear / "plin.json").read_text())["camb_version"] == "fake"
    k, pk = setup.read_plin(ctx)
    assert len(k) == 2000 and pk.max() > 0
    assert setup.run(ctx, build=False, solver=None) == rec  # done: skipped
    called = []
    assert setup.linear_tables(ctx, solver=lambda c: called.append(c)) == rec["info"]["sigma8_camb"] and not called

    def wrong(c):
        return fake_solver(dict(c, sigma8=1.01 * c["sigma8"]))

    (ctx.layout.linear / "plin.json").unlink()
    with pytest.raises(ValueError, match="CAMB sigma8 = .* differs from the frozen"):
        setup.run(ctx, build=False, force=True, solver=wrong)
    assert ctx.ledger.state(RUN, "setup") == "failed"


def test_snapshot_cfg():
    text = rockstar.rockstar_cfg(inbase="/o", outbase="/r", snapnames="/c/s.txt", n_snaps=132, n_files=16,
                                 softening=0.01, nodes=1, per_node=4, port=1)
    one = rockstar.snapshot_cfg(text, 5, "/r/names.txt")
    assert "RESTART_SNAP = 5\n" in one and "NUM_SNAPS = 6\n" in one and 'SNAPSHOT_NAMES = "/r/names.txt"' in one
    assert "STARTING_SNAP = 1\n" in one and one.count("NUM_SNAPS") == 1
    with pytest.raises(ValueError, match="snapshot 0 is before the first snapshot with haloes"):
        rockstar.snapshot_cfg(text, 0, "n")
