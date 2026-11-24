"""Timing, provenance, the launching of the codes, their builds and the reading of GADGET-4's log."""

import re
import sys
import time

import pytest
from conftest import FAKES

from prod_dmo_nbody import build, codes, provenance, timing

TIME_V = """\tCommand being timed: "sleep 1"
\tUser time (seconds): 1.50
\tSystem time (seconds): 0.25
\tPercent of CPU this job got: 98%
\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:02:03.5
\tMaximum resident set size (kbytes): 2048
\tExit status: 0
"""


def test_time_v_report(tmp_path, monkeypatch):
    rep = timing.parse_time_v(TIME_V)
    assert rep == {"user_time_s": 1.5, "system_time_s": 0.25, "cpu_percent": 98.0, "wall_time_s": 3723.5,
                   "max_rss_kb": 2048.0, "exit_status": 0.0, "cpu_time_s": 1.75}
    assert timing.seconds("2:03") == 123.0 and timing.report(tmp_path / "none") == {}
    rep = timing.timed([sys.executable, "-c", "import sys; print('hi'); sys.exit(3)"], tmp_path, tmp_path / "a.log")
    assert rep["returncode"] == 3 and rep["exit_status"] == 3.0 and (tmp_path / "a.log").read_text() == "hi\n"
    monkeypatch.setattr(timing.shutil, "which", lambda name: None)
    assert timing.wrap(["ls", 1], "r") == ["ls", "1"]
    rep = timing.timed(["true"], tmp_path, tmp_path / "b.log")
    assert rep["returncode"] == 0 and "wall_time_s" not in rep


def test_provenance(tmp_path, monkeypatch):
    assert re.match(r"^[0-9a-f]{40}(-dirty|-deployed)?$", provenance.git_hash())  # -deployed on the cluster
    assert provenance.git_hash(tmp_path) == "unknown"
    (tmp_path / "DEPLOYED_FROM").write_text("abc123 2026-11-15\n")
    assert provenance.git_hash(tmp_path) == "abc123-deployed"
    (tmp_path / ".git").mkdir()
    monkeypatch.setenv("GIT_CEILING_DIRECTORIES", str(tmp_path.parent))
    assert provenance.git_hash(tmp_path) == "unknown"
    assert provenance.job_id({"OAR_JOB_ID": "17"}) == "17" and provenance.job_id({"SLURM_JOB_ID": "9"}) == "9"
    assert provenance.job_id({}) is None
    assert set(provenance.host()) == {"hostname", "cpu_model", "cores", "mem_total_gib", "job_id"}
    assert set(provenance.stamp()) == {"package_version", "git_hash", "hostname", "pid", "job_id", "time"}


def test_gadget_log(tmp_path):
    a, b = tmp_path / "gadget.p001.log", tmp_path / "gadget.p002.log"
    a.write_text("SNAPSHOT: writing snapshot file #0 @ time 0.02 ...\nSNAPSHOT: done with writing snapshot.\n"
                 "SNAPSHOT: writing snapshot file #1 @ time 0.1 ...\nstop-file detected. stopping.\n")
    b.write_text("SNAPSHOT: writing snapshot file #1 @ time 0.1 ...\nSNAPSHOT: done with writing snapshot.\n"
                 "\nFinal time=1 reached. Simulation ends.\n")
    assert codes.completed([a]) == {0} and codes.completed([a, b, tmp_path / "none"]) == {0, 1}
    assert codes.stop_reason(a.read_text()) == "stop-file" and codes.stop_reason(b.read_text()) == "ended"
    assert codes.stop_reason("reaching time-limit. stopping.") == "time-limit" and codes.stop_reason("") is None
    c = codes.Codes(gadget=codes.mpi_prefix("mpirun", 8, "/b/Gadget4", ("--bind-to", "none")), rockstar=("r",))
    assert c.gadget_cmd("p.txt", False) == ["mpirun", "-np", "8", "--bind-to", "none", "/b/Gadget4", "p.txt"]
    assert c.gadget_cmd("p.txt", True)[-2:] == ["p.txt", "1"]


def test_terminate_all_ends_the_process_group(tmp_path):
    p = codes.spawn(["sh", "-c", "sleep 30 & sleep 30; wait"], tmp_path, tmp_path / "s.log")
    time.sleep(0.2)
    t0 = time.time()
    assert codes.terminate_all(grace_s=5.0) == 1
    assert time.time() - t0 < 5.0 and p.returncode is not None and codes.terminate_all() == 0
    q = codes.spawn(["sh", "-c", "trap '' TERM; sleep 30"], tmp_path, tmp_path / "t.log")
    time.sleep(0.2)
    assert codes.terminate_all(grace_s=0.3) == 1 and q.returncode == -9


def test_run_rockstar_refusals(tmp_path):
    srv = codes.Codes(gadget=(), rockstar=("sh", "-c", "exit 4", "x"))
    with pytest.raises(RuntimeError, match="the Rockstar server stopped before writing .*auto-rockstar.cfg"):
        codes.run_rockstar(srv, "cfg", tmp_path / "rs", tmp_path / "logs", poll_s=0.01)
    script = 'if [ "$(basename "$2")" = auto-rockstar.cfg ]; then exit 1; fi; touch auto-rockstar.cfg'
    cli = codes.Codes(gadget=(), rockstar=("sh", "-c", script, "x"))
    with pytest.raises(RuntimeError, match=r"Rockstar failed \(clients exit 1, server exit (0|-15)\)"):
        codes.run_rockstar(cli, "cfg", tmp_path / "rs", tmp_path / "logs", poll_s=0.01)


def test_run_rockstar_stops_on_a_client_gone(tmp_path):
    """A reader that dies leaves the server and the other clients waiting for ever (job 1718867): the line
    Rockstar prints then stops both within a poll."""
    script = ('if [ "$(basename "$2")" = auto-rockstar.cfg ]; then sleep 60; fi; touch auto-rockstar.cfg; '
              'echo "[Warning] Network IO Failure (PID 7): Connection reset by peer"; sleep 60')
    hang = codes.Codes(gadget=(), rockstar=("sh", "-c", script, "x"))
    t0 = time.time()
    with pytest.raises(RuntimeError, match=r"Rockstar stopped on '\[Warning\] Network IO Failure \(PID 7\): "
                                           r"Connection reset by peer'; see .*rockstar_clients.log"):
        codes.run_rockstar(hang, "cfg", tmp_path / "rs", tmp_path / "logs", poll_s=0.01)
    assert time.time() - t0 < 30.0 and not codes._CHILDREN


def test_builds(tmp_path):
    cfg = "LEAN\nPMGRID=32\n"
    d = build.gadget_dir(tmp_path, cfg)
    assert d.name.startswith("gadget4-") and len(d.name) == 20 and build.gadget_exe(tmp_path, cfg) == d / "Gadget4"
    assert build.rockstar_exe(tmp_path) == tmp_path / "rockstar-galaxies" / "rockstar-galaxies"
    assert build.ctrees_dir(tmp_path) == tmp_path / "consistent-trees"
    with pytest.raises(FileNotFoundError, match="Gadget4 is missing: build it with nbody/gadget4/build.sh"):
        build.require(d / "Gadget4", "gadget4/build.sh")
    script = tmp_path / "b.sh"
    script.write_text('echo built >> "$1/count"; touch "$1/Gadget4"\n')
    assert build.build_gadget(tmp_path, cfg, script) == d / "Gadget4"
    assert build.build_gadget(tmp_path, cfg, script) == d / "Gadget4"
    assert (d / "count").read_text() == "built\n" and (d / "Config.sh").read_text() == cfg
    bad = tmp_path / "bad.sh"
    bad.write_text("echo compiler error; exit 2\n")
    with pytest.raises(RuntimeError, match=r"(?s)the GADGET-4 build in .* failed \(exit 2\).*compiler error"):
        build.build_gadget(tmp_path, cfg + "NGENIC=16\n", bad)
    assert build.require(FAKES, "x") == FAKES


def test_two_jobs_of_one_configuration_build_it_once(tmp_path):
    """Two processes start the same build at once (the corner runs of C8, OAR 1748064 and 1748066): one builds."""
    import subprocess as sp
    import sys

    cfg = "LEAN\nPMGRID=64\n"
    script = tmp_path / "slow.sh"
    script.write_text('echo built >> "$1/count"; sleep 2; touch "$1/Gadget4"\n')
    code = (f"from prod_dmo_nbody import build; print(build.build_gadget({str(tmp_path)!r}, {cfg!r}, "
            f"{str(script)!r}))")
    procs = [sp.Popen([sys.executable, "-c", code], stdout=sp.PIPE, text=True) for _ in range(2)]
    outs = [p.communicate(timeout=120)[0].strip() for p in procs]
    d = build.gadget_dir(tmp_path, cfg)
    assert outs == [str(d / "Gadget4")] * 2 and (d / "count").read_text() == "built\n"
