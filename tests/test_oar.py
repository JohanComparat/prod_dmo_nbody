"""The OAR scheduler and the submission of the jobs of a run, against a fake oarsub and oarstat."""

import json
import shlex
import subprocess
from pathlib import Path

import pytest

from prod_dmo_nbody import cli, sched, site
from prod_dmo_nbody.sched.oar import OAR, walltime
from prod_dmo_nbody.submit import SubmitError, certificate, job_name, submit
from prod_dmo_nbody.suite import spec

KRAKEN = {"HOME": "/home/u", "USER": "u", "PDN_PROJECT": "pr-x"}


class FakeOAR:
    """oarsub gives jobs 100, 101...; oarstat lists the jobs given to it."""

    def __init__(self, listed=None, refuse=False):
        self.calls, self.listed, self.refuse, self.next_id = [], dict(listed or {}), refuse, 100

    def __call__(self, cmd, capture_output, text):
        self.calls.append(cmd)
        if cmd[0] == "oarstat":
            return subprocess.CompletedProcess(cmd, 0, json.dumps(self.listed), "")
        if self.refuse:
            return subprocess.CompletedProcess(cmd, 4, "", "[ADMISSION RULE] unknown project\n")
        jid, self.next_id = self.next_id, self.next_id + 1
        name = cmd[cmd.index("--name") + 1]
        self.listed[str(jid)] = {"id": jid, "name": name, "state": "Waiting", "exit_code": None}
        return subprocess.CompletedProcess(cmd, 0, f"[ADMISSION RULE] ok\nOAR_JOB_ID={jid}\n", "")


def kraken(**extra):
    return site.resolve({**KRAKEN, **extra}, hostname="kraken-cpu")


def test_walltime_and_command_line():
    assert walltime(1.5) == "01:30:00" and walltime(0.01) == "00:01:00" and walltime(48) == "48:00:00"
    with pytest.raises(ValueError, match="a walltime of 0 h"):
        walltime(0)
    oar = OAR(kraken(), run=FakeOAR())
    cmd = oar.command("/r/jobs/run_part.sh", ["c00_L0100_N0016", "--suite", "/d/t y.yaml"], name="pdn_x", nodes=1,
                      walltime_h=1.5, log=Path("/d/logs/pdn_x"), cores=8)
    assert cmd[:6] == ["oarsub", "--project", "pr-x", "--name", "pdn_x", "-l"]
    assert cmd[6] == "/nodes=1/core=8,walltime=01:30:00" and cmd[cmd.index("--checkpoint") + 1] == "300"
    assert cmd[cmd.index("--stdout") + 1] == "/d/logs/pdn_x.%jobid%.out"
    assert cmd[cmd.index("-p") + 1] == "cpumodel='AMD EPYC 9654'" and "-a" not in cmd
    # 8 of 192 cores get 8/192 of the 672 GB: GADGET-4 allocates MaxMemSize per rank at start-up
    assert shlex.split(cmd[-1]) == ["env", "PDN_WALLTIME_H=1.5", "PDN_CORES_PER_NODE=8", "PDN_MEM_PER_NODE_GB=28.0",
                                    "bash", "/r/jobs/run_part.sh", "c00_L0100_N0016", "--suite", "/d/t y.yaml"]
    whole = oar.command("s.sh", [], name="n", nodes=7, walltime_h=48, log="l", after="99")
    assert whole[6] == "/nodes=7,walltime=48:00:00" and whole[-3:-1] == ["-a", "99"]
    assert shlex.split(whole[-1]) == ["env", "PDN_WALLTIME_H=48", "bash", "s.sh"]
    with pytest.raises(ValueError, match="49 h is beyond the longest walltime, 48.0 h"):
        oar.command("s.sh", [], name="n", nodes=1, walltime_h=49, log="l")
    two = oar.command("s.sh", [], name="n", nodes=2, walltime_h=1, log="l", cores=16)
    assert two[6] == "/nodes=2/core=16,walltime=01:00:00" and "PDN_CORES_PER_NODE=16" in two[-1]
    with pytest.raises(ValueError, match="200 cores on a node of 192"):
        oar.command("s.sh", [], name="n", nodes=1, walltime_h=1, log="l", cores=200)
    gpu = OAR(site.resolve(KRAKEN, hostname="kraken-gpu"), gpu=True, run=FakeOAR())
    cmd = gpu.command("s.sh", [], name="n", nodes=1, walltime_h=1, log="l", cores=16)
    assert cmd[-3:-1] == ["-p", "gpumodel='H100'"] and cmd[cmd.index("-l") + 1] == "/nodes=1/gpu=1,walltime=01:00:00"
    assert "PDN_CORES_PER_NODE" not in cmd[-1]
    with pytest.raises(site.SiteError, match="PDN_PROJECT"):
        OAR(site.resolve({"HOME": "/h", "USER": "u", "PDN_DATA": "/d"}, hostname="kraken-cpu", strict=False))


def test_submit_and_list_jobs():
    fake = FakeOAR({"7": {"id": 7, "name": "other", "state": "Running", "exit_code": None},
                    "5": {"id": 5, "name": "old", "state": "Terminated", "exit_code": 0}})
    oar = sched.get("oar", kraken())
    oar._run = fake
    job = oar.submit("s.sh", [], name="pdn_a", nodes=1, walltime_h=1, log="l")
    assert (job.id, job.name, job.state) == ("100", "pdn_a", "waiting")
    assert [(j.id, j.state, j.exit_status) for j in oar.jobs()] == [("5", "ended", 0), ("7", "running", None),
                                                                     ("100", "waiting", None)]
    assert [j.id for j in oar.jobs("pdn_a")] == ["100"] and fake.calls[-1] == ["oarstat", "-u", "-J"]
    oar._run = FakeOAR(refuse=True)
    with pytest.raises(RuntimeError, match=r"oarsub refused job pdn_b \(exit 4\): \[ADMISSION RULE\] unknown project"):
        oar.submit("s.sh", [], name="pdn_b", nodes=1, walltime_h=1, log="l")
    oar._run = lambda cmd, **kw: subprocess.CompletedProcess(cmd, 1, "", "no OAR server")
    with pytest.raises(RuntimeError, match=r"oarstat failed \(exit 1\): no OAR server"):
        oar.jobs()


@pytest.fixture
def tests_suite(tmp_path):
    path = tmp_path / "tests.yaml"
    assert cli.main(["suite", "tests", "--path", str(path), "--every", "33"]) == 0
    return path


def test_submission_rules(tmp_path, tests_suite):
    s = kraken(PDN_DATA=str(tmp_path / "data"))
    fake = FakeOAR()
    oar = OAR(s, run=fake)
    run = "c00_L0100_N0016"
    jobs = submit(run, site=s, scheduler=oar, suite_path=tests_suite, walltime_h=1.5, parts=2, cores=8,
                  extra=["--chunk", "2"])
    assert [j.id for j in jobs] == ["100", "101"] and job_name(run) == "pdn_c00_L0100_N0016"
    first, second = fake.calls[1], fake.calls[2]
    assert "-a" not in first and second[second.index("-a") + 1] == "100"
    body = shlex.split(first[-1])
    assert body[-5:] == [run, "--suite", str(tests_suite.resolve()), "--chunk", "2"] and body[4] == "bash"
    assert (tmp_path / "data" / "logs").is_dir()
    with pytest.raises(SubmitError, match=f"{run}: job 101 is waiting; nothing submitted"):
        submit(run, site=s, scheduler=oar, suite_path=tests_suite, walltime_h=1)
    with pytest.raises(SubmitError, match=r"--next needs one running job and none waiting; found 100 waiting, 101"):
        submit(run, site=s, scheduler=oar, suite_path=tests_suite, walltime_h=1, next_part=True)
    fake.listed["100"]["state"] = "Running"
    del fake.listed["101"]
    (nxt,) = submit(run, site=s, scheduler=oar, suite_path=tests_suite, walltime_h=1, next_part=True, parts=2)
    assert nxt.id == "102" and fake.calls[-1][fake.calls[-1].index("-a") + 1] == "100"
    with pytest.raises(SubmitError, match="3 parts; between 1 and 2 are queued at a time"):
        submit("c00_L0100_N0032", site=s, scheduler=oar, suite_path=tests_suite, walltime_h=1, parts=3)
    dry = submit("c00_L0100_N0032", site=s, scheduler=oar, suite_path=tests_suite, walltime_h=1, parts=2, dry=True)
    assert len(dry) == 2 and dry[1][dry[1].index("-a") + 1] == "<part 1>" and len(fake.calls) == 8


def test_production_runs_need_a_certificate(tmp_path):
    s = kraken(PDN_DATA=str(tmp_path / "data"))
    oar = OAR(s, run=FakeOAR())
    run = "c00_L1334_N0315"
    with pytest.raises(SubmitError, match="the code is at abc-dirty; a production run needs a committed"):
        submit(run, site=s, scheduler=oar, git_hash="abc-dirty")
    with pytest.raises(SubmitError, match=r"no certificate of abc-deployed \(.*certificates/abc.json\)"):
        submit(run, site=s, scheduler=oar, git_hash="abc-deployed")
    cert = certificate(tmp_path / "data", "abc-deployed")
    cert.parent.mkdir(parents=True)
    cert.write_text("{}")
    (job,) = submit(run, site=s, scheduler=oar, git_hash="abc-deployed")
    assert job.id == "100" and oar._run.calls[1][6] == "/nodes=1,walltime=48:00:00"
    with pytest.raises(SubmitError, match=r"c00_L0228_N1568 runs on 2 nodes: no certificate of abc-deployed on several "
                                          r"nodes \(.*certificates/abc.multinode.json\)"):
        submit("c00_L0228_N1568", site=s, scheduler=oar, git_hash="abc-deployed")
    certificate(tmp_path / "data", "abc", multinode=True).write_text("{}")
    (job,) = submit("c00_L0228_N1568", site=s, scheduler=oar, git_hash="abc-deployed")
    assert oar._run.calls[-1][6] == "/nodes=2,walltime=48:00:00"
    with pytest.raises(KeyError):
        submit("c99_L0001_N0001", site=s, scheduler=oar, suite_path=spec.DEFAULT_PATH, git_hash="abc")


def test_dahu_runs_on_four_nodes_for_each_node_of_the_suite(tmp_path):
    """A run of one Kraken node (192 cores) takes four Gold 5318Y nodes of 48 cores on dahu, and so needs the
    certificate on several nodes."""
    s = site.resolve({**KRAKEN, "PDN_DATA": str(tmp_path / "data")}, hostname="dahu")
    oar = OAR(s, run=FakeOAR())
    certificate(tmp_path / "data", "abc").parent.mkdir(parents=True)
    certificate(tmp_path / "data", "abc").write_text("{}")
    with pytest.raises(SubmitError, match=r"c00_L1060_N1008 runs on 4 nodes: no certificate of abc on several nodes"):
        submit("c00_L1060_N1008", site=s, scheduler=oar, git_hash="abc")
    certificate(tmp_path / "data", "abc", multinode=True).write_text("{}")
    submit("c00_L1060_N1008", site=s, scheduler=oar, git_hash="abc")
    cmd = oar._run.calls[-1]
    assert cmd[6] == "/nodes=4,walltime=48:00:00" and cmd[cmd.index("-p") + 1] == "cpumodel='Gold 5318Y'"


def test_submit_command(tmp_path, tests_suite, monkeypatch, capsys):
    for k, v in {"PDN_SITE": "laptop", "PDN_DATA": str(tmp_path / "data")}.items():
        monkeypatch.setenv(k, v)
    fake = FakeOAR()
    monkeypatch.setattr(sched, "get", lambda name, s, gpu=False: OAR(kraken(PDN_DATA=str(tmp_path / "data")),
                                                                       run=fake))
    args = ["submit", "c00_L0100_N0016", "--suite", str(tests_suite), "--walltime-h", "1", "--cores", "8"]
    assert cli.main([*args, "--print", "--run-options", "--chunk 2"]) == 0
    printed = capsys.readouterr().out.strip()
    assert printed.startswith("oarsub --project pr-x --name pdn_c00_L0100_N0016") and len(fake.calls) == 1
    assert cli.main(args) == 0 and capsys.readouterr().out == "pdn_c00_L0100_N0016: job 100 waiting\n"
    assert cli.main(args) == 1
    assert "job 100 is waiting; nothing submitted" in capsys.readouterr().err
