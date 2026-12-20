"""The certificate of a deployed code, with a fake pytest and mpirun."""

import json
import re
import subprocess

import pytest

from prod_dmo_nbody import certify, cli, sched, site
from prod_dmo_nbody.sched.oar import OAR

JUNIT = """<?xml version="1.0"?><testsuites>
<testsuite name="pytest" tests="{t}" failures="{f}" errors="0" skipped="{s}">
<testcase classname="tests.test_a" name="test_one"/>{skip}</testsuite></testsuites>"""


class FakeRun:
    """pytest writes a JUnit report with `failures` and `skipped`; mpirun prints its version."""

    def __init__(self, rc=0, failures=0, skipped=0, report=True):
        self.rc, self.failures, self.skipped, self.report, self.calls = rc, failures, skipped, report, []

    def __call__(self, cmd, cwd=None, capture_output=False, text=False):
        self.calls.append(cmd)
        if cmd[-1] == "--version":
            return subprocess.CompletedProcess(cmd, 0, "mpirun (Open MPI) 5.0.11\n\nReport bugs\n", "")
        if self.report:
            path = next(c for c in cmd if c.startswith("--junitxml=")).split("=", 1)[1]
            skip = '<testcase classname="tests.test_b" name="test_two"><skipped/></testcase>' * self.skipped
            with open(path, "w") as f:
                f.write(JUNIT.format(t=181, f=self.failures, s=self.skipped, skip=skip))
        return subprocess.CompletedProcess(cmd, self.rc)


@pytest.fixture
def laptop(tmp_path):
    codes = tmp_path / "codes"
    (codes / "rockstar-galaxies").mkdir(parents=True)
    (codes / "rockstar-galaxies" / "rockstar-galaxies").write_bytes(b"abc")
    return site.resolve({"HOME": str(tmp_path), "USER": "u", "PDN_DATA": str(tmp_path / "data"),
                         "PDN_CODES": str(codes)}, hostname="laptop")


def test_a_certificate(laptop, tmp_path):
    fake = FakeRun()
    path = certify.certify(laptop, git_hash="0123abc-deployed", run=fake)
    assert path == tmp_path / "data" / "certificates" / "0123abc.json"
    cert = json.loads(path.read_text())
    assert cert["git_hash"] == "0123abc" and cert["tests"] == {"tests": 181, "failures": 0, "errors": 0, "skipped": 0}
    assert cert["environment"]["mpirun"] == "mpirun (Open MPI) 5.0.11" and cert["environment"]["conda_env"] == "dev"
    assert cert["environment"]["packages"]["numpy"] is not None and cert["markers"] == certify.MARKERS
    # sha256 of b"abc"; consistent-trees absent from this PDN_CODES
    assert cert["codes"] == {"rockstar-galaxies": "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
                             "gravitational_consistency": None}
    pytest_cmd = fake.calls[0]
    assert pytest_cmd[1:5] == ["-m", "pytest", "-q", "-rs"]
    assert pytest_cmd[pytest_cmd.index("-m", 2) + 1] == certify.MARKERS


def test_refusals(laptop, tmp_path, monkeypatch):
    with pytest.raises(certify.CertifyError, match="the code is at abc-dirty: only a committed, deployed hash"):
        certify.certify(laptop, git_hash="abc-dirty", run=FakeRun())
    with pytest.raises(certify.CertifyError, match=r"tests failed \(exit 1\): 2 failures, 0 errors of 181"):
        certify.certify(laptop, git_hash="abc", run=FakeRun(rc=1, failures=2))
    with pytest.raises(certify.CertifyError, match=r"1 tests skipped, .*: tests.test_b::test_two"):
        certify.certify(laptop, git_hash="abc", run=FakeRun(skipped=1))
    with pytest.raises(certify.CertifyError, match=r"pytest wrote no report \(exit 4\)"):
        certify.certify(laptop, git_hash="abc", run=FakeRun(rc=4, report=False))
    monkeypatch.setattr(certify.spec, "check", lambda path: ["runs"])
    with pytest.raises(certify.CertifyError, match="differs from the code in: runs"):
        certify.certify(laptop, git_hash="abc", run=FakeRun())
    assert not (tmp_path / "data" / "certificates").exists()


def test_environment_without_mpirun(laptop):
    def missing(cmd, **kw):
        raise FileNotFoundError(cmd[0])

    assert certify.environment(laptop, run=missing)["mpirun"] is None


def test_certify_command(tmp_path, monkeypatch, capsys):
    for k, v in {"PDN_SITE": "laptop", "PDN_DATA": str(tmp_path / "data")}.items():
        monkeypatch.setenv(k, v)
    monkeypatch.setattr(certify, "certify", lambda s, nodes=1: tmp_path / "data" / "certificates" / "h.json")
    assert cli.main(["certify"]) == 0 and capsys.readouterr().out.startswith("certified: ")

    def refuse(s, nodes=1):
        raise certify.CertifyError("tests failed")

    monkeypatch.setattr(certify, "certify", refuse)
    assert cli.main(["certify"]) == 1 and capsys.readouterr().err == "not certified: tests failed\n"
    calls = []

    def fake_oar(cmd, capture_output, text):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0, "OAR_JOB_ID=42\n", "")

    kraken = site.resolve({"HOME": "/h", "USER": "u", "PDN_PROJECT": "pr-x"}, hostname="kraken-cpu")
    monkeypatch.setattr(sched, "get", lambda name, s, gpu=False: OAR(kraken, run=fake_oar))
    assert cli.main(["certify", "--submit", "--cores", "16"]) == 0
    assert capsys.readouterr().out == "pdn_certify: job 42 waiting\n"
    assert calls[0][6] == "/nodes=1/core=16,walltime=01:00:00" and re.search(r"jobs/certify\.sh --nodes 1$",
                                                                               calls[0][-1])
    assert cli.main(["certify", "--submit", "--cores", "16", "--nodes", "2"]) == 0
    assert calls[1][6] == "/nodes=2/core=16,walltime=01:00:00" and calls[1][-1].endswith("certify.sh --nodes 2")
    assert cli.main(["certify", "--submit", "--after", "41"]) == 0
    assert calls[2][calls[2].index("-a") + 1] == "41" and "-a" not in calls[1]


def test_a_certificate_on_two_nodes(laptop, tmp_path):
    nodefile = tmp_path / "nodefile"
    nodefile.write_text("kraken-c3\nkraken-c3\n")
    env = {"OAR_NODEFILE": str(nodefile)}
    with pytest.raises(certify.CertifyError, match=r"a certificate on 2 nodes needs a job on 2 nodes; this job has 1 "
                                                   r"\(kraken-c3\)"):
        certify.certify(laptop, git_hash="abc", run=FakeRun(), nodes=2, env=env)
    with pytest.raises(certify.CertifyError, match=r"this job has 0 \(no node file\)"):
        certify.certify(laptop, git_hash="abc", run=FakeRun(), nodes=2, env={})
    nodefile.write_text("kraken-c3\nkraken-c4\n")
    fake = FakeRun()
    path = certify.certify(laptop, git_hash="abc", run=fake, nodes=2, env=env)
    assert path.name == "abc.multinode.json"
    cert = json.loads(path.read_text())
    assert cert["nodes"] == 2 and cert["hosts"] == ["kraken-c3", "kraken-c4"]
    assert cert["markers"] == certify.MARKERS_NODES
    assert fake.calls[0][fake.calls[0].index("-m", 2) + 1] == "not slow and not gpu and not paper and not emu"
