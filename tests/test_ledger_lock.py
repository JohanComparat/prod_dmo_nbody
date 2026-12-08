"""The ledger and the run lock."""

import os
import socket
import subprocess
import sys
import time

import pytest

from prod_dmo_nbody.ledger import PENDING, Ledger, output_item
from prod_dmo_nbody.lock import LockHeld, RunLock, owner_string


def test_ledger_records(tmp_path):
    led = Ledger(tmp_path / "ledger")
    assert led.runs() == [] and led.items("r") == {} and led.state("r", "setup") == PENDING
    rec = led.start("r", "setup", note=1)
    assert rec["state"] == "running" and rec["attempts"] == 1 and rec["provenance"]["pid"] == os.getpid()
    rec = led.finish("r", "setup", wall_s=2.0)
    assert rec["state"] == "done" and rec["info"] == {"note": 1, "wall_s": 2.0} and rec["end"]
    assert led.start("r", "setup")["attempts"] == 2
    led.finish("r", output_item(7), "failed", error="x")
    led.finish("r", output_item(3))
    assert output_item(7) == "output_007" and led.get("r", "output_007")["attempts"] == 1
    assert set(led.outputs("r")) == {3, 7} and set(led.outputs("r", "done")) == {3}
    assert led.runs() == ["r"] and list(led.items("r")) == ["output_003", "output_007", "setup"]
    before = led.get("r", "output_003")
    after = led.annotate("r", "output_003", sha256="abc")
    assert after["info"]["sha256"] == "abc" and {k: after[k] for k in ("state", "start", "end", "attempts")} == \
        {k: before[k] for k in ("state", "start", "end", "attempts")}
    with pytest.raises(KeyError, match="r: no record of output_004"):
        led.annotate("r", "output_004", sha256="abc")


def test_ledger_refusals(tmp_path):
    led = Ledger(tmp_path)
    with pytest.raises(ValueError, match="unknown ledger item 'ics'"):
        led.start("r", "ics")
    with pytest.raises(ValueError, match="a record ends in one of done, stopped, failed, failed-gate, not 'running'"):
        led.finish("r", "setup", "running")


def test_lock_take_beat_release(tmp_path):
    path = tmp_path / "run" / ".lock"
    lk = RunLock(path, heartbeat_s=0.05)
    with lk:
        assert lk.owner() == owner_string() and lk.taken_over is None
        old = time.time() - 100
        os.utime(path / "heartbeat", (old, old))
        time.sleep(0.3)
        assert (path / "heartbeat").stat().st_mtime > old + 50
    assert not path.exists()


def test_lock_refuses_a_live_owner_on_this_host(tmp_path):
    path = tmp_path / ".lock"
    holder = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"])
    try:
        with RunLock(path, owner=f"{socket.gethostname()} {holder.pid} 42"):
            with pytest.raises(LockHeld, match=rf"{socket.gethostname()} {holder.pid} 42 holds {path}: this job ends"):
                RunLock(path).acquire()
    finally:
        holder.kill()
        holder.wait()


def test_lock_takes_over_dead_and_stale_owners(tmp_path):
    path = tmp_path / ".lock"
    dead = subprocess.Popen([sys.executable, "-c", "pass"])
    dead.wait()
    path.mkdir()
    (path / "owner").write_text(f"{socket.gethostname()} {dead.pid} -\n")
    with RunLock(path) as lk:
        assert lk.taken_over == f"{socket.gethostname()} {dead.pid} -"
    path.mkdir()
    (path / "owner").write_text("othernode 1 7\n")
    (path / "heartbeat").touch()
    with pytest.raises(LockHeld, match="othernode 1 7 holds"):
        RunLock(path, wait_s=0.0).acquire()
    with pytest.raises(LockHeld, match="othernode 1 7 holds"):
        RunLock(path, wait_s=0.02, poll_s=0.01).acquire()
    old = time.time() - 1000
    os.utime(path / "heartbeat", (old, old))
    with RunLock(path) as lk:
        assert lk.taken_over == "othernode 1 7"
    path.mkdir()
    (path / "owner").write_text("othernode 1 7\n")  # no heartbeat yet: just taken, alive
    with pytest.raises(LockHeld):
        RunLock(path, wait_s=0.0).acquire()
    (path / "owner").unlink()  # an owner that never wrote its name: alive while the lock is fresh
    with pytest.raises(LockHeld, match=" holds "):
        RunLock(path, wait_s=0.0).acquire()
    os.utime(path, (old, old))
    with RunLock(path) as lk:
        assert lk.taken_over == "an owner that never wrote its name"


def test_lock_left_alone_when_taken_by_another(tmp_path):
    path = tmp_path / ".lock"
    lk = RunLock(path, heartbeat_s=0.02).acquire()
    (path / "owner").write_text("othernode 2 -\n")
    time.sleep(0.1)
    lk.release()
    assert (path / "owner").read_text() == "othernode 2 -\n"
    os.utime(path, (0, 0))
    assert not RunLock(path).alive("")
    assert not RunLock(tmp_path / "none").alive("")
