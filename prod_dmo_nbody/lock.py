"""One job per run at a time: a lock directory with its owner and a heartbeat, safe on BeeGFS.

``mkdir`` is atomic on a shared file system where ``flock`` may hold on one node only, so the lock is the
directory ``<run>/.lock`` holding ``owner`` (``<host> <pid> <job>``) and ``heartbeat``, a file the holder
touches every :data:`HEARTBEAT_S` seconds from a thread.
A lock whose owner has ended is taken over:

* an owner on this host is alive while its process is;
* an owner on another host is alive while its heartbeat is younger than :data:`STALE_S` (the compute nodes
  cannot see each other's processes, nor run ``oarstat``);
* a lock without an owner is being taken, and is alive for :data:`FRESH_S` seconds.

A live owner on another host may be the job before this one, killed at its walltime a moment ago; the new
job waits up to ``STALE_S + 120`` seconds for it to go, then refuses.
A live owner on this host is a second job, refused at once.
Ported from the feasibility job script (``oarsub/run.sh``) and its tests (``tests/pipeline/run_series.sh``,
s4, s12, s14).
"""

import os
import shutil
import socket
import threading
import time
from pathlib import Path

from prod_dmo_nbody import provenance

STALE_S = 600.0
HEARTBEAT_S = 60.0
FRESH_S = 60.0
POLL_S = 30.0


class LockHeld(RuntimeError):
    """Another live job holds the lock of the run."""


def owner_string(hostname=None, pid=None, job=None):
    """Return the owner line of this process: ``<host> <pid> <job or ->``."""
    return f"{hostname or socket.gethostname()} {pid or os.getpid()} {job or provenance.job_id() or '-'}"


def _pid_alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:  # alive, another user's
        return True
    return True


class RunLock:
    """The lock directory `path` of one run; a context manager.

    Parameters
    ----------
    path : path-like
        The lock directory.
    stale_s : float
        Age of the heartbeat beyond which an owner on another host is dead.
    heartbeat_s : float
        Period of the heartbeat.
    poll_s : float
        Period of the checks while waiting for an owner on another host.
    wait_s : float, optional
        Longest wait for an owner on another host; ``stale_s + 120`` by default.
    owner : str, optional
        Owner line of this process (:func:`owner_string` by default).
    """

    def __init__(self, path, stale_s=STALE_S, heartbeat_s=HEARTBEAT_S, poll_s=POLL_S, wait_s=None, owner=None,
                 wait_same_host=False):
        self.path = Path(path)
        self.stale_s, self.heartbeat_s, self.poll_s = float(stale_s), float(heartbeat_s), float(poll_s)
        self.wait_s = self.stale_s + 120.0 if wait_s is None else float(wait_s)
        self.wait_same_host = bool(wait_same_host)
        self.me = owner or owner_string()
        self._stop = threading.Event()
        self._thread = None
        self.taken_over = None

    def owner(self):
        """Return the owner line of the lock, or "" if it has none."""
        try:
            return (self.path / "owner").read_text().strip()
        except OSError:
            return ""

    def alive(self, owner):
        """Return True if the owner line `owner` belongs to a live holder (rules in the module docstring)."""
        if not owner:
            try:
                return time.time() - self.path.stat().st_mtime < FRESH_S
            except OSError:
                return False
        host, pid, *_ = owner.split()
        if host == socket.gethostname():
            return int(pid) != os.getpid() and _pid_alive(int(pid))
        hb = self.path / "heartbeat"
        if not hb.exists():
            return True
        return time.time() - hb.stat().st_mtime < self.stale_s

    def acquire(self):
        """Take the lock, waiting for a holder on another host; raise :class:`LockHeld` if a live job keeps it."""
        waited = 0.0
        while True:
            try:
                self.path.mkdir(parents=True)
                break
            except FileExistsError:
                owner = self.owner()
                if not self.alive(owner):
                    self.taken_over = owner or "an owner that never wrote its name"
                    break
                same = owner and owner.split()[0] == socket.gethostname() and not self.wait_same_host
                if same or waited >= self.wait_s:
                    raise LockHeld(f"{owner} holds {self.path}: this job ends "
                                   f"(if that owner is gone for sure: rm -r {self.path})") from None
                time.sleep(self.poll_s)
                waited += self.poll_s
        (self.path / "owner").write_text(self.me + "\n")
        if self.owner() != self.me:  # another job took the stale lock at the same moment
            raise LockHeld(f"{self.owner()} took {self.path} at the same time as this job")
        (self.path / "heartbeat").touch()
        self._stop.clear()
        self._thread = threading.Thread(target=self._beat, daemon=True)
        self._thread.start()
        return self

    def _beat(self):
        while not self._stop.wait(self.heartbeat_s):
            if self.owner() != self.me:
                return
            try:
                (self.path / "heartbeat").touch()
            except OSError:
                return

    def release(self):
        """Stop the heartbeat and remove the lock if this process still owns it."""
        self._stop.set()
        if self._thread is not None:
            self._thread.join()
            self._thread = None
        if self.owner() == self.me:
            shutil.rmtree(self.path, ignore_errors=True)

    def __enter__(self):
        return self.acquire()

    def __exit__(self, *exc):
        self.release()
        return False
