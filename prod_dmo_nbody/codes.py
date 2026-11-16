"""Launching GADGET-4 and Rockstar, reading GADGET-4's log, and ending every code of a job on a signal.

GADGET-4 says in its log when a snapshot starts and ends (``snap_io.cc``) and why it stopped
(``run.cc``): the stop file, the time limit or ``TimeMax``.
:func:`completed` and :func:`stop_reason` read those lines; the nbody stage needs nothing else from the code.
Rockstar runs as a server and its clients (:func:`run_rockstar`), the server writing ``auto-rockstar.cfg``
for the clients once it listens; on several nodes, one client process starts on each node and forks there.
:func:`run_checked` runs a program of this package on the nodes of a job (:mod:`prod_dmo_nbody.nodeops`,
:mod:`prod_dmo_nbody.stages.analyse`).

Every code starts in its own process group through :func:`spawn`, so that :func:`terminate_all` ends
``mpirun`` with all its ranks when the job receives SIGTERM (OAR, at the walltime) or SIGUSR2 (OAR's
checkpoint signal, sent 300 s before).
"""

import os
import re
import signal
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

from prod_dmo_nbody import timing

WRITING = re.compile(r"SNAPSHOT: writing snapshot file #(\d+) @ time")
DONE = "SNAPSHOT: done with writing snapshot"
STOPS = {"Simulation ends": "ended", "stop-file detected": "stop-file", "reaching time-limit": "time-limit"}
"""GADGET-4's last words and what they mean."""

_CHILDREN = set()


def completed(logs):
    """Return the numbers of the snapshots whose writing finished, over the GADGET-4 logs `logs`."""
    done, current = set(), None
    for log in logs:
        log = Path(log)
        if not log.exists():
            continue
        for line in log.read_text(errors="replace").splitlines():
            m = WRITING.search(line)
            if m:
                current = int(m.group(1))
            elif DONE in line and current is not None:
                done.add(current)
                current = None
    return done


def stop_reason(text):
    """Return why GADGET-4 stopped from the text of its log: ended, stop-file, time-limit, or None."""
    for key, reason in STOPS.items():
        if key in text:
            return reason
    return None


@dataclass(frozen=True)
class Codes:
    """The command prefixes of the codes: launcher and executable (or a stand-in in the tests).

    `nodes` is the :class:`~prod_dmo_nbody.nodes.Launcher` of a run on several nodes, None on one node.
    """

    gadget: tuple
    rockstar: tuple
    nodes: object = None

    def gadget_cmd(self, param, resume):
        """Return the GADGET-4 command line; ``1`` continues from the restart files."""
        return [*map(str, self.gadget), str(param), *(["1"] if resume else [])]


def mpi_prefix(mpirun, ranks, exe, extra=()):
    """Return the command prefix that starts `exe` on `ranks` MPI ranks with the launcher `mpirun`."""
    return (str(mpirun), "-np", str(int(ranks)), *map(str, extra), str(exe))


def spawn(cmd, cwd, log, report=None, env=None):
    """Start `cmd` in `cwd`, in a new process group, output to `log`; return the Popen.

    With `report`, the command runs under ``time -v`` writing there.
    """
    full = timing.wrap(cmd, report) if report else [str(c) for c in cmd]
    fh = open(log, "w")  # noqa: SIM115  (closed by wait)
    proc = subprocess.Popen(full, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, env=env, start_new_session=True)
    proc._pdn_log = fh
    _CHILDREN.add(proc)
    return proc


def wait(proc):
    """Wait for a process started by :func:`spawn` and return its exit status."""
    rc = proc.wait()
    proc._pdn_log.close()
    _CHILDREN.discard(proc)
    return rc


def terminate_all(grace_s=30.0):
    """Send SIGTERM to the process group of every code still running, then SIGKILL after `grace_s` seconds."""
    procs = [p for p in _CHILDREN if p.poll() is None]
    for p in procs:
        try:
            os.killpg(p.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    t_end = time.time() + grace_s
    for p in procs:
        try:
            p.wait(timeout=max(0.0, t_end - time.time()))
        except subprocess.TimeoutExpired:
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            p.wait()
    for p in list(_CHILDREN):
        wait(p)
    return len(procs)


def run_checked(cmd, cwd, log, what):
    """Run `cmd` in `cwd` with its output to `log`; raise RuntimeError naming `what` and the log if it fails."""
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    rc = wait(spawn(cmd, cwd, log))
    if rc:
        tail = " | ".join(Path(log).read_text(errors="replace").strip().splitlines()[-3:])
        raise RuntimeError(f"{what} failed (exit {rc}); see {log}: {tail}")


def run_rockstar(codes, cfg, outbase, logs, poll_s=0.5):
    """Run the Rockstar server on `cfg` and its clients; return their ``time -v`` reports.

    With ``codes.nodes``, the clients start once on each node of the job (forking their readers and
    writers there), unbound; the server stays on this node.
    Raise RuntimeError if the server stops before writing ``auto-rockstar.cfg`` or if either ends with an
    error, naming the log to read.
    """
    outbase, logs = Path(outbase), Path(logs)
    outbase.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)
    auto = outbase / "auto-rockstar.cfg"
    auto.unlink(missing_ok=True)
    server = spawn([*codes.rockstar, "-c", cfg], outbase, logs / "rockstar_server.log", logs / "rockstar_server.time")
    while not auto.exists():
        if server.poll() is not None:
            wait(server)
            raise RuntimeError(f"the Rockstar server stopped before writing {auto}; see {logs / 'rockstar_server.log'}")
        time.sleep(poll_s)
    client_cmd = [*codes.rockstar, "-c", auto]
    if codes.nodes is not None:
        client_cmd = codes.nodes.command(client_cmd)
    client = spawn(client_cmd, outbase, logs / "rockstar_clients.log",
                   logs / "rockstar_clients.time")
    rc_client = wait(client)
    rc_server = wait(server)
    if rc_client or rc_server:
        raise RuntimeError(f"Rockstar failed (clients exit {rc_client}, server exit {rc_server}); "
                           f"see {logs / 'rockstar_clients.log'} and {logs / 'rockstar_server.log'}")
    return {"clients": timing.report(logs / "rockstar_clients.time"),
            "server": timing.report(logs / "rockstar_server.time")}
