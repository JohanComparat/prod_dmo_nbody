"""Launching GADGET-4, PKDGRAV3 and Rockstar, reading their logs, and ending every code of a job on a signal.

GADGET-4 says in its log when a snapshot starts and ends (``snap_io.cc``) and why it stopped
(``run.cc``): the stop file, the time limit or ``TimeMax``.
:func:`completed` and :func:`stop_reason` read those lines; the nbody stage needs nothing else from the code.
PKDGRAV3 says when an output and a checkpoint are written, and why it stopped early (the ``STOP`` file, its wall
time); :func:`pkdgrav_written`, :func:`pkdgrav_checkpoints` and :func:`pkdgrav_stop_reason` read those lines.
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
import sys
import time
from dataclasses import dataclass
from pathlib import Path

from prod_dmo_nbody import timing

WRITING = re.compile(r"SNAPSHOT: writing snapshot file #(\d+) @ time")
DONE = "SNAPSHOT: done with writing snapshot"
STOPS = {"Simulation ends": "ended", "stop-file detected": "stop-file", "reaching time-limit": "time-limit"}
"""GADGET-4's last words and what they mean."""

IO_ERRORS = ("Remote I/O error", "Input/output error", "my_fwrite", "my_fread", "my_H5Fcreate", "my_H5Fopen",
             "Network IO Failure")
"""Words of a failed read or write of the shared file system in the logs of the codes (/bettik on Kraken, errno 121:
GADGET-4's ``my_fwrite``, ``my_fread`` and ``hdf5_util.cc``, Rockstar's network IO)."""

_CHILDREN = set()


def io_error(text):
    """Return the first words of :data:`IO_ERRORS` found in `text`, or None."""
    return next((w for w in IO_ERRORS if w in text), None)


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


PKD_WRITING = re.compile(r"^Writing (\S+) in HDF5 format")
PKD_WRITTEN = "Output file has been successfully written"
PKD_CHECKPOINT = re.compile(r"^Writing checkpoint for Step: (\d+)")
PKD_CHECKPOINT_DONE = "Checkpoint has been successfully written"
PKD_STOPS = {"User interrupt detected": "stop-file", "RunTime limit exceeded": "time-limit"}
"""PKDGRAV3's words when it stops early (``master.cxx``, ``CheckForOutput``); it says nothing when it ends."""


def pkdgrav_written(logs):
    """Return the paths of the snapshots whose writing finished, over the PKDGRAV3 logs `logs`."""
    done, current = [], None
    for log in logs:
        log = Path(log)
        if not log.exists():
            continue
        for line in log.read_text(errors="replace").splitlines():
            m = PKD_WRITING.search(line)
            if m:
                current = m.group(1)
            elif PKD_WRITTEN in line and current is not None:
                done.append(current)
                current = None
    return done


def pkdgrav_checkpoints(logs):
    """Return the steps of the checkpoints whose writing finished, over the PKDGRAV3 logs `logs`."""
    done, current = [], None
    for log in logs:
        log = Path(log)
        if not log.exists():
            continue
        for line in log.read_text(errors="replace").splitlines():
            m = PKD_CHECKPOINT.search(line)
            if m:
                current = int(m.group(1))
            elif PKD_CHECKPOINT_DONE in line and current is not None:
                done.append(current)
                current = None
    return done


def pkdgrav_stop_reason(text):
    """Return why PKDGRAV3 stopped early from the text of its log: stop-file, time-limit, or None."""
    for key, reason in PKD_STOPS.items():
        if key in text:
            return reason
    return None


@dataclass(frozen=True)
class Codes:
    """The command prefixes of the codes: launcher and executable (or a stand-in in the tests).

    `nodes` is the :class:`~prod_dmo_nbody.nodes.Launcher` of a run on several nodes, None on one node.
    `pkdgrav` is the PKDGRAV3 command prefix (executable and ``-sz <threads>``) of a PKDGRAV3 run.
    """

    gadget: tuple
    rockstar: tuple
    nodes: object = None
    pkdgrav: tuple = ()

    def gadget_cmd(self, param, resume):
        """Return the GADGET-4 command line; ``1`` continues from the restart files."""
        return [*map(str, self.gadget), str(param), *(["1"] if resume else [])]

    def pkdgrav_cmd(self, script):
        """Return the PKDGRAV3 command line: its prefix and the parameter file or the restart script."""
        if not self.pkdgrav:
            raise ValueError("no PKDGRAV3 command: the codes of this run were set up for GADGET-4")
        return [*map(str, self.pkdgrav), str(script)]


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
    try:  # a fault of the shared file system on the close must not end the job (c26, c21 752³, 2026-12-01)
        proc._pdn_log.close()
    except OSError as err:
        print(f"closing the log of {proc.args[0]}: {err}", file=sys.stderr, flush=True)
    _CHILDREN.discard(proc)
    return rc


def terminate_all(grace_s=30.0):
    """Send SIGTERM to the process group of every code still running, then SIGKILL after `grace_s` seconds."""
    n = stop(list(_CHILDREN), grace_s)
    for p in list(_CHILDREN):
        wait(p)
    return n


def stop(procs, grace_s=30.0):
    """Send SIGTERM to the process groups of `procs` still running, then SIGKILL after `grace_s` seconds; return how
    many were running."""
    procs = [p for p in procs if p.poll() is None]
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
    return len(procs)


def run_checked(cmd, cwd, log, what):
    """Run `cmd` in `cwd` with its output to `log`; raise RuntimeError naming `what` and the log if it fails."""
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    rc = wait(spawn(cmd, cwd, log))
    if rc:
        tail = " | ".join(Path(log).read_text(errors="replace").strip().splitlines()[-3:])
        err = RuntimeError(f"{what} failed (exit {rc}); see {log}: {tail}")
        err.returncode = rc
        raise err


ROCKSTAR_FATAL = ("Network IO Failure", "[Error]")
"""Marks of a Rockstar line after which the run never ends: a peer gone (``recv`` returning 0 or less in
``inet/socket.c``, a reader or writer that died) or a fatal error; none appears in the 217 Rockstar logs of the
feasibility study's runs."""


class _Watch:
    """The lines a log has gained since the last look."""

    def __init__(self, path):
        self.path, self.pos = Path(path), 0

    def fatal(self):
        """Return the first new line with a mark of :data:`ROCKSTAR_FATAL`, or None."""
        try:
            with open(self.path, "rb") as fh:
                fh.seek(self.pos)
                chunk = fh.read()
        except FileNotFoundError:
            return None
        cut = chunk.rfind(b"\n") + 1
        self.pos += cut
        for line in chunk[:cut].decode(errors="replace").splitlines():
            if any(m in line for m in ROCKSTAR_FATAL):
                return line.strip()
        return None


def run_rockstar(codes, cfg, outbase, logs, poll_s=0.5):
    """Run the Rockstar server on `cfg` and its clients; return their ``time -v`` reports.

    With ``codes.nodes``, the clients start once on each node of the job (forking their readers and
    writers there), unbound; the server stays on this node.
    Raise RuntimeError if the server stops before writing ``auto-rockstar.cfg``, if either ends with an error, or
    if a log shows a line of :data:`ROCKSTAR_FATAL` (both are then stopped: Rockstar waits for ever on a client
    gone), naming the log to read.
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
    watches = (_Watch(logs / "rockstar_server.log"), _Watch(logs / "rockstar_clients.log"))
    while client.poll() is None or server.poll() is None:
        line = next((x for w in watches if (x := w.fatal())), None)
        if line or client.poll() or server.poll():
            stop((client, server))
            wait(client)
            wait(server)
            why = f"stopped on {line!r}" if line else \
                f"failed (clients exit {client.returncode}, server exit {server.returncode})"
            raise RuntimeError(f"Rockstar {why}; see {logs / 'rockstar_clients.log'} and "
                               f"{logs / 'rockstar_server.log'}")
        time.sleep(poll_s)
    rc_client = wait(client)
    rc_server = wait(server)
    if rc_client or rc_server:
        raise RuntimeError(f"Rockstar failed (clients exit {rc_client}, server exit {rc_server}); "
                           f"see {logs / 'rockstar_clients.log'} and {logs / 'rockstar_server.log'}")
    return {"clients": timing.report(logs / "rockstar_clients.time"),
            "server": timing.report(logs / "rockstar_server.time")}
