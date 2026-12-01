"""A stand-in for GADGET-4 in the pipeline tests (ported from the feasibility study's tests/fake_gadget.py).

    python fake_gadget.py param.txt [1]      # 1: continue from OutputDir/restartfiles

It reads the parameter file, steps in ln a (one step every FAKE_STEP_S seconds) and writes, like GADGET-4,
multi-file HDF5 snapshots ``OutputDir/snapdir_NNN/snapshot_NNN.i.hdf5`` of NSample^3 particles, numbered on from
its restart files: a lattice displaced by D(a) times a fixed Gaussian displacement field (the Zel'dovich
approximation), so that the large scales grow as linear theory, and the log lines the nbody stage reads:
"SNAPSHOT: writing snapshot file #k @ time a", "SNAPSHOT: done with writing snapshot", "stop-file detected",
"reaching time-limit", "Final time=... Simulation ends".
It reads the stop file every FAKE_SYNC_EVERY steps, stops at 0.85 TimeLimitCPU, and writes its restart files
on every stop, and one mass shell (mapsdir_NNN) per output after the first.
FAKE_SKIP=<a> drops the output at that a; FAKE_CRASH_AFTER=<k> exits 1 after snapshot k; FAKE_STALL_AFTER=<k>
keeps the displacement of snapshot k in the snapshots after it, as a run whose structure stops growing;
FAKE_HANG_ON_RESUME=1 loads its restart files and then hangs without a step, as GADGET-4 did on /bettik;
FAKE_CRASH_ONCE=<file> makes FAKE_CRASH_AFTER crash only while <file> does not exist (it creates it), with
FAKE_CRASH_MSG as its last words, as a transient fault of /bettik;
FAKE_FILES=<n> writes n files per snapshot whatever NumFilesPerSnapshot says.
FAKE_NODE_SCRATCH=<dir0>:<dir1>:... and FAKE_CORES=<cores per node> play a run on several nodes as GADGET-4 does
(``main.cc``, ``allvars.cc``): the last rank of each island of a node is a listener (NUMBER_OF_MPI_LISTENERS_PER_NODE
islands, 1 unless the Config.sh beside the parameter file sets it), an island above 64 ranks ends the run, the files
are capped at the compute ranks, and file i goes to ``<dir_j>/<run>/snapdir_NNN``, j the node of its first writing
compute rank, as GADGET-4 writes to node-local disks.
"""

import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.io.snapshots import snapshot_dir, write_snapshot, writer_node

param = {}
for line in Path(sys.argv[1]).read_text().splitlines():
    parts = line.split("%", 1)[0].split()
    if len(parts) >= 2:
        param[parts[0]] = parts[1]
out = Path(param["OutputDir"])
restart = out / "restartfiles"
state = {"a": None, "n_snap": 0}
if len(sys.argv) > 2 and sys.argv[2] == "1":
    state = json.loads((restart / "state.json").read_text())
    if os.environ.get("FAKE_HANG_ON_RESUME") == "1":
        print("RESTART: load done", flush=True)
        while True:
            time.sleep(60)
a_list = [float(x) for x in Path(param["OutputListFilename"]).read_text().split()]
step = float(param["MaxSizeTimestep"])
limit = 0.85 * float(param["TimeLimitCPU"])
a_max = float(param.get("TimeMax", 1.0))
box, n, n_files = float(param["BoxSize"]), int(param["NSample"]), int(param["NumFilesPerSnapshot"])
omega_m, h = float(param["Omega0"]), float(param["HubbleParam"])
step_s = float(os.environ.get("FAKE_STEP_S", "0.002"))
sync_every = int(os.environ.get("FAKE_SYNC_EVERY", "1"))
skip = float(os.environ["FAKE_SKIP"]) if os.environ.get("FAKE_SKIP") else None
crash = int(os.environ["FAKE_CRASH_AFTER"]) if os.environ.get("FAKE_CRASH_AFTER") else None
node_dirs = os.environ["FAKE_NODE_SCRATCH"].split(os.pathsep) if os.environ.get("FAKE_NODE_SCRATCH") else None
stall = int(os.environ["FAKE_STALL_AFTER"]) if os.environ.get("FAKE_STALL_AFTER") else None
n_files = int(os.environ.get("FAKE_FILES", n_files))
if node_dirs:
    cfg = Path(sys.argv[1]).parent / "Config.sh"
    opts = dict(x.split("=", 1) for x in cfg.read_text().split() if "=" in x) if cfg.exists() else {}
    islands = int(opts.get("NUMBER_OF_MPI_LISTENERS_PER_NODE", 1))
    cores = int(os.environ["FAKE_CORES"])
    if -(-cores // islands) > 64:
        print(f"We have shared memory islands with {-(-cores // islands)} MPI ranks, which is larger than  "
              "MAX_NUMBER_OF_RANKS_WITH_SHARED_MEMORY=64", flush=True)
        sys.exit(1)
    compute = cores - islands
    if compute * len(node_dirs) < n_files:
        print(f"WARNING: Number of processors less than 'NumFilesPerSnapshot={n_files}' - reducing this to "
              f"NumFilesPerSnapshot={compute * len(node_dirs)}", flush=True)
        n_files = compute * len(node_dirs)


def displacement(seed=7, rms_cells=0.2):
    """Return the lattice and a Gaussian displacement field, of rms `rms_cells` cells, smooth above 4 cells."""
    f = np.fft.fftfreq(n) * n
    kx, ky, kz = np.meshgrid(f, f, np.fft.rfftfreq(n) * n, indexing="ij")
    k2 = kx**2 + ky**2 + kz**2
    k2[0, 0, 0] = 1.0
    dk = np.fft.rfftn(np.random.default_rng(seed).standard_normal((n, n, n))) * np.exp(-k2 / (n / 4.0) ** 2) / k2
    psi = np.stack([np.fft.irfftn(1j * kk * dk, s=(n, n, n)) for kk in (kx, ky, kz)], axis=-1).reshape(-1, 3)
    psi *= rms_cells * (box / n) / psi.std()
    i = np.arange(n)
    q = np.stack(np.meshgrid(i, i, i, indexing="ij"), axis=-1).reshape(-1, 3) * (box / n)
    return q, psi


lattice, psi = displacement()
t0 = time.time()


def snapshot(a):
    k = state["n_snap"]
    state["n_snap"] += 1
    if skip is not None and abs(a - skip) < 1e-6:
        return
    print(f"\nSNAPSHOT: writing snapshot file #{k} @ time {a:g} ... ", flush=True)
    d = snapshot_dir(out, k)
    d.mkdir(parents=True, exist_ok=True)  # GADGET-4's rank 0: mkdir, an existing directory or link is fine
    growth = float(cosmology.growth_factor(a, omega_m))
    if stall is not None and k == stall:
        state["stall_d"] = growth  # kept in the restart files
    if stall is not None and k > stall:
        growth = state["stall_d"]
    pos = lattice + growth * psi
    paths = write_snapshot(d, k, a, box, cosmology.particle_mass(box, n, omega_m), pos, np.zeros_like(pos),
                           np.arange(n**3), n_files, omega_m, h)
    if node_dirs:  # each file to the disk of the node that writes it
        for i, p in enumerate(paths):
            node = writer_node(i, n_files, compute * len(node_dirs), compute)
            dest = Path(node_dirs[node]) / out.name / d.name
            dest.mkdir(parents=True, exist_ok=True)
            if dest.resolve() != p.parent.resolve():
                p.replace(dest / p.name)
    print("SNAPSHOT: done with writing snapshot.  Took 0.1 sec", flush=True)
    if "LightConeMassMapsNside" in param and k >= 1:  # one mass shell completed per output
        maps = out / f"mapsdir_{k - 1:03d}"
        maps.mkdir(exist_ok=True)
        (maps / f"maps_{k - 1:03d}.0.hdf5").write_bytes(b"shell")
    once = os.environ.get("FAKE_CRASH_ONCE")
    if crash is not None and k == crash and not (once and Path(once).exists()):
        if once:
            Path(once).touch()
        print(f"TERMINATE: {os.environ.get('FAKE_CRASH_MSG', 'fake crash')}", flush=True)
        sys.exit(1)


def save():
    restart.mkdir(parents=True, exist_ok=True)
    (restart / "state.json").write_text(json.dumps(state))


if state["a"] is None:
    state["a"] = a_list[0]
    snapshot(a_list[0])
nstep = 0
while True:
    a_old = state["a"]
    a_new = min(a_max, a_old * math.exp(step))
    for a in a_list:
        if a_old < a <= a_new + 1e-12:
            snapshot(a)
    state["a"] = a_new
    nstep += 1
    time.sleep(step_s)
    if a_new >= a_max - 1e-12:
        print(f"\nFinal time={a_max:g} reached. Simulation ends.", flush=True)
        save()
        break
    if nstep % sync_every == 0:
        if (out / "stop").exists():
            print("stop-file detected. stopping.", flush=True)
            save()
            break
        if time.time() - t0 > limit:
            print("reaching time-limit. stopping.", flush=True)
            save()
            break
print("endrun called, calling MPI_Finalize()\nbye!", flush=True)
