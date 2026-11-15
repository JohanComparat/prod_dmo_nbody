"""A stand-in for GADGET-4 in the pipeline tests (ported from the feasibility study's tests/fake_gadget.py).

    python fake_gadget.py param.txt [1]      # 1: continue from OutputDir/restartfiles

It reads the parameter file, steps in ln a (one step every FAKE_STEP_S seconds) and writes, like GADGET-4,
multi-file HDF5 snapshots ``OutputDir/snapdir_NNN/snapshot_NNN.i.hdf5`` of NSample^3 particles placed at
random, numbered on from its restart files, and the log lines the nbody stage reads: "SNAPSHOT: writing
snapshot file #k @ time a", "SNAPSHOT: done with writing snapshot", "stop-file detected", "reaching
time-limit", "Final time=... Simulation ends".
It reads the stop file every FAKE_SYNC_EVERY steps, stops at 0.85 TimeLimitCPU, and writes its restart files
on every stop, and one mass shell (mapsdir_NNN) per output after the first.
FAKE_SKIP=<a> drops the output at that a; FAKE_CRASH_AFTER=<k> exits 1 after snapshot k.
"""

import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.io.snapshots import snapshot_dir, write_snapshot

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
t0 = time.time()


def snapshot(a):
    k = state["n_snap"]
    state["n_snap"] += 1
    if skip is not None and abs(a - skip) < 1e-6:
        return
    print(f"\nSNAPSHOT: writing snapshot file #{k} @ time {a:g} ... ", flush=True)
    d = snapshot_dir(out, k)
    d.mkdir(parents=True, exist_ok=True)  # GADGET-4's rank 0: mkdir, an existing directory or link is fine
    rng = np.random.default_rng(1000 + k)
    pos = rng.uniform(0.0, box, (n**3, 3))
    write_snapshot(d, k, a, box, cosmology.particle_mass(box, n, omega_m), pos, np.zeros_like(pos),
                   np.arange(n**3), n_files, omega_m, h)
    print("SNAPSHOT: done with writing snapshot.  Took 0.1 sec", flush=True)
    if "LightConeMassMapsNside" in param and k >= 1:  # one mass shell completed per output
        maps = out / f"mapsdir_{k - 1:03d}"
        maps.mkdir(exist_ok=True)
        (maps / f"maps_{k - 1:03d}.0.hdf5").write_bytes(b"shell")
    if crash is not None and k == crash:
        print("TERMINATE: fake crash", flush=True)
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
