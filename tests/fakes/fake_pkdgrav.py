"""A stand-in for PKDGRAV3 in the pipeline tests, modelled on fake_gadget.py.

    python fake_pkdgrav.py -sz <threads> run.par       # a new run
    python fake_pkdgrav.py -sz <threads> restart.py    # msr.restore("<checkpoint>", iWallRunTime=...)

It reads the parameter file (a Python script, read with :func:`prod_dmo_nbody.config.pkdgrav.read_params`), steps
through the stages of ``nSteps``/``dRedTo`` from ``dRedFrom`` (one step every FAKE_STEP_S seconds, a uniform in
ln a within a stage) and, like PKDGRAV3, writes its initial conditions as step 0 (``bWriteIC``), an HDF5 snapshot at
the end of every stage at ``achIoPath`` in PKDGRAV3's code units (positions in [-0.5, 0.5) of the box, velocities
in units of the box and of H0 = sqrt(8 pi / 3), IDs from 0, the particle mass in ``classes``), the log lines the
nbody stage reads ("Writing <path> in HDF5 format", "Output file has been successfully written",
"Writing checkpoint for Step: <s>", "Checkpoint has been successfully written", "User interrupt detected.",
"RunTime limit exceeded"), and a HEALPix map (``<name>.<step>.hpb.0``) at each output step below
``dRedshiftLCP``.
The particles are a lattice displaced by D(a) times a fixed Gaussian field (the Zel'dovich approximation), so that
the large scales grow as linear theory.
A ``STOP`` file in the working directory, read at every step, or ``iWallRunTime`` (minutes of FAKE_MINUTE_S
seconds, 60 by default) makes it write a checkpoint (``achCheckpointPath``) and an output at the step reached,
then exit with 0, as PKDGRAV3 does; it says nothing when it ends.
FAKE_CRASH_AFTER=<s> exits 1 after the output of step s.
"""

import ast
import json
import math
import os
import sys
import time
from pathlib import Path

import h5py
import numpy as np

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.config.pkdgrav import read_params
from prod_dmo_nbody.io.pkdgrav import HEALPIX, VELOCITY_UNIT

args = sys.argv[1:]
if args[:1] == ["-sz"]:
    args = args[2:]
script = Path(args[0])
text = script.read_text()
if "msr.restore(" in text:
    call = next(n for n in ast.walk(ast.parse(text))
                if isinstance(n, ast.Call) and getattr(n.func, "attr", "") == "restore")
    chk = Path(ast.literal_eval(call.args[0]))
    state = json.loads(Path(f"{chk}.pkl").read_text())
    state["params"].update({kw.arg: ast.literal_eval(kw.value) for kw in call.keywords})
    print("Restoring from checkpoint", flush=True)
else:
    state = {"step": -1, "params": read_params(text)}
p = state["params"]
step_s = float(os.environ.get("FAKE_STEP_S", "0.002"))
minute_s = float(os.environ.get("FAKE_MINUTE_S", "60"))
crash = int(os.environ["FAKE_CRASH_AFTER"]) if os.environ.get("FAKE_CRASH_AFTER") else None
box, n, omega = float(p["dBoxSize"]), int(p["nGrid"]), float(p["dOmega0"])
ends = np.cumsum(p["nSteps"]).tolist()
a_edges = [1.0 / (1.0 + p["dRedFrom"])] + [1.0 / (1.0 + z) for z in p["dRedTo"]]


def scale_factor(step):
    """a at a step: uniform in ln a within each stage."""
    j = next(i for i, e in enumerate(ends) if step <= e)
    s0 = ends[j - 1] if j else 0
    f = (step - s0) / (ends[j] - s0)
    return a_edges[j] * math.exp(f * math.log(a_edges[j + 1] / a_edges[j]))


def path(kind, step, typ=""):
    return Path(p[kind].format(name=p["achOutName"], step=step, type=typ, kind=typ[1:] or "output"))


def displacement(seed=7, rms_cells=0.2):
    """Return the lattice (in [0, box)) and a Gaussian displacement field, of rms `rms_cells` cells."""
    f = np.fft.fftfreq(n) * n
    kx, ky, kz = np.meshgrid(f, f, np.fft.rfftfreq(n) * n, indexing="ij")
    k2 = kx**2 + ky**2 + kz**2
    k2[0, 0, 0] = 1.0
    dk = np.fft.rfftn(np.random.default_rng(seed).standard_normal((n, n, n))) * np.exp(-k2 / (n / 4.0) ** 2) / k2
    psi = np.stack([np.fft.irfftn(1j * kk * dk, s=(n, n, n), axes=(0, 1, 2)) for kk in (kx, ky, kz)],
                   axis=-1).reshape(-1, 3)
    psi *= rms_cells * (box / n) / psi.std()
    i = np.arange(n)
    q = np.stack(np.meshgrid(i, i, i, indexing="ij"), axis=-1).reshape(-1, 3) * (box / n)
    return q, psi


lattice, psi = displacement()
classes = np.zeros(1, np.dtype([("class", "u1"), ("start", "<u8"), ("mass", "<f8"), ("soft", "<f8")]))
classes["mass"] = omega / n**3


def output(step):
    a = scale_factor(step)
    dst = path("achIoPath", step)
    dst.parent.mkdir(parents=True, exist_ok=True)
    print(f"Writing output for step {step}\nWriting {dst} in HDF5 format serially ...", flush=True)
    d = float(cosmology.growth_factor(a, omega))
    u = a * 100.0 * float(cosmology.hubble_e(a, omega)) * d * psi / np.sqrt(a)  # Zel'dovich, f = 1, km/s/sqrt(a)
    with h5py.File(dst, "w") as f:
        hdr = f.create_group("Header").attrs
        hdr["Redshift"] = np.float64(1.0 / a - 1.0)
        hdr["Time"] = np.float64(a)  # PKDGRAV3 writes its code time here
        hdr["BoxSize"] = np.float64(p["h"])
        hdr["NumPart_Total"] = np.array([0, n**3, 0, 0, 0, 0], np.uint64)
        g = f.create_group("PartType1")
        g["Coordinates"] = (np.mod(lattice + d * psi, box) / box - 0.5).astype(np.float32)
        g["Velocities"] = (u / (box * VELOCITY_UNIT * np.sqrt(a))).astype(np.float32)
        g["ParticleIDs"] = np.arange(n**3, dtype=np.uint64)
        g["classes"] = classes
    print("Output file has been successfully written, Wallclock: 0.01 secs.", flush=True)
    if p.get("bLightCone") and p.get("nSideHealpix") and 1.0 / a - 1.0 <= p.get("dRedshiftLCP", 0.0) and step:
        maps = path("achOutPath", step, ".hpb.0")
        maps.parent.mkdir(parents=True, exist_ok=True)
        npix = 12 * int(p["nSideHealpix"]) ** 2
        rec = np.zeros(-(-npix // 16) * 16, HEALPIX)
        rec["ungrouped"][:npix] = 1
        rec.tofile(maps)
    if crash is not None and step == crash:
        print("fake crash", flush=True)
        sys.exit(1)


def checkpoint(step):
    a = scale_factor(step)
    chk = path("achCheckpointPath", step, ".chk")
    chk.parent.mkdir(parents=True, exist_ok=True)
    print(f"Writing checkpoint for Step: {step} Time:{a:g} Redshift:{1.0 / a - 1.0:g}", flush=True)
    Path(f"{chk}.0").write_bytes(b"particles")
    Path(f"{chk}.pkl").write_text(json.dumps(dict(state, step=step)))
    chk.write_text("import PKDGRAV as msr\nmsr.restore(__file__)\n")
    print("Checkpoint has been successfully written, Wallclock: 0.01 secs.", flush=True)


t0 = time.time()
if state["step"] < 0:
    state["step"] = 0
    if p.get("bWriteIC"):
        output(0)
last = 0.0
while state["step"] < ends[-1]:
    t_step = time.time()
    time.sleep(step_s)
    state["step"] += 1
    s = state["step"]
    if s in ends:
        output(s)
    last = time.time() - t_step
    if s == ends[-1]:
        break
    wall = int(p.get("iWallRunTime", 0)) * minute_s
    stop = Path("STOP").exists()
    if stop or (wall > 0 and wall - (time.time() - t0) < 1.5 * last):
        if stop:
            Path("STOP").unlink()
            print("User interrupt detected.", flush=True)
        else:
            print("RunTime limit exceeded. Writing checkpoint and exiting.", flush=True)
        checkpoint(s)
        if s not in ends:
            output(s)
        break
