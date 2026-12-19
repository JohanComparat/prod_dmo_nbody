"""Tier 2 on a GPU: PKDGRAV3 (``$PDN_CODES/pkdgrav3/build/pkdgrav3``), Rockstar and CAMB on 32^3 and 33^3 runs.

``make check-gpu``; skipped without the PKDGRAV3 build, Rockstar or an NVIDIA GPU.

* its initial conditions at an odd N: the particles carry dOmega0, the velocities converted to GADGET-4's units
  follow the Zel'dovich displacements (u sqrt(a) = a H f psi), PKDGRAV3's unit of velocity is ours;
* a 32^3 run of six outputs through ``prod-dmo-nbody run --stage all``: products, gates, HEALPix maps;
* the same box with GADGET-4 (its twin, the same fixed amplitudes, other phases): both codes grow the fundamental
  shell as linear theory, PKDGRAV3 within 2 per cent.
"""

import json
import os
import shutil
import subprocess

import numpy as np
import pytest

from prod_dmo_nbody import build, cli, cosmology, site
from prod_dmo_nbody.config import pkdgrav as cfg
from prod_dmo_nbody.io import pkdgrav as pkd_io
from prod_dmo_nbody.io import snapshots, store
from prod_dmo_nbody.io.atomic import write_text
from prod_dmo_nbody.ledger import Ledger
from prod_dmo_nbody.stages import setup
from prod_dmo_nbody.stages.context import Context
from prod_dmo_nbody.suite import spec

pytestmark = [pytest.mark.codes, pytest.mark.gpu]

PKD = "c00_L0100_N0032_pkd000"
TWIN = "c00_L0100_N0032"
ODD = "c00_L0100_N0033_pkd000"


def gpu_present():
    if shutil.which("nvidia-smi") is None:
        return False
    return subprocess.run(["nvidia-smi", "-L"], capture_output=True).returncode == 0


@pytest.fixture
def env(tmp_path, monkeypatch):
    codes = site.resolve().require("PDN_CODES")
    exe = build.pkdgrav_exe(codes)
    if not exe.exists() or not build.rockstar_exe(codes).exists() or not gpu_present():
        pytest.skip(f"PKDGRAV3 ({exe}), Rockstar or a GPU missing")
    for k, v in {"PDN_SITE": "laptop", "PDN_DATA": str(tmp_path / "data"), "PDN_CORES_PER_NODE": "4",
                 "PDN_CODES": str(codes)}.items():
        monkeypatch.setenv(k, v)
    suite = tmp_path / "tests.yaml"
    write_text(suite, spec.dumps(spec.test_suite(spec.load(), boxes=((100.0, 32), (100.0, 33)), every=33,
                                                 pkdgrav=True)))
    return tmp_path, suite, exe


def test_initial_conditions_at_an_odd_n(env):
    tmp, suite, exe = env
    ctx = Context.load(ODD, suite_path=suite)
    assert setup.run(ctx, build=False)["state"] == "done"
    par = cfg.read_params((ctx.layout.config / "run.par").read_text())
    work = tmp / "ics"
    work.mkdir()
    text = (ctx.layout.config / "run.par").read_text()
    for name, value in (("nSteps", [1]), ("dRedTo", [par["dRedTo"][0]]), ("bLightCone", False)):
        text = cfg.set_param(text, name, value)
    write_text(work / "run.par", text)
    for d in (ctx.layout.scratch / "pkd", ctx.layout.output / "maps", ctx.layout.output / "chk"):
        d.mkdir(parents=True, exist_ok=True)
    rc = subprocess.run([str(exe), "-sz", "4", "run.par"], cwd=work, stdout=open(work / "log", "w"),
                        stderr=subprocess.STDOUT).returncode
    assert rc == 0, (work / "log").read_text()[-2000:]
    raw = pkd_io.raw_outputs(ctx.layout.scratch / "pkd")
    assert sorted(raw) == [0, 1]
    ic = raw[0]
    assert pkd_io.scale_factor(ic) == pytest.approx(0.02, rel=1e-9)
    assert pkd_io.particle_omega(ic) == pytest.approx(par["dOmega0"], rel=1e-6)
    import h5py

    with h5py.File(ic, "r") as f:
        assert f["Units"].attrs["KmPerSecUnit"] == pytest.approx(100.0 * pkd_io.VELOCITY_UNIT, rel=1e-6)
        sets = []
        f.visititems(lambda name, obj: sets.append(obj) if isinstance(obj, h5py.Dataset) else None)
        filtered = [d.name for d in sets if d.compression or d.shuffle or d.fletcher32]
        assert sets and filtered == []  # nbody/pkdgrav3/hdf5_nofilter.patch (R28)
    a, files = pkd_io.to_gadget(ic, tmp / "snapdir_000", 0, 100.0, ctx.particle_mass, 3, 0.3089, 0.6774)
    assert snapshots.check_complete(files) == 33**3
    data = [c for c in snapshots.iter_chunks(files, ("Coordinates", "Velocities", "ParticleIDs"))]
    x = np.concatenate([c["Coordinates"] for c in data]).astype(np.float64)
    u = np.concatenate([c["Velocities"] for c in data]).astype(np.float64)
    ids = np.concatenate([c["ParticleIDs"] for c in data])
    assert ids.min() == 1 and ids.max() == 33**3 and len(np.unique(ids)) == 33**3
    spacing = 100.0 / 33
    # the lattice of the initial conditions, up to a shift of the box (cell centres at this N): its offset in cells
    # is the circular mean of the particles' fractional cell positions
    off = np.angle(np.mean(np.exp(2j * np.pi * x / spacing), axis=0)) / (2 * np.pi)
    psi = x - (np.round(x / spacing - off) + off) * spacing
    rms = psi.std() / spacing
    # 2LPT velocities: u sqrt(a) = a H(a) f(a) psi at first order, f = Omega_m(a)^0.55 (1.000 at z = 49)
    om_a = 0.3089 / a**3 / cosmology.hubble_e(a, 0.3089) ** 2
    lin = a * 100.0 * cosmology.hubble_e(a, 0.3089) * om_a**0.55 * psi
    slope = float(np.sum(u * np.sqrt(a) * lin) / np.sum(lin * lin))
    print(f"odd N: rms displacement {rms:.4f} spacings, velocity / Zel'dovich {slope:.4f}")
    assert 0.01 < rms < 0.2 and slope == pytest.approx(1.0, abs=0.02)


def lowk(path, kmax=0.2):
    """Return the shells of fold 1 of P_mm below kmax: k, P."""
    by = {g.path: g for g in store.read(path)[1]}
    mm = by["spectra/mm"].data
    k, pk = mm["k"].data, mm["pk"].data
    fold = mm["fold"].data if "fold" in mm else np.ones_like(k)
    sel = (fold == 1) & (k <= kmax)
    return k[sel], pk[sel]


def test_a_pkdgrav_run_and_its_gadget_twin(env, capsys):
    tmp, suite, _ = env
    s = ["--suite", str(suite)]
    rc = cli.main(["run", PKD, *s, "--stage", "all", "--chunk", "2", "--poll-s", "0.5"])
    cap = capsys.readouterr()
    assert rc == 0, cap.out + cap.err
    assert cap.out.splitlines()[-3:] == [f"{PKD}: setup done", f"{PKD}: nbody done", f"{PKD}: finalise done"]
    run = tmp / "data" / "runs" / PKD
    files = sorted((run / "products").glob("out_*.h5"))
    assert len(files) == 6 and all(store.check(f) == [] for f in files)
    attrs, groups = store.read(files[-1])
    assert attrs["a"] == pytest.approx(1.0, abs=1e-6)
    by = {g.path: g for g in groups}
    assert np.all(by["spectra/mm"].data["pk"].data > 0) and by["hmf/200m"].data["counts"].data.sum() > 0
    recs = Ledger(tmp / "data" / "ledger").outputs(PKD, "done")
    growth = [g for r in recs.values() for g in r["info"].get("gates", []) if g["gate"] == "growth"]
    print("PKDGRAV3 growth gate:", [(round(g["value"], 4), round(g["limit"], 4)) for g in growth])
    assert len(growth) == 5 and all(g["passed"] for g in growth)
    parts = Ledger(tmp / "data" / "ledger").get(PKD, "nbody")["info"]["parts"]
    assert parts[-1]["stop"] == "ended" and any(p["resumed"] for p in parts)
    maps = sorted((run / "lightcone" / "healpix").glob("snap.*.hpb.*"))
    steps = sorted({m.name.split(".hpb")[0] for m in maps})
    total = [pkd_io.read_healpix(pkd_io.healpix_files(run / "lightcone" / "healpix", int(st[5:])),
                                 spec.TEST_NSIDE).sum() for st in steps]
    print(f"HEALPix maps: {len(steps)} steps, {sum(total)} particles crossed")
    assert steps and sum(total) > 0
    assert (run / "logs" / "pkdgrav3" / "run.par").exists() and os.listdir(tmp / "data" / "scratch") == []
    # output 0 against linear theory: fixed amplitudes give P = D^2 P_lin mode by mode
    lin = json.loads((tmp / "data" / "linear" / "c00" / "plin.json").read_text())
    k0, p0 = lowk(files[0])
    d0 = cosmology.growth_factor(0.02, 0.3089) / cosmology.growth_factor(1.0, 0.3089)
    ratio0 = p0 / (d0**2 * np.interp(k0, lin["k"], lin["pk"]))
    print("output 0 / linear:", np.round(ratio0, 4))
    assert np.median(ratio0) == pytest.approx(1.0, abs=0.05)

    rc = cli.main(["run", TWIN, *s, "--stage", "all", "--chunk", "2", "--poll-s", "0.5",
                   "--mpi-extra=--bind-to none --oversubscribe"])
    cap = capsys.readouterr()
    assert rc == 0, cap.out + cap.err
    twin = sorted((tmp / "data" / "runs" / TWIN / "products").glob("out_*.h5"))
    # the first shell (k < 0.1 h/Mpc, 18 modes) against linear theory, in both codes; the twin has the same
    # fixed amplitudes and other phases, so its mode coupling differs: 2026-11-18 on the laptop, PKDGRAV3 0.994-0.999
    # of linear at every output, GADGET-4 0.994 at z = 49 to 0.913 at z = 0
    lin_pk = {}
    for name, fs in (("PKDGRAV3", files), ("GADGET-4", twin)):
        out = []
        for f in fs:
            a = store.read(f)[0]["a"]
            k, pk = lowk(f, 0.1)
            d = cosmology.growth_factor(a, 0.3089) / cosmology.growth_factor(1.0, 0.3089)
            out.append(float(pk[0] / (d**2 * np.interp(k[0], lin["k"], lin["pk"]))))
        lin_pk[name] = np.array(out)
    print("fundamental shell / linear, per output:", {k: np.round(v, 4).tolist() for k, v in lin_pk.items()})
    assert np.all(np.abs(lin_pk["PKDGRAV3"] - 1.0) < 0.02)
    assert np.all(np.abs(lin_pk["PKDGRAV3"] / lin_pk["GADGET-4"] - 1.0) < 0.10)


def test_the_twin_starts_from_output_0_of_its_pkdgrav_run(env, capsys):
    """D36: the twin's output 0 is GADGET-4's write of PKDGRAV3's output 0, the same particles to float32.

    CHK9 on kraken-gpu (OAR 224026, 250 Mpc/h, 128^3) found output 0 identical and the particles 0.0038 spacings
    apart at z = 5 (median).
    """
    import importlib.util

    from prod_dmo_nbody.suite import runid

    tmp, suite, _ = env
    twin = runid.make("c00", "L0100_N0032", twin=True)
    s = ["--suite", str(suite), "--stage", "all", "--chunk", "2", "--poll-s", "0.5", "--keep-outputs", "0"]
    assert cli.main(["run", PKD, *s]) == 0, capsys.readouterr().err
    assert cli.main(["run", twin, *s, "--mpi-extra=--bind-to none --oversubscribe"]) == 0, capsys.readouterr().err
    spec_ = importlib.util.spec_from_file_location("check_twin", os.path.join(os.path.dirname(__file__), "..",
                                                                               "tools", "check_twin.py"))
    ct = importlib.util.module_from_spec(spec_)
    spec_.loader.exec_module(ct)
    runs = tmp / "data" / "runs"
    p = ct.particles(runs / PKD / "snapshots" / "snapdir_000", runs / twin / "snapshots" / "snapdir_000", 100.0, 32)
    print("twin output 0:", p)
    assert p["n"] == 32**3 and p["dx_spacings"]["max"] < 1e-4 and p["dv_over_vrms"]["max"] < 1e-4
