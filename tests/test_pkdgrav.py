"""The PKDGRAV3 path: its configuration (with a golden file), its outputs rewritten for GADGET-4's readers, its logs,
and tier 1, the stages with the fake PKDGRAV3 (fakes/fake_pkdgrav.py) on a 16^3 run of six outputs."""

import json
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pytest
from conftest import FAKES, fake_solver

from prod_dmo_nbody import cli, codes, cosmology
from prod_dmo_nbody.codes import Codes
from prod_dmo_nbody.config import gadget
from prod_dmo_nbody.config import pkdgrav as cfg
from prod_dmo_nbody.config import run as run_config
from prod_dmo_nbody.io import pkdgrav as pkd_io
from prod_dmo_nbody.io import snapshots, store
from prod_dmo_nbody.io.atomic import write_text
from prod_dmo_nbody.site import SiteError, resolve
from prod_dmo_nbody.stages import finalise, run_stages, setup
from prod_dmo_nbody.stages.nbody import Pace
from prod_dmo_nbody.stages.pkdgrav import Pkdgrav
from prod_dmo_nbody.suite import spec

GOLDEN = Path(__file__).resolve().parent / "data" / "c00_L1334_N0315_pkd000.run.par"
PKD = "c00_L0100_N0016_pkd000"
TWIN = "c00_L0100_N0016_twin000"
FAST = Pace(io_wait_s=(), poll_s=0.05, poll_early_s=0.02)
ALL = ("setup", "nbody", "finalise")


def gpu_site(tmp_path=None):
    env = {"HOME": "/home/u", "USER": "u", "PDN_SITE": "kraken-gpu", "PDN_PROJECT": "proj",
           "PDN_CORES_PER_NODE": "24", "PDN_MEM_PER_NODE_GB": "240"}
    if tmp_path is not None:
        env.update(PDN_DATA=str(tmp_path / "data"), PDN_SCRATCH=str(tmp_path / "scratch"))
    return resolve(env=env)


@pytest.fixture(scope="module")
def suite():
    return spec.load()


# --- configuration -----------------------------------------------------------------------------------------------
def test_run_par_of_the_first_neutrino_box_equals_the_golden_file(suite):
    """The parameter file of c00_L1334_N0315_pkd000 on kraken-gpu, line by line (the version line left out)."""
    f = run_config.files(suite, "c00_L1334_N0315_pkd000", gpu_site(), "abc")
    assert sorted(f) == ["outputs.txt", "rockstar.cfg", "run.json", "run.par", "snapnames.txt"]
    assert f["run.par"].splitlines()[1:] == GOLDEN.read_text().splitlines()[1:]
    assert f["run.par"].startswith("# c00_L1334_N0315_pkd000: PKDGRAV3, written by prod_dmo_nbody ")


def test_run_par_values(suite):
    f = run_config.files(suite, "c00_L1334_N0315_pkd000", gpu_site(), "abc")
    p = cfg.read_params(f["run.par"])
    meta = json.loads(f["run.json"])
    a = suite["outputs"]["a"]
    assert p["nGrid"] == 315 and p["iSeed"] == 7272 and p["bFixedAmpIC"] is True and p["iLPT"] == 2
    # D34: the 0 eV run of the suite takes the CLASS table too (radiation, the background of the neutrino runs)
    assert p["dRedFrom"] == 49.0 and p["bWriteIC"] is True and p["bClass"] is True and "achTfFile" not in p
    assert p["achClassFilename"] == "/hoyt/PROJECTS/proj/u/prod_dmo_nbody/linear/c00/class_mnu000.hdf5"
    assert "dOmegaRad" not in p and p["dNormalization"] == pytest.approx(2.0658668223059853e-9, rel=1e-12)
    assert p["dSoft"] == pytest.approx(1.0 / (40 * 315), rel=1e-7)
    assert len(p["nSteps"]) == len(p["dRedTo"]) == len(a) - 1 == 131
    assert p["dRedTo"][-1] == 0.0 and p["dRedTo"][0] == pytest.approx(1 / a[1] - 1, abs=1e-8)
    assert sum(p["nSteps"]) == 139 and p["nSteps"][0] == 9 and set(p["nSteps"][1:]) == {1}
    assert meta["output_steps"][:3] == [0, 9, 10] and meta["output_steps"][-1] == 139
    assert p["iOutInterval"] == p["iCheckInterval"] == 1_000_000 and p["iWallRunTime"] == 0
    assert p["dTheta"] == "classic_theta_switch()" and p["nReplicas"] == "classic_replicas_switch()"
    assert p["bLightCone"] is True and p["nSideHealpix"] == 1024 and p["dRedshiftLCP"] == 2.0
    assert p["achIoPath"] == "/var/tmp/u/pdn/c00_L1334_N0315_pkd000/pkd/{name}.{step:05d}{type}"
    assert p["achCheckpointPath"].startswith("/hoyt/PROJECTS/proj/u/prod_dmo_nbody/restart/c00_L1334_N0315_pkd000/")
    assert meta["route"] == "class" and meta["resources"]["n_files"] == 16
    tf = dict(suite, policies=dict(suite["policies"], pkdgrav_linear="tf"))  # the route of the test suites
    q = cfg.read_params(run_config.files(tf, "c00_L1334_N0315_pkd000", gpu_site(), "abc")["run.par"])
    assert q["achTfFile"] == "/hoyt/PROJECTS/proj/u/prod_dmo_nbody/linear/c00/pkdgrav_tf.txt" and "bClass" not in q
    assert q["dOmegaRad"] == 0.0 and q["dOmega0"] + q["dLambda"] == pytest.approx(1.0, abs=1e-12)
    assert q["dSigma8"] == suite["cosmologies"][0]["sigma8"] and q["dSpectral"] == 0.9667
    with pytest.raises(ValueError, match=r"run c00_L1334_N0315_pkd030: the tf route has no neutrinos; Σmν = 0.3 eV"):
        run_config.files(tf, "c00_L1334_N0315_pkd030", gpu_site(), "abc")
    with pytest.raises(ValueError, match=r"unknown pkdgrav_linear 'camb': 'class' or 'tf'"):
        cfg.route(dict(suite, policies={"pkdgrav_linear": "camb"}), {"id": "x"})
    assert 'OUTPUT_FORMAT = "BINARY"' in f["rockstar.cfg"] and len(f["outputs.txt"].splitlines()) == 132


def test_particle_mass_at_fixed_total_omega_m_d33(suite):
    """D33: the total Omega_m stays that of c00, the particles carry Omega_cb = Omega_m - Omega_nu."""
    om, h = 0.3089, 0.6774
    for mnu, run_id, lighter in ((0.0, "c00_L1334_N0315_pkd000", 0.0), (0.06, "c00_L1334_N0315_pkd006", 0.004545),
                                 (0.3, "c00_L1334_N0315_pkd030", 0.022724)):
        f = run_config.files(suite, run_id, gpu_site(), "abc")
        p, meta = cfg.read_params(f["run.par"]), json.loads(f["run.json"])
        run = spec.run(suite, run_id)
        cosmo = suite["cosmologies"][0]
        assert p["dOmega0"] == pytest.approx(om - mnu / (93.14 * h**2), rel=1e-12)
        assert 1 - p["dOmega0"] / om == pytest.approx(lighter, abs=1e-6)
        assert meta["particles"]["omega_nu"] + p["dOmega0"] == pytest.approx(om, rel=1e-12)
        m = cfg.particle_mass(run, cosmo)
        assert m == pytest.approx(cosmology.particle_mass(1334.0, 315, p["dOmega0"]), rel=1e-12)
        assert m / run["particle_mass"] == pytest.approx(1 - lighter, abs=1e-6)


def test_class_route_of_a_massive_neutrino_run(suite):
    f = run_config.files(suite, "c00_L1334_N0315_pkd006", gpu_site(), "abc")
    p = cfg.read_params(f["run.par"])
    assert p["bClass"] is True and "achTfFile" not in p and "dSigma8" not in p and "dLambda" not in p
    assert p["achClassFilename"] == "/hoyt/PROJECTS/proj/u/prod_dmo_nbody/linear/c00/class_mnu006.hdf5"
    assert p["achLinSpecies"] == p["achPkSpecies"] == "g+ur+ncdm[0]+metric" and p["nGridLin"] == 315
    assert p["dNormalization"] == pytest.approx(2.0658668223059853e-9, rel=1e-12) and p["dPivot"] == 0.05
    assert json.loads(f["run.json"])["route"] == "class"


def test_odd_n_is_accepted(suite):
    """PKDGRAV3 makes its own initial conditions, so the odd N of the neutrino geometries need no N-GenIC."""
    odd = sorted({g["N"] for g in suite["geometries"] for r in suite["runs"]
                  if r["code"] == "pkdgrav3" and r["geometry"] == g["name"] and g["N"] % 2})
    assert odd == [315, 875, 1225, 1701]
    big = resolve(env=dict(HOME="/h", USER="u", PDN_SITE="kraken-gpu", PDN_PROJECT="p", PDN_CORES_PER_NODE="24",
                           PDN_MEM_PER_NODE_GB="700"))
    p = cfg.read_params(run_config.files(suite, "c00_L0252_N1701_pkd000", big, "abc")["run.par"])
    assert p["nGrid"] == 1701
    # 134 B per particle in PKDGRAV3 (its peak RSS at 512^3): 1701^3 particles need 659.5 GB of one node
    with pytest.raises(SiteError, match=r"run c00_L0252_N1701_pkd000 needs 659.5 GB \(134 B per particle in "
                                        r"PKDGRAV3\) and one node of site kraken-gpu has 240.0 GB"):
        run_config.files(suite, "c00_L0252_N1701_pkd000", gpu_site(), "abc")


def test_params_refusals_and_helpers():
    kw = dict(box=100.0, n=16, seed=1, omega_particles=0.3, omega_b=0.05, h=0.7, n_s=0.96, sigma8=0.8,
              a_out=[0.02, 0.5, 1.0], softening=0.15, work="/w", scratch="/s")
    with pytest.raises(ValueError, match="give either tf_file"):
        cfg.params(**kw)
    with pytest.raises(ValueError, match="give either tf_file"):
        cfg.params(**kw, tf_file="t", class_file="c")
    with pytest.raises(ValueError, match="the class route needs a_s"):
        cfg.params(**kw, class_file="c")
    text = cfg.format_params(cfg.params(**kw, tf_file="t"), "x")
    assert cfg.read_params(cfg.set_param(text, "iWallRunTime", 42))["iWallRunTime"] == 42
    with pytest.raises(ValueError, match="the parameter file has 0 lines for iWall, expected 1"):
        cfg.set_param(text, "iWall", 1)
    assert cfg.restart_script("/w/chk/snap.00041.chk", 30) == \
        "import PKDGRAV as msr\nmsr.restore('/w/chk/snap.00041.chk', iWallRunTime=30)\n"
    assert cfg.output_steps([9, 1, 2]) == [0, 9, 10, 12]
    k = np.array([0.01, 0.1])
    assert cfg.tf_table(k, k**0.96 * 4.0, 0.96) == "1.00000000e-02 2.00000000e+00\n1.00000000e-01 2.00000000e+00\n"
    assert cfg.lightcone_settings({"policies": {"lightcone": {"enabled": "none"}}}) is None
    with pytest.raises(ValueError, match="is a gadget4 run, not a PKDGRAV3 one"):
        cfg.files(spec.load(), "c00_L1334_N0315", gpu_site(), "abc")


# --- outputs and logs ---------------------------------------------------------------------------------------------
def raw_output(path, a, n, box, omega):
    """A PKDGRAV3 output of n^3 particles on a lattice, velocities of 1 code unit along x."""
    i = np.arange(n)
    q = np.stack(np.meshgrid(i, i, i, indexing="ij"), axis=-1).reshape(-1, 3) / n - 0.5
    cls = np.zeros(1, np.dtype([("class", "u1"), ("start", "<u8"), ("mass", "<f8"), ("soft", "<f8")]))
    cls["mass"] = omega / n**3
    with h5py.File(path, "w") as f:
        f.create_group("Header").attrs.update({"Redshift": 1.0 / a - 1.0, "Time": 0.1, "BoxSize": 0.7,
                                               "NumPart_Total": np.array([0, n**3, 0, 0, 0, 0], np.uint64)})
        g = f.create_group("PartType1")
        g["Coordinates"] = q.astype(np.float32)
        g["Velocities"] = np.tile(np.array([1.0, 0.0, 0.0], np.float32), (n**3, 1))
        g["ParticleIDs"] = np.arange(n**3, dtype=np.uint64)
        g["classes"] = cls


def test_to_gadget_rewrites_an_output_for_rockstar_and_the_products(tmp_path):
    src = tmp_path / "snap.00009"
    raw_output(src, 0.25, 6, 100.0, 0.3089)
    assert pkd_io.scale_factor(src) == pytest.approx(0.25) and pkd_io.particle_omega(src) == pytest.approx(0.3089)
    assert pkd_io.raw_outputs(tmp_path) == {9: src} and pkd_io.raw_outputs(tmp_path / "none") == {}
    a, files = pkd_io.to_gadget(src, tmp_path / "snapdir_003", 3, 100.0, 2.5e12, 4, 0.3089, 0.6774, chunk=50)
    assert a == pytest.approx(0.25) and [p.name for p in files] == [f"snapshot_003.{i}.hdf5" for i in range(4)]
    assert snapshots.check_complete(files) == 216
    pos = np.concatenate([c["Coordinates"] for c in snapshots.iter_chunks(files)])
    assert pos.min() == 0.0 and pos.max() == pytest.approx(100.0 * 5 / 6) and pos[1, 2] == pytest.approx(100.0 / 6)
    with h5py.File(files[1], "r") as f:
        u = f["PartType1/Velocities"][0]
        ids = f["PartType1/ParticleIDs"][:]
        assert f["Header"].attrs["MassTable"][1] == pytest.approx(250.0)
    # PKDGRAV3's unit of velocity: L 100 / sqrt(8 pi / 3) km/s (its KmPerSecUnit), times sqrt(a) for GADGET's u
    assert u[0] == pytest.approx(100.0 * 100.0 / np.sqrt(8 * np.pi / 3) * 0.5, rel=1e-6) and u[1] == 0.0
    assert ids[0] == 55 and ids[-1] == 108
    assert snapshots.add_rockstar_header(files[0]) and snapshots.header(files[0])["Omega0"] == 0.3089


def test_read_healpix_joins_the_threads(tmp_path):
    nside, threads = 2, 3  # 48 pixels: 16 per thread, a multiple of 16
    for t in range(threads):
        rec = np.zeros(16, pkd_io.HEALPIX)
        rec["grouped"] = t
        rec["ungrouped"] = np.arange(16)
        rec.tofile(tmp_path / f"snap.00012.hpb.{t}")
    files = pkd_io.healpix_files(tmp_path, 12)
    assert [p.name for p in files] == [f"snap.00012.hpb.{t}" for t in range(3)]
    counts = pkd_io.read_healpix(files, nside)
    assert len(counts) == 48 and counts[17] == 2 and counts.sum() == 3 * 120 + 16 * 3
    with pytest.raises(ValueError, match="the 1 files hold 16 pixels, fewer than the 48 of nside 2"):
        pkd_io.read_healpix(files[:1], nside)


LOG = """Writing output for step 0
Writing /s/pkd/snap.00000 in HDF5 format serially ...
Time:0.0117 Redshift:49
Output file has been successfully written, Wallclock: 0.06 secs.
Writing pkd/snap.00009 in HDF5 format serially ...
User interrupt detected.
Writing checkpoint for Step: 10 Time:0.0121958 Redshift:9.48884
Checkpoint has been successfully written, Wallclock: 0.1 secs.
Writing checkpoint for Step: 11 Time:0.0121958 Redshift:9.48884
"""


def test_pkdgrav_logs(tmp_path):
    log = tmp_path / "p.log"
    log.write_text(LOG)
    assert codes.pkdgrav_written([log, tmp_path / "missing.log"]) == ["/s/pkd/snap.00000"]
    assert codes.pkdgrav_checkpoints([log, tmp_path / "missing.log"]) == [10]
    assert codes.pkdgrav_stop_reason(LOG) == "stop-file"
    assert codes.pkdgrav_stop_reason("RunTime limit exceeded. Writing checkpoint and exiting.") == "time-limit"
    assert codes.pkdgrav_stop_reason("Tree built") is None
    assert Codes(gadget=(), rockstar=(), pkdgrav=("p", "-sz", "4")).pkdgrav_cmd(Path("/w/run.par")) == \
        ["p", "-sz", "4", "/w/run.par"]
    with pytest.raises(ValueError, match="no PKDGRAV3 command"):
        Codes(gadget=("g",), rockstar=()).pkdgrav_cmd("x")


# --- tier 1: the stages with the fake PKDGRAV3 --------------------------------------------------------------------
@pytest.fixture
def pkd(tiny):
    write_text(tiny.suite_path, spec.dumps(spec.test_suite(spec.load(), every=33, pkdgrav=True)))
    tiny.codes = Codes(gadget=(), rockstar=(sys.executable, str(FAKES / "fake_rockstar.py")),
                       pkdgrav=(sys.executable, str(FAKES / "fake_pkdgrav.py"), "-sz", "4"))
    return tiny


def run_all(tiny, ctx=None, **kw):
    ctx = ctx or tiny.ctx(PKD)
    kw = {"codes": tiny.codes, "chunk": 2, "pace": FAST, "build": False, "solver": fake_solver, **kw}
    return ctx, run_stages(ctx, kw.pop("stages", ALL), **kw)


def test_a_pkdgrav_run_to_the_end_then_rerun(pkd):
    ctx, out = run_all(pkd, stages=("setup", "nbody"))
    lay, n_out = ctx.layout, ctx.n_outputs
    assert [out[s]["state"] for s in ("setup", "nbody")] == ["done", "done"] and n_out == 6
    assert (lay.linear / "pkdgrav_tf.txt").exists() and out["setup"]["info"]["linear_input"].endswith("tf.txt")
    parts = out["nbody"]["info"]["parts"]
    assert parts[0]["outputs"][:2] == [0, 1] and not parts[0]["resumed"] and parts[1]["resumed"]
    assert [p["stop"] for p in parts] == ["stop-file"] * (len(parts) - 1) + ["ended"] and len(parts) >= 2
    # one checkpoint kept (the last), no snapshot left on the scratch disk, PKDGRAV3's stray outputs gone
    nb = Pkdgrav(ctx, pkd.codes)
    assert sorted(nb.checkpoints()) == [int(nb.latest_checkpoint().name[5:10])]
    assert pkd_io.raw_outputs(nb.raw) == {} and nb.on_disk() == set()
    # output 0 kept for the twin (D36), and no other
    assert nb.keep == {0} and [p.name for p in lay.snapshots.iterdir()] == ["snapdir_000"]
    assert sorted(p.name for p in (lay.snapshots / "snapdir_000").iterdir()) == \
        [f"snapshot_000.{i}.hdf5" for i in range(ctx.resources.n_files)] and ctx.resources.n_files == 4
    out = run_stages(ctx, ("finalise",), ctrees=pkd.ctrees)
    assert out["finalise"]["state"] == "done"
    files = sorted(lay.products.glob("out_*.h5"))
    assert [f.name for f in files] == [f"out_{k:03d}.h5" for k in range(n_out)]
    assert all(store.check(f) == [] for f in files)
    attrs, groups = store.read(files[-1])
    assert attrs["run_id"] == PKD and attrs["a"] == pytest.approx(1.0)
    assert {"hmf/200m", "spectra/mm", "bias/200m"} <= {g.path for g in groups}
    recs = ctx.ledger.outputs(PKD, "done")
    growth = [g for r in recs.values() for g in r["info"].get("gates", []) if g["gate"] == "growth"]
    assert len(growth) == n_out - 1 and all(g["passed"] for g in growth)
    assert recs[3]["info"]["n_particles"] == 16**3 and not lay.catalogues.exists()
    maps = sorted((lay.lightcone / "healpix").iterdir())
    a = np.asarray(ctx.suite["outputs"]["a"])
    steps = json.loads((lay.config / "run.json").read_text())["output_steps"]
    low = {f"snap.{s:05d}.hpb.0" for s, aa in zip(steps, a, strict=True) if s and 1 / aa - 1 <= 2.0}
    assert len(low) == 4 and low <= {m.name for m in maps} and out["finalise"]["info"]["n_shells"] == len(maps)
    assert pkd_io.read_healpix(maps[:1], spec.TEST_NSIDE).sum() == 12 * spec.TEST_NSIDE**2
    assert (lay.logs / "pkdgrav3" / "run.par").exists() and not lay.output.exists() and not lay.scratch.exists()
    stamps = {f: f.stat().st_mtime_ns for f in files}
    _, again = run_all(pkd, ctx)
    assert [again[s]["state"] for s in ALL] == ["done"] * 3 and {f: f.stat().st_mtime_ns for f in files} == stamps


def test_a_pkdgrav_chain_of_jobs_by_its_wall_time(pkd, monkeypatch):
    """iWallRunTime (minutes of FAKE_MINUTE_S seconds here) stops the first job; the next resumes the checkpoint."""
    monkeypatch.setenv("FAKE_STEP_S", "0.02")
    monkeypatch.setenv("FAKE_MINUTE_S", "0.6")
    monkeypatch.setattr(Pkdgrav, "output_wall_s", lambda self, n=3: 0.0)
    pace = Pace(io_wait_s=(), reserve_s=0.5, min_part_s=0.3, post_margin_s=0.05, poll_s=0.05)
    ctx, _ = run_all(pkd, stages=("setup",))
    ctx, out = run_all(pkd, ctx, deadline=time.time() + 30.0, pace=pace, chunk=50, stages=("nbody",))
    assert out["nbody"]["state"] == "stopped" and out["nbody"]["info"]["parts"][-1]["stop"] == "time-limit"
    nb = Pkdgrav(ctx, pkd.codes)
    assert cfg.read_params(nb.param.read_text())["iWallRunTime"] == 1 and nb.latest_checkpoint() is not None
    assert 0 < out["nbody"]["info"]["n_done"] < ctx.n_outputs
    monkeypatch.setenv("FAKE_STEP_S", "0.002")
    ctx, out = run_all(pkd, ctx, stages=("nbody", "finalise"))
    assert out["finalise"]["state"] == "done" and out["nbody"]["info"]["parts"][0]["resumed"]
    assert "iWallRunTime=0" in (ctx.layout.logs / "pkdgrav3" / "restart.py").read_text()
    assert ctx.ledger.get(PKD, "nbody")["attempts"] == 2


def test_a_pkdgrav_crash_fails_the_stage_and_the_next_job_resumes(pkd, monkeypatch):
    ctx, _ = run_all(pkd, stages=("setup",))
    steps = json.loads((ctx.layout.config / "run.json").read_text())["output_steps"]
    monkeypatch.setenv("FAKE_CRASH_AFTER", str(steps[3]))
    ctx, out = run_all(pkd, ctx, stages=("nbody",))
    assert out["nbody"]["state"] == "failed"
    assert out["nbody"]["info"]["error"].startswith("PKDGRAV3 exited with 1 in part")
    monkeypatch.delenv("FAKE_CRASH_AFTER")
    ctx, out = run_all(pkd, ctx, stages=("nbody", "finalise"))
    assert out["finalise"]["state"] == "done" and len(ctx.ledger.outputs(PKD, "done")) == ctx.n_outputs


def test_a_job_without_the_snapshots_behind_the_checkpoint_fails_before_pkdgrav(pkd):
    """R21 (pkd006 and pkd030 of L1060_N1008, 2026-12-11): the job killed on one node left outputs 2 and 3 on its
    disk, never analysed, and a checkpoint past them; the next job, on another node, must fail before PKDGRAV3."""
    ctx, _ = run_all(pkd, stages=("setup",))
    nb = Pkdgrav(ctx, pkd.codes)
    nb.prepare()
    steps = json.loads((ctx.layout.config / "run.json").read_text())["output_steps"]
    for k in (0, 1):
        ctx.ledger.finish(PKD, f"output_{k:03d}", "done")
    s = steps[3]
    (nb.chk / f"snap.{s:05d}.chk").write_text("")
    (nb.logs / "pkdgrav.p001.log").write_text(
        f"Writing checkpoint for Step: {s} Time:0.1 Redshift:9\n"
        "Checkpoint has been successfully written, Wallclock: 1 secs.\n")
    assert nb.behind_restart() == {0, 1, 2, 3} and nb.lost_at_start() == [2, 3]
    ctx, out = run_all(pkd, ctx, stages=("nbody",))
    assert out["nbody"]["state"] == "failed" and out["nbody"]["info"]["parts"] == []
    assert out["nbody"]["info"]["error"] == (
        "outputs [2, 3] were never analysed and their snapshots are not on this node: the restart files are past "
        "them (R21); run the job on the node that wrote them, or start the run again from older restart files or "
        "from its initial conditions")
    assert sorted(nb.logs.glob("pkdgrav.p*.log")) == [nb.logs / "pkdgrav.p001.log"] and nb.failed() == {}
    for k in (2, 3):  # the outputs analysed on their node: nothing is lost any more
        ctx.ledger.finish(PKD, f"output_{k:03d}", "done")
    assert nb.lost_at_start() == []


def test_a_pkdgrav_run_that_ends_early_fails(pkd, monkeypatch):
    """PKDGRAV3 says nothing when it ends: an exit with 0 before the last output is a failure, its log quoted."""
    ctx, _ = run_all(pkd, stages=("setup",))
    p = ctx.layout.config / "run.par"
    text = p.read_text()
    par = cfg.read_params(text)
    write_text(p, cfg.set_param(cfg.set_param(text, "nSteps", par["nSteps"][:2]), "dRedTo", par["dRedTo"][:2]))
    ctx, out = run_all(pkd, ctx, stages=("nbody",), chunk=50)
    assert out["nbody"]["state"] == "failed"
    assert out["nbody"]["info"]["error"].startswith("PKDGRAV3 stopped without a reason in part 1: ")


def test_a_twin_starts_from_output_0_of_its_pkdgrav_run(pkd):
    s = spec.load(pkd.suite_path)
    assert spec.run(s, TWIN)["ics_from"] == PKD and spec.run(s, TWIN)["code"] == "gadget4"
    assert spec.run(s, TWIN)["catalogues"] == "none"
    twin = pkd.ctx(TWIN)
    ic = twin.site.require("PDN_DATA") / "runs" / PKD / "snapshots" / "snapdir_000" / "snapshot_000"
    with pytest.raises(FileNotFoundError, match=f"{ic}.0.hdf5 is missing: run {TWIN} starts from output 0 of {PKD}, "
                                                "which keeps it; run that one first"):
        setup.run(twin, build=False, solver=fake_solver)
    ctx, out = run_all(pkd, stages=("setup", "nbody"))
    assert out["nbody"]["state"] == "done"
    rec = setup.run(twin, build=False, solver=fake_solver, force=True)
    assert rec["state"] == "done" and rec["info"]["ics_from"] == PKD
    cfg_dir = twin.layout.config
    assert "NGENIC" not in (cfg_dir / "Config.sh").read_text()
    par = (cfg_dir / "param.txt").read_text()
    params = gadget.read_params(par)
    assert params["InitCondFile"] == str(ic) and "NSample" not in params and "Seed" not in params
    meta = json.loads((cfg_dir / "run.json").read_text())
    assert meta["ics_from"] == PKD and meta["kept_outputs"] == []
    with h5py.File(f"{ic}.0.hdf5", "r") as f:
        assert int(f["Header"].attrs["NumPart_Total"][1]) == 16**3
        assert float(f["Header"].attrs["Time"]) == pytest.approx(s["outputs"]["a"][0], rel=1e-6)
        assert int(f["PartType1/ParticleIDs"][:].min()) == 1
    # the copy is refused on several nodes, where the files lie on the disks of the nodes
    nb = Pkdgrav(ctx, Codes(gadget=(), rockstar=(), nodes=object()))
    with pytest.raises(RuntimeError, match=f"output 0 of {PKD} is to be kept, and its files lie on several nodes"):
        nb.keep_snapshot(0)


def test_setup_refuses_a_massive_neutrino_run_without_its_class_table(tiny, suite):
    s = spec.test_suite(spec.load(), every=33, pkdgrav=True)
    s["policies"].pop("pkdgrav_linear")  # the class route of the suite (D34)
    for r in s["runs"]:
        if r["code"] == "pkdgrav3":
            r.update(id=r["id"].replace("pkd000", "pkd006"), m_nu_eV=0.06)
    write_text(tiny.suite_path, spec.dumps(s))
    ctx = tiny.ctx("c00_L0100_N0016_pkd006")
    with pytest.raises(FileNotFoundError, match=r"class_mnu006.hdf5 is missing: the CLASS table of the linear "
                                                r"species at 0.06 eV"):
        setup.run(ctx, build=False, solver=fake_solver)
    assert ctx.ledger.state(ctx.id, "setup") == "failed"
    table = cfg.class_table_path(ctx.layout.linear, 0.06)
    table.write_bytes(b"table")
    assert setup.run(ctx, build=False, solver=fake_solver)["info"]["linear_input"] == str(table)


def test_cli_finds_the_pkdgrav_command(pkd, monkeypatch, capsys):
    for k, v in pkd.env.items():
        monkeypatch.setenv(k, v)
    run_all(pkd, stages=("setup",))
    rc = cli.main(["run", PKD, "--suite", str(pkd.suite_path), "--stage", "nbody",
                   "--rockstar-cmd", f"{sys.executable} {FAKES / 'fake_rockstar.py'}"])
    exe = Path(pkd.env["PDN_CODES"]) / "pkdgrav3" / "build" / "pkdgrav3"
    assert rc == 1 and capsys.readouterr().err == \
        f"prod-dmo-nbody: {exe} is missing: build it with nbody/pkdgrav3/build.sh\n"
    rc = cli.main(["run", PKD, "--suite", str(pkd.suite_path), "--stage", "all", "--chunk", "3", "--poll-s", "0.05",
                   "--rockstar-cmd", f"{sys.executable} {FAKES / 'fake_rockstar.py'}",
                   "--pkdgrav-cmd", f"{sys.executable} {FAKES / 'fake_pkdgrav.py'} -sz 2", "--keep-outputs", "2,4"])
    ctx = pkd.ctx(PKD)
    assert rc == 0 and ctx.ledger.state(PKD, "finalise") == "done"
    assert sorted(p.name for p in ctx.layout.snapshots.iterdir()) == ["snapdir_000", "snapdir_002", "snapdir_004"]


def test_finalise_of_a_pkdgrav_run_refuses_missing_outputs(pkd):
    ctx, _ = run_all(pkd, stages=("setup",))
    ctx.ledger.finish(PKD, "nbody", "done")
    with pytest.raises(RuntimeError, match=r"outputs \[0, 1, 2, 3, 4, 5\] are not done"):
        finalise.run(ctx)


def test_gpu_certificate_and_the_refusal_of_a_pkdgrav_run_without_it(tmp_path):
    from test_certify import FakeRun

    from prod_dmo_nbody import certify, submit

    codes_dir = tmp_path / "codes"
    for exe in ("rockstar-galaxies/rockstar-galaxies", "pkdgrav3/build/pkdgrav3"):
        (codes_dir / exe).parent.mkdir(parents=True)
        (codes_dir / exe).write_bytes(b"abc")
    gpu = resolve({"HOME": str(tmp_path), "USER": "u", "PDN_DATA": str(tmp_path / "data"), "PDN_PROJECT": "p",
                   "PDN_CODES": str(codes_dir), "PDN_CORES_PER_NODE": "24", "PDN_MEM_PER_NODE_GB": "240"},
                  hostname="kraken-g3")
    with pytest.raises(certify.CertifyError, match="a GPU certificate is of one node"):
        certify.certify(gpu, git_hash="0123abc", run=FakeRun(), nodes=2)
    with pytest.raises(submit.SubmitError, match="no certificate of 0123abc "):
        submit.submit("c00_L1334_N0315_pkd000", site=gpu, scheduler=None, git_hash="0123abc")
    path = certify.certify(gpu, git_hash="0123abc-deployed", run=FakeRun())
    assert path == tmp_path / "data" / "certificates" / "0123abc.gpu.json"
    cert = json.loads(path.read_text())
    assert cert["markers"] == certify.MARKERS_GPU == "not slow and not cluster and not paper and not emu"
    assert cert["codes"]["pkdgrav3"] == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    write_text(tmp_path / "data" / "certificates" / "0123abc.json", "{}")
    path.unlink()
    with pytest.raises(submit.SubmitError, match=r"c00_L1334_N0315_pkd000 is a PKDGRAV3 run: no certificate of "
                                                 r"0123abc on a GPU node"):
        submit.submit("c00_L1334_N0315_pkd000", site=gpu, scheduler=None, git_hash="0123abc")


def _class_table(path, scale):
    k = np.logspace(-3.5, 1.5, 300)  # 1/Mpc
    a = np.array([0.5, 1.0])
    delta = np.outer(a, scale * k**2 / (1.0 + (k / 0.02) ** 2))
    with h5py.File(path, "w") as f:
        f["perturbations/a"], f["perturbations/k"], f["perturbations/delta_b+cdm"] = a, k, delta


def test_sigma8_of_the_cb_field_scales_with_the_transfer(tmp_path):
    _class_table(tmp_path / "class_mnu000.hdf5", 1.0)
    _class_table(tmp_path / "class_mnu030.hdf5", 0.9)
    r = cfg.sigma8_cb_ratio(tmp_path / "class_mnu030.hdf5", tmp_path / "class_mnu000.hdf5", 0.7, 0.96)
    assert r == pytest.approx(0.9, rel=1e-12)


def test_the_mass_function_gate_of_a_neutrino_run_takes_the_cb_cosmology(tmp_path):
    from types import SimpleNamespace

    from prod_dmo_nbody.stages.nbody import Nbody

    _class_table(tmp_path / "class_mnu000.hdf5", 1.0)
    _class_table(tmp_path / "class_mnu030.hdf5", 0.9)
    cosmo = {"h": 0.6774, "n_s": 0.9667, "sigma8": 0.8159, "omega_m": 0.3089}
    stage = Nbody.__new__(Nbody)
    stage.ctx = SimpleNamespace(run={"m_nu_eV": 0.0}, cosmo=cosmo, layout=SimpleNamespace(linear=tmp_path))
    assert stage.gate_cosmology() is cosmo
    stage.ctx.run = {"m_nu_eV": 0.3}
    got = stage.gate_cosmology()
    assert got["sigma8"] == pytest.approx(0.9 * 0.8159)
    assert got["omega_m"] == pytest.approx(0.3089 - 0.3 / 93.14 / 0.6774**2)
