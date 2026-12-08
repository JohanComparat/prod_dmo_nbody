"""Releases and loaders, on the products of the tier-1 run with the fake codes; the contract with emu_hmf."""

import json

import numpy as np
import pytest
from conftest import RUN, fake_solver

from prod_dmo_nbody import cli, cosmology, load, release
from prod_dmo_nbody.analysis import bnl
from prod_dmo_nbody.stages import run_stages
from prod_dmo_nbody.stages.nbody import Pace


@pytest.fixture
def finished(tiny):
    """The tier-1 run of six outputs, finished, in the data directory of the tiny site."""
    ctx = tiny.ctx()
    out = run_stages(ctx, ("setup", "nbody", "finalise"), codes=tiny.codes, chunk=3,
                     pace=Pace(io_wait_s=(), poll_s=0.05),
                     build=False, solver=fake_solver, ctrees=tiny.ctrees)
    assert out["finalise"]["state"] == "done"
    return ctx, tiny.site.require("PDN_DATA")


def test_rebin():
    grid = np.array([0.1, 0.2, 0.4])
    k = np.array([0.1, 0.12, 0.19, 0.3, 0.5])  # node 0.2 takes 0.19 and the shells up to sqrt(0.08) = 0.283
    pk, n = release.rebin(k, np.array([1.0, 2.0, 3.0, 4.0, 5.0]), np.array([1.0, 1.0, 2.0, 2.0, 1.0]), grid)
    assert n.tolist() == [2.0, 2.0, 3.0] and pk[0] == pytest.approx(1.5) and pk[1] == pytest.approx(3.0)
    assert pk[2] == pytest.approx((8.0 + 5.0) / 3.0)
    two, _ = release.rebin(k, np.array([[1.0] * 5, [np.nan] * 5]), np.ones(5), grid)
    assert two.shape == (2, 3) and np.all(two[0] == 1.0) and np.all(np.isnan(two[1]))
    empty, n0 = release.rebin(np.array([0.1]), np.array([1.0]), np.array([1.0]), grid)
    assert np.isnan(empty[1]) and n0[1] == 0
    none, n1 = release.rebin(k, np.zeros((0, 5)), np.ones(5), grid)  # a halo spectrum of an output without haloes
    assert none.shape == (0, 3) and n1.tolist() == [2.0, 1.0, 2.0]
    assert release.k_grid()[0] == 1e-4 and release.k_grid()[-1] == pytest.approx(300.0) and len(release.k_grid()) == 411


def test_family():
    assert [release.family(p) for p in ("spectra/mm", "spectra/hm/200m", "hmf/vir", "bnl/sigma", "profiles/200m",
                                        "halotable/mxs/vir", "halostats/bias2", "subhalos", "spectra/modes",
                                        "halostats/modes", "accretion/500c", "accretion_dyn/200m")] == \
        ["pk_mm", "pk_hm_200m", "hmf_vir", "bnl_sigma", "profiles_200m", "halotable", "halostats", "subhalos", None,
         None, "accretion_500c", "accretion_dyn_200m"]


def test_a_release(finished, tiny, tmp_path):
    ctx, data = finished
    dest = release.build("v0.1", data, suite_path=tiny.suite_path)
    assert dest == data / "releases" / "v0.1"
    names = sorted(p.name for p in dest.iterdir())
    assert {"MANIFEST.json", "README.md", "cosmologies.csv", "outputs.csv", "pk_mm.h5", "hmf_200m.h5",
            "bias_vir.h5", "profiles_200m.h5", "halostats.h5", "subhalos.h5", "alignments.h5"} <= set(names)
    assert not any(n.startswith("pk_modes") for n in names)
    assert {f"accretion_{m}.h5" for m in ("vir", "200m", "200c", "500c")} | {"accretion_dyn_200m.h5"} <= set(names)
    acc = load.stacked("accretion_200m", RUN, 5, release="v0.1", data=data)["accretion/200m"]
    mine = load.run_products(RUN, 5, data=data)["accretion/200m"]
    np.testing.assert_array_equal(acc[0]["mean_dm"], mine.data["mean_dm"].data)
    assert acc[1]["dt_gyr"] == mine.attrs["dt_gyr"] > 3.0  # 33 outputs of the suite apart
    man = json.loads((dest / "MANIFEST.json").read_text())
    assert [r["id"] for r in man["runs"]] == [RUN] and len(man["inputs"]) == ctx.n_outputs
    assert man["theta"] == list(release.THETA) and set(man["files"]) == set(names) - {"MANIFEST.json"}
    assert (dest / "outputs.csv").read_text().count(RUN) == ctx.n_outputs
    assert (dest / "cosmologies.csv").read_text().splitlines()[1].startswith("c00,0.0486,0.3089,67.74,0.9667,2.0658")

    rows = load.load_training_set("hmf", mdef="200m", zmax=10.0, min_particles=0, release="v0.1", data=data)
    n = len(rows["z"])
    assert n > 0 and rows["theta"].shape == (n, 8) and set(rows["run"]) == {RUN}
    # one row per bin holding haloes; none in the initial conditions
    bins = {k: int((load.run_products(RUN, k, data=data)["hmf/200m"].data["counts"].data > 0).sum())
            for k in range(1, ctx.n_outputs)}
    assert n == sum(bins.values()) and {k: int((rows["output"] == k).sum()) for k in bins} == bins
    np.testing.assert_allclose(rows["theta"][0], [0.0486, 0.3089, 67.74, 0.9667, 2.0658668223059853, -1, 0, 0])
    i = 0  # sigma(M) of the grown linear spectrum, and f(sigma) from dn/dln M
    lin = json.loads((data / "linear" / "c00" / "plin.json").read_text())
    sig0 = bnl.sigma_of_m(np.asarray(lin["k"]), np.asarray(lin["pk"]), 0.3089, rows["mean_mass"][i])[0]
    assert rows["sigma"][i] == pytest.approx(sig0 * cosmology.growth_factor(rows["a"][i], 0.3089), rel=1e-12)
    assert rows["nu"][i] == pytest.approx(1.686 / rows["sigma"][i])
    assert np.all(rows["dlnsigma_dlnm"] < 0) and np.all(rows["f"] > 0)
    np.testing.assert_allclose(rows["f"], rows["dndlnm"] * rows["mean_mass"] / rows["rho_cb"]
                               / np.abs(rows["dlnsigma_dlnm"]))
    np.testing.assert_allclose(rows["n_particles"], rows["mean_mass"] / ctx.particle_mass)
    cut = load.load_training_set(mdef="200m", zmax=1.0, min_particles=100, release="v0.1", data=data)
    assert 0 < len(cut["z"]) < n and cut["z"].max() <= 1.0 and cut["n_particles"].min() >= 100

    groups = load.stacked("hmf_200m", RUN, 3, release="v0.1", data=data)
    direct = load.run_products(RUN, 3, data=data)
    assert set(groups) == {"hmf/200m"}
    np.testing.assert_array_equal(groups["hmf/200m"][0]["counts"], direct["hmf/200m"].data["counts"].data)
    assert groups["hmf/200m"][1]["mass_definition"] == "200m"

    # the spectra on emu_pk's k grid: the 16^3 run of 100 Mpc/h has k_Nyq = 0.503 h/Mpc
    pkmm = load.load_spectra("mm", zmax=100.0, nyquist_factor=4.0, release="v0.1", data=data)
    assert pkmm["k"].shape == (411,) and pkmm["pk"].shape == (ctx.n_outputs, 411)
    assert np.all(pkmm["k_nyquist_particles"] == pytest.approx(np.pi * 16 / 100))
    direct = load.run_products(RUN, 5, data=data)["spectra/mm"]
    filled = np.isfinite(pkmm["pk"][5])
    assert pkmm["n_modes"][5][filled].sum() == direct.data["n_modes"].data.sum()  # every shell on one node
    assert np.nansum(pkmm["pk"][5] * pkmm["n_modes"][5]) == pytest.approx(
        np.sum(direct.data["pk"].data * direct.data["n_modes"].data))
    cut = load.load_spectra("mm", zmax=100.0, release="v0.1", data=data)
    assert np.isfinite(cut["pk"][5][pkmm["k"] > np.pi * 16 / 100]).sum() == 0 < np.isfinite(cut["pk"][5]).sum()
    hh = load.load_spectra("hh", mdef="vir", zmax=10.0, release="v0.1", data=data)
    assert hh["pk"].shape == (len(hh["z"]), 411) and np.all(hh["mass_hi"] > hh["mass_lo"])
    with pytest.raises(ValueError, match="no spectrum 'xx': mm, hm or hh"):
        load.load_spectra("xx", release="v0.1", data=data)
    with pytest.raises(ValueError, match="mass definition 'x' is not one of"):
        load.load_spectra("hm", mdef="x", release="v0.1", data=data)

    again = release.build("v0.2", data, suite_path=tiny.suite_path)  # the same products give the same bytes
    for name in names:
        if name not in ("MANIFEST.json", "README.md"):
            assert release.sha256(dest / name) == release.sha256(again / name), name
    assert load.releases(data) == ["v0.1", "v0.2"] and load.release_dir(data=data) == again


def test_refusals(finished, tiny):
    ctx, data = finished
    with pytest.raises(release.ReleaseError, match="release '0.1': a version is v<MAJOR>.<MINOR>"):
        release.build("0.1", data, suite_path=tiny.suite_path)
    with pytest.raises(release.ReleaseError, match=r"no run of .*tests.yaml \(stage axial\) has finished"):
        release.build("v0.1", data, suite_path=tiny.suite_path, stage="axial")
    release.build("v0.1", data, suite_path=tiny.suite_path, stage="planck")
    with pytest.raises(release.ReleaseError, match="release v0.1 exists .*; a release is never replaced"):
        release.build("v0.1", data, suite_path=tiny.suite_path)
    rec = data / "ledger" / RUN / "output_002.json"
    d = json.loads(rec.read_text())
    d["info"]["sha256"] = "0" * 64
    rec.write_text(json.dumps(d))
    with pytest.raises(release.ReleaseError, match="out_002.h5 differs from the sha256 of its ledger record"):
        release.build("v0.2", data, suite_path=tiny.suite_path)
    assert not (data / "releases" / "v0.2").exists()
    with pytest.raises(ValueError, match="no training table 'pk'"):
        load.load_training_set("pk", release="v0.1", data=data)
    with pytest.raises(ValueError, match="mass definition '100c' is not one of"):
        load.load_training_set(mdef="100c", release="v0.1", data=data)
    with pytest.raises(FileNotFoundError, match=r"release v9.9 is not in .*releases \(v0.1\)"):
        load.release_dir("v9.9", data)
    with pytest.raises(FileNotFoundError, match="no release in"):
        load.release_dir(data=data / "nowhere")


def test_neutrino_runs_wait_for_p5(finished, tiny, monkeypatch):
    ctx, data = finished
    real = release.spec.load

    def with_nu(path):
        s = real(path)
        s["runs"][0]["m_nu_eV"] = 0.06
        return s

    monkeypatch.setattr(release.spec, "load", with_nu)
    with pytest.raises(release.ReleaseError, match=rf"runs with massive neutrinos \({RUN}\) need sigma\(M\) of P_cb"):
        release.build("v0.1", data, suite_path=tiny.suite_path)


def test_ratio_pairs(tmp_path):
    rel = tmp_path / "releases" / "v1.0"
    rel.mkdir(parents=True)
    runs = [{"id": f"{c}_{g}", "cosmology": c, "geometry": g, "code": "gadget4", "m_nu_eV": 0.0, "stage": "x"}
            for c, g in (("c00", "L1"), ("c03", "L1"), ("c03", "L2"), ("c00", "L3"))]
    (rel / "MANIFEST.json").write_text(json.dumps({"runs": runs}))
    assert load.ratio_pairs(data=tmp_path) == [("c03_L1", "c00_L1")]
    assert load.manifest(rel)["runs"][0]["id"] == "c00_L1"


def test_release_command(finished, tiny, monkeypatch, capsys):
    ctx, data = finished
    for k, v in tiny.env.items():
        monkeypatch.setenv(k, v)
    assert cli.main(["release", "build", "--suite", str(tiny.suite_path)]) == 2
    assert cli.main(["release", "build", "v0.1", "--suite", str(tiny.suite_path)]) == 0
    n_files = len(load.manifest("v0.1", data)["files"])
    assert capsys.readouterr().out.endswith(f"v0.1: 1 runs, {ctx.n_outputs} product files, {n_files} files\n")
    assert cli.main(["release", "build", "v0.1", "--suite", str(tiny.suite_path)]) == 1
    assert "release not built: release v0.1 exists" in capsys.readouterr().err
    assert cli.main(["release", "list"]) == 0 and capsys.readouterr().out.startswith("v0.1  1 runs  built ")


@pytest.mark.emu
def test_emu_hmf_contract(finished, tiny):
    """A release feeds emu_hmf: the columns of theta are its PARAMS, each row inside its box, and fsigma takes the
    arrays as they come."""
    emu = pytest.importorskip("emu_hmf")
    from emu_hmf import box
    from emu_hmf.model import HmfCorrection

    ctx, data = finished
    release.build("v0.1", data, suite_path=tiny.suite_path)
    rows = load.load_training_set("hmf", mdef="200m", zmax=2.0, min_particles=20, release="v0.1", data=data)
    assert tuple(box.PARAMS) == release.THETA == rows["theta_columns"]
    for th in np.unique(rows["theta"], axis=0):
        box.check(dict(zip(box.PARAMS, th, strict=True)))
    model = HmfCorrection()
    for z in np.unique(rows["z"]):
        sel = rows["z"] == z
        f = np.asarray(model.fsigma(rows["sigma"][sel], rows["theta"][sel][0], float(z)))
        assert f.shape == (sel.sum(),) and np.all(np.isfinite(f)) and np.all(f > 0)
    assert emu.__name__ == "emu_hmf"


@pytest.mark.emu
def test_emu_pk_grid_contract():
    grid = pytest.importorskip("emu_pk.grid")
    assert release.K_GRID == (grid.K_MIN, grid.K_MAX, grid.N_K)
    np.testing.assert_array_equal(release.k_grid(), grid.k_grid())
