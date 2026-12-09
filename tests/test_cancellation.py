"""The cancellation test C8 (prod_dmo_nbody.cancellation): its suite, the counts per sub-cube and D_c."""

import gzip
import json

import numpy as np
import pytest

from prod_dmo_nbody import cancellation
from prod_dmo_nbody.analysis.hmf import MASS_EDGES
from prod_dmo_nbody.config import run as run_config
from prod_dmo_nbody.io import rockstar
from prod_dmo_nbody.site import resolve
from prod_dmo_nbody.suite import spec

KRAKEN = {"HOME": "/h", "USER": "u", "PDN_SITE": "kraken-cpu", "PDN_PROJECT": "p"}


@pytest.fixture(scope="module")
def c8():
    return cancellation.suite(spec.load(spec.DEFAULT_PATH), 480.0, 188)


def test_the_suite_of_the_test(c8):
    base = spec.load(spec.DEFAULT_PATH)
    ids = cancellation.run_ids(480.0, 188)
    assert ids == {"c00": ("c00_L0480_N0188", "c00_L0480_N0752"), "c02": ("c02_L0480_N0188", "c02_L0480_N0752"),
                   "c10": ("c10_L0480_N0188", "c10_L0480_N0752")}
    assert [r["id"] for r in c8["runs"]] == [x for c in ids.values() for x in c]
    assert c8["seed"] == base["seed"] and c8["outputs"]["n"] == 9
    assert c8["outputs"]["a"][0] == base["outputs"]["a"][0] and c8["outputs"]["a"][-1] == pytest.approx(1.0)
    assert all(min(abs(np.array(c8["outputs"]["a"]) - x)) < 0.01 for x in cancellation.A_OUT)
    assert c8["policies"]["initial_conditions"] == base["policies"]["initial_conditions"]
    assert c8["policies"]["lightcone"]["enabled"] == "none"
    assert all(r["catalogues"] == "full" and r["lightcone"] is False and r["nodes"] == 1 for r in c8["runs"])
    cos = {c["id"]: c for c in c8["cosmologies"]}
    assert cos["c02"]["omega_m"] > cos["c00"]["omega_m"] == cos["c10"]["omega_m"]
    assert cos["c10"]["A_s_1e9"] > cos["c00"]["A_s_1e9"]


@pytest.mark.parametrize("rid", ["c00_L0480_N0188", "c02_L0480_N0752", "c10_L0480_N0752"])
def test_the_files_of_its_runs_on_kraken(c8, rid):
    f = run_config.files(c8, rid, resolve(env=KRAKEN), "x")
    meta = json.loads(f["run.json"])
    assert "NGENIC_FIX_MODE_AMPLITUDES" in f["Config.sh"] and "LIGHTCONE" not in f["Config.sh"]
    assert len(f["outputs.txt"].split()) == 9 and meta["resources"]["nodes"] == 1
    n = int(rid[-4:])
    assert f"NGENIC={n}" in f["Config.sh"] and f"PMGRID={2 * n}" in f["Config.sh"]
    assert 250 * n**3 < 672e9  # the fine box fits the memory of one node at 250 B per particle


def test_cell_counts_keep_the_distinct_haloes():
    cat = {"X": np.array([10.0, 10.1, 90.0, 60.0]), "Y": np.array([10.0, 10.0, 90.0, 20.0]),
           "Z": np.array([10.0, 10.0, 90.0, 80.0]), "Rvir": np.array([500.0, 100.0, 300.0, 300.0]),
           "Mvir": np.array([1e14, 1e12, 3e13, 2e13]), "M200b": np.array([1.1e14, 1.1e12, 3.2e13, 2.2e13])}
    c = cancellation.cell_counts(cat, 100.0, 2)
    assert c.shape == (8, len(MASS_EDGES) - 1) and c.sum() == 3  # the second halo lies inside the first
    b = np.digitize([1.1e14, 3.2e13, 2.2e13], MASS_EDGES) - 1
    assert c[0, b[0]] == 1 and c[7, b[1]] == 1 and c[5, b[2]] == 1  # cells (0,0,0), (1,1,1), (1,0,1)


def _cells(rng, mean, deficit, ncell=27, nbins=4):
    fine = rng.poisson(mean, (ncell, nbins))
    coarse = rng.binomial(fine, deficit)  # the coarse box finds a fraction of the fine box's haloes
    return coarse, fine


def test_dc_and_its_jackknife():
    rng = np.random.default_rng(5)
    sel = np.array([True, True, False, False])
    cc, cf = _cells(rng, 400, 0.80)
    pc, pf = _cells(rng, 500, 0.80)
    d, e, nc, nf = cancellation.dc(cc, cf, pc, pf, sel)
    assert nc == cc[:, sel].sum() and nf == cf[:, sel].sum()
    assert abs(d - 1) < 3 * e and 0.001 < e < 0.02
    cc2, cf2 = _cells(rng, 400, 0.76)  # a deficit 5 per cent deeper in cosmology c
    d2, e2, _, _ = cancellation.dc(cc2, cf2, pc, pf, sel)
    assert d2 == pytest.approx(0.95, abs=4 * e2) and (1 - d2) > 5 * e2
    d0, e0, _, _ = cancellation.dc(cc, cf, cc, cf, sel)  # the same boxes: D = 1 exactly, no scatter
    assert d0 == 1.0 and e0 == 0.0
    nan = cancellation.dc(cc * 0, cf, pc, pf, sel)
    assert np.isnan(nan[0]) and nan[2] == 0


def test_joint_keeps_the_correlation_of_the_outputs():
    """Copies of one output carry no new information: the mean keeps the error of one output."""
    rng = np.random.default_rng(7)
    sel = np.array([True, True, False, False])
    cc, cf = _cells(rng, 400, 0.78)
    pc, pf = _cells(rng, 500, 0.80)
    d, dj, _, _ = cancellation.dc_cells(cc, cf, pc, pf, sel)
    e = cancellation.dc(cc, cf, pc, pf, sel)[1]
    same = cancellation.joint([d, d, d], [dj, dj, dj])
    assert same["mean"] == pytest.approx(d) and same["mean_err"] == pytest.approx(e)
    assert np.allclose(same["corr"], 1.0) and np.isnan(same["chi2"])  # a singular covariance gives no chi^2
    # independent outputs: the mean's error falls as 1/sqrt(p), and the GLS error is near it
    ind = [cancellation.dc_cells(*_cells(rng, 400, 0.78), pc, pf, sel) for _ in range(3)]
    j = cancellation.joint([x[0] for x in ind], [x[1] for x in ind])
    errs = np.sqrt(np.diag(j["cov"]))
    assert j["n_cells"] == 27 and j["dof"] == 3
    assert j["mean_err"] == pytest.approx(np.sqrt(np.sum(np.asarray(j["cov"]))) / 3)
    assert j["mean_err"] < 0.8 * errs.mean() and j["gls_err"] <= errs.min()
    assert j["chi2"] > 0 and abs(j["gls"] - j["mean"]) < 3 * j["gls_err"]


def test_measure_on_catalogues(tmp_path, c8):
    """measure() pairs the catalogues of the six runs output by output; identical boxes give D = 1."""
    rng = np.random.default_rng(1)
    ids = cancellation.run_ids(480.0, 188)
    n = 3000
    cat = {c: np.zeros(n) for c in rockstar.COLUMNS}
    cat.update({"ID": np.arange(n), "X": rng.uniform(0, 480, n), "Y": rng.uniform(0, 480, n),
                "Z": rng.uniform(0, 480, n), "Rvir": np.full(n, 1.0), "Mvir": 10 ** rng.uniform(13.2, 14.5, n)})
    cat["M200b"], cat["M200c"] = 1.1 * cat["Mvir"], 0.8 * cat["Mvir"]
    for pair in ids.values():
        for rid in pair:
            d = tmp_path / "runs" / rid / "catalogues"
            d.mkdir(parents=True)
            for k, a in ((3, 0.5), (8, 1.0)):
                plain = tmp_path / "x.list"
                rockstar.write_out_list(plain, a, cat)
                with open(plain, "rb") as fi, gzip.open(d / f"out_{k}.list.gz", "wb") as fo:
                    fo.write(fi.read())
    res = cancellation.measure(tmp_path, c8, jack=2)
    assert [(r["output"], r["cosmology"]) for r in res["rows"]] == [(3, "c02"), (3, "c10"), (8, "c02"), (8, "c10")]
    assert all(r["D"] == 1.0 and r["D_err"] == 0.0 and r["deficit_coarse"] == 1.0 for r in res["rows"])
    j = res["joint"]["c02"][0]  # the outputs at z <= 0.5: output 8 alone, so the z <= 1 combination
    assert len(res["joint"]["c02"]) == 1 and j["zmax"] == 1.0 and j["outputs"] == [3, 8] and j["mean"] == 1.0
    r02 = res["rows"][0]
    mp = res["particle_mass"]["c02"]
    assert 20 * mp <= r02["mass_range"][1] and r02["mass_range"][0] <= 50 * mp and r02["bins"] >= 3
    assert res["particle_mass"]["c02"] > res["particle_mass"]["c00"] == res["particle_mass"]["c10"]


def test_ratio_of_ratios_and_its_poisson_error():
    sel = np.array([True, True, False])
    d, e, nc, nf = cancellation.ratio_of_ratios([50, 50, 9], [100, 100, 9], [100, 100, 9], [100, 100, 9], sel)
    assert (d, nc, nf) == (0.5, 100, 200)
    assert e == pytest.approx(0.5 * np.sqrt(1 / 100 + 1 / 200 + 1 / 200 + 1 / 200))
    d, e, _, _ = cancellation.ratio_of_ratios([0, 0, 1], [1, 1, 1], [1, 1, 1], [1, 1, 1], sel)
    assert np.isnan(d) and np.isnan(e)


def test_window_bins_count_the_particles_at_the_bin_centre():
    sel = cancellation.window_bins(1e10, (20.0, 50.0))
    centre = np.sqrt(cancellation.MASS_EDGES[1:] * cancellation.MASS_EDGES[:-1])[sel] / 1e10
    assert centre.min() >= 20 and centre.max() < 50 and sel.sum() == 4


def test_calibration_of_independent_cells_is_one():
    rng = np.random.default_rng(1)
    nb = len(cancellation.MASS_EDGES) - 1
    mu = np.zeros(nb)
    mu[40:50] = 400.0
    counts = {(c, j): rng.poisson(mu, size=(64, nb)) for c in ("c00", "c02") for j in (0, 1)}
    cnt = {"runs": {"c00": (), "c02": ()}, "particle_mass": {"c00": 1e10, "c02": 1e10},
           "outputs": {8: {"a": 1.0, "counts": counts}}}
    f = cancellation.calibration(cnt, windows=((1e3, 1e4),))
    assert f[(1e3, 1e4)] == pytest.approx(1.0, abs=0.25)


def test_pair_table_matches_outputs_in_z_and_combines_them(tmp_path):
    nb = len(cancellation.MASS_EDGES) - 1
    base = np.zeros(nb, np.int64)
    base[30:34] = 1000

    def runs(f):
        return {"c00": {1: (0.5, base), 2: (0.0, base)}, "c02": {1: (0.5, base * f), 2: (0.0, base * f)}}

    coarse, fine = runs(2), runs(1)
    fine["c02"] = {7: (0.5004, base), 9: (0.0, base), 5: (3.0, base)}
    fine["c00"] = {7: (0.5004, base), 9: (0.0, base)}
    t = cancellation.pair_table(coarse, fine, {"c00": 1e9, "c02": 1e9}, windows=((1e3, 1e4),),
                                scale={(1e3, 1e4): 0.5})
    assert [r["output"] for r in t["rows"]] == [1, 2]
    assert all(r["D"] == 2.0 for r in t["rows"])
    j = t["joint"][0]
    assert j["D"] == 2.0 and j["outputs"] == [1, 2] and j["N_coarse"] == 2 * 2 * 4000 and j["N_fine"] == 2 * 4000
    assert j["D_err"] == pytest.approx(0.5 * 2 * np.sqrt(1 / 8000 + 3 / 4000) / np.sqrt(2))


def test_product_counts_skip_an_output_without_haloes_and_refuse_other_bins(tmp_path):
    import h5py
    nb = len(cancellation.MASS_EDGES) - 1
    with h5py.File(tmp_path / "out_000.h5", "w") as f:
        f.attrs["a"] = 0.02
    with h5py.File(tmp_path / "out_003.h5", "w") as f:
        f.attrs["a"] = 0.5
        f["hmf/200m/mass_edges"] = cancellation.MASS_EDGES
        f["hmf/200m/counts"] = np.arange(nb)
    out = cancellation.product_counts(tmp_path)
    assert list(out) == [3] and out[3][0] == pytest.approx(1.0) and out[3][1][5] == 5
    with h5py.File(tmp_path / "out_004.h5", "w") as f:
        f.attrs["a"] = 1.0
        f["hmf/200m/mass_edges"] = cancellation.MASS_EDGES * 2
        f["hmf/200m/counts"] = np.arange(nb)
    with pytest.raises(ValueError, match="mass bins differ"):
        cancellation.product_counts(tmp_path)
