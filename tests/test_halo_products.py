"""Rockstar catalogues and the products of one output."""

import gzip
import shutil

import numpy as np
import pytest

from prod_dmo_nbody.analysis import bias as bias_mod
from prod_dmo_nbody.analysis import output
from prod_dmo_nbody.io import rockstar, snapshots


def catalogue(n=5, a=0.5):
    cat = {c: np.zeros(n) for c in rockstar.COLUMNS}
    cat.update({"ID": np.arange(n), "Mvir": np.array([1e14, 1e12, 1e13, 5e11, 2e12])[:n],
                "Rvir": np.full(n, 1000.0), "X": np.array([0.5, 1.2, 50.0, 99.8, 30.0])[:n],
                "Y": np.full(n, 1.0), "Z": np.full(n, 1.0)})
    cat["M200b"], cat["M200c"], cat["M500c"] = 1.2 * cat["Mvir"], 0.8 * cat["Mvir"], 0.5 * cat["Mvir"]
    return cat


def test_out_list_round_trip(tmp_path):
    p = rockstar.write_out_list(tmp_path / "out_7.list", 0.5, catalogue())
    assert rockstar.out_list(tmp_path, 7) == p and rockstar.scale_factor(p) == 0.5
    assert rockstar.columns(p)[:3] == ["ID", "DescID", "Mvir"]
    cat = rockstar.read(p, ("Mvir", "X"))
    assert cat["Mvir"][2] == 1e13 and cat["X"][3] == pytest.approx(99.8)
    np.testing.assert_allclose(rockstar.masses(rockstar.read(p), "200m"), 1.2 * catalogue()["Mvir"])
    with pytest.raises(KeyError, match="no column Vpeak"):
        rockstar.read(p, ("Vpeak",))
    with pytest.raises(ValueError, match="unknown mass definition '200b'"):
        rockstar.masses(cat, "200b")
    with open(p, "rb") as src, gzip.open(tmp_path / "out_8.list.gz", "wb") as dst:
        shutil.copyfileobj(src, dst)
    assert rockstar.out_list(tmp_path, 8).name == "out_8.list.gz"
    assert rockstar.scale_factor(tmp_path / "out_8.list.gz") == 0.5
    with pytest.raises(FileNotFoundError, match="no catalogue of output 9"):
        rockstar.out_list(tmp_path, 9)
    (tmp_path / "bad.list").write_text("#ID Mvir\n1 2\n")
    with pytest.raises(ValueError, match="no '#a = ' line"):
        rockstar.scale_factor(tmp_path / "bad.list")
    (tmp_path / "hdr.list").write_text("#ID(1) Mvir(2)\n#a = 0.25\n")
    assert rockstar.columns(tmp_path / "hdr.list") == ["ID", "Mvir"]
    assert rockstar.scale_factor(tmp_path / "hdr.list") == 0.25


def test_empty_catalogue(tmp_path):
    import warnings

    p = rockstar.write_out_list(tmp_path / "out_1.list", 0.17, {c: np.zeros(0) for c in rockstar.COLUMNS})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cat = rockstar.read(p)
    assert cat["Mvir"].shape == (0,)
    groups, n_hosts = output.halo_groups(p, 100.0, 1e10)
    assert n_hosts == 0 and all(g.data["counts"].data.sum() == 0 for g in groups) and groups[0].problems() == []


def test_flag_hosts():
    c = catalogue()
    pos = np.stack([c["X"], c["Y"], c["Z"]], axis=1)
    # 1e12 at 0.7 Mpc/h and 5e11 at 0.7 Mpc/h across the periodic boundary lie within 1 Mpc/h of the 1e14 halo
    host = rockstar.flag_hosts(pos, 1e-3 * c["Rvir"], c["Mvir"], 100.0)
    assert host.tolist() == [True, False, True, False, True]
    assert rockstar.flag_hosts(np.zeros((0, 3)), np.zeros(0), np.zeros(0), 100.0).tolist() == []


def reference_ultimate_hosts(pos, rvir, mass, box):
    """The loop over scipy's ``query_ball_point`` that :func:`rockstar.ultimate_hosts` replaced (before R28)."""
    from scipy.spatial import cKDTree

    n = len(mass)
    up = np.full(n, -2, dtype=np.int64)
    order = np.argsort(-np.asarray(mass), kind="stable")
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    wrapped = np.mod(pos, box)
    tree = cKDTree(wrapped, boxsize=box)
    for i, near in zip(order, tree.query_ball_point(wrapped[order], np.asarray(rvir)[order]), strict=True):
        if up[i] == -2:
            up[i] = -1
        root = i if up[i] == -1 else up[i]
        near = np.asarray(near, dtype=np.int64)
        near = near[(rank[near] > rank[i]) & (up[near] == -2)]
        up[near] = root
    return up


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_ultimate_hosts_equal_the_loop_over_query_ball_point(seed):
    rng = np.random.default_rng(seed)
    box, n_cl = 100.0, 300
    centres = rng.uniform(-1.0, box + 1.0, (n_cl, 3))  # some outside the box, wrapped by both
    centres[:20, 0] = rng.choice([0.0, box - 1e-12, 1e-12, 0.5 * box], 20)  # on the edges and at half the box
    pos = np.concatenate([centres, centres[rng.integers(0, n_cl, 3000)] + rng.normal(0, 0.6, (3000, 3))])
    mass = 10 ** rng.uniform(10, 15, len(pos))
    mass[5:15] = mass[4]  # ties, broken by the order of the catalogue
    rvir = 0.05 + 1.5 * (mass / 1e15) ** (1 / 3)
    rvir[:30] = 49.0 + rng.uniform(0, 2, 30)  # radii across most of the box and beyond half of it
    other = rng.integers(0, len(pos), 40)  # radii exactly at the distance of another halo
    d = np.mod(pos[other] - pos[other[::-1]] + box / 2, box) - box / 2
    rvir[other] = np.sqrt((d**2).sum(axis=1))
    got = rockstar.ultimate_hosts(pos, rvir, mass, box)
    np.testing.assert_array_equal(got, reference_ultimate_hosts(pos, rvir, mass, box))
    assert (got == -1).sum() == rockstar.flag_hosts(pos, rvir, mass, box).sum()
    assert rockstar.ultimate_hosts(np.zeros((0, 3)), np.zeros(0), np.zeros(0), box).tolist() == []


def test_the_reader_equals_loadtxt_and_falls_back_to_it(tmp_path):
    rng = np.random.default_rng(7)
    cat = {c: rng.lognormal(3, 4, 500) * rng.choice([-1, 1], 500) for c in rockstar.COLUMNS}
    cat["ID"] = np.arange(500.0)
    p = rockstar.write_out_list(tmp_path / "out_3.list", 0.5, cat)
    cols = rockstar.columns(p)
    ref = np.loadtxt(p, comments="#", usecols=[cols.index(n) for n in rockstar.COLUMNS])
    got = rockstar.read(p)
    for i, n in enumerate(rockstar.COLUMNS):
        np.testing.assert_array_equal(got[n], ref[:, i])  # bit for bit
    with open(p, "rb") as src, gzip.open(tmp_path / "out_3.list.gz", "wb") as dst:
        shutil.copyfileobj(src, dst)
    np.testing.assert_array_equal(rockstar.read(tmp_path / "out_3.list.gz")["Mvir"], ref[:, cols.index("Mvir")])
    spaced = tmp_path / "spaced.list"  # two spaces between the columns: loadtxt reads it
    spaced.write_text("".join(line.replace(" ", "  ") if not line.startswith("#") else line
                              for line in p.read_text().splitlines(keepends=True)))
    np.testing.assert_array_equal(rockstar.read(spaced)["X"], ref[:, cols.index("X")])
    lines = p.read_text().splitlines(keepends=True)  # only a later line has an empty field: no NaN either
    lines[-1] = lines[-1].replace(" ", "  ", 1)
    late = tmp_path / "late.list"
    late.write_text("".join(lines))
    np.testing.assert_array_equal(rockstar.read(late)["Mvir"], ref[:, cols.index("Mvir")])


def test_products_of_a_poisson_output(tmp_path):
    n, box, m_p = 16, 100.0, 2e10
    rng = np.random.default_rng(3)
    pos = rng.uniform(0, box, (n**3, 3))
    files = snapshots.write_snapshot(tmp_path / "snapdir_002", 2, 0.5, box, m_p, pos, np.zeros_like(pos),
                                     np.arange(n**3), 3, 0.3, 0.7)
    cat = rockstar.write_out_list(tmp_path / "out_2.list", 0.5, catalogue())
    groups, info = output.products(files, box=box, n=n, particle_mass=m_p, catalogue=cat)
    by = {g.path: g for g in groups}
    expect = ["spectra/mm", "spectra/modes"]
    for m in ("vir", "200m", "200c", "500c"):
        expect += [f"hmf/{m}", f"conc/{m}"]
    expect += ["halotable/table"] + [f"halotable/mc/{m}" for m in ("vir", "200m", "200c", "500c")]
    expect += ["halotable/mxs/vir", "halotable/mxs/200m"]
    expect += ["halostats/bias2", "halostats/modes", "halostats/secondary", "subhalos", "alignments",
               "profiles/200m"]
    for m in ("vir", "200m", "200c", "500c"):
        expect += [f"spectra/hm/{m}", f"spectra/hh/{m}", f"bias/{m}", f"spectra/hm_thr/{m}", f"spectra/hh_thr/{m}",
                   f"bias_thr/{m}"]
    assert list(by) == expect
    # 16^3 particles in 100 Mpc/h: k_Nyq = 0.503 h/Mpc; P_mm to 4 k_Nyq over folds 1, 4, 16; the haloes to k_Nyq
    k_nyq = np.pi * 16 / 100.0
    assert info["folds"] == [1, 4, 16] and info["halo_folds"] == [1, 4]
    mm = by["spectra/mm"]
    assert mm.attrs["kmax"] == pytest.approx(4 * k_nyq) and mm.attrs["k_nyquist_particles"] == pytest.approx(k_nyq)
    assert 0.5 * np.pi * 16 * 4 / 100 < mm.data["k"].data.max() <= 4 * k_nyq
    assert set(mm.data["fold"].data) == {1, 4, 16}
    hm = by["spectra/hm/vir"]
    assert list(hm.attrs["folds"]) == [1, 4] and hm.attrs["kmax"] == pytest.approx(k_nyq)
    assert 0.5 * np.pi * 16 / 100 < hm.data["k"].data.max() <= k_nyq and set(hm.data["fold"].data) == {1, 4}
    assert np.all(np.diff(hm.data["k"].data) > 0)
    assert hm.data["n_halos"].data.tolist() == [3] and hm.data["pk"].data.shape == (1, len(hm.data["k"].data))
    assert hm.data["mass_edges"].data[0] == pytest.approx(50 * m_p, rel=0.12)
    bv = by["bias/vir"].data
    # 3 Poisson haloes: the one shell below 0.08 h/Mpc has a negative fit variance, so no fit; the means use it
    assert np.isnan(bv["b_fit_hm"].data).all() and bv["n_k_fit_hm"].data.tolist() == [0]
    assert bv["n_k_fit_hm_k012"].data.tolist() == [1] and np.isnan(bv["b_fit_hm_k012"].data).all()
    assert bv["n_k_mean_hm"].data.tolist() == [1] == bv["n_k_mean_hh"].data.tolist()
    assert np.isfinite(bv["b_mean_hm"].data).all() and bv["b_mean_hm_err"].data[0] > 0
    methods = "fit_hm,fit_hm_min3,fit_hm_k012,mean_hm,mean_hh"
    assert by["bias/vir"].attrs["methods"] == methods == ",".join(bias_mod.METHODS)
    assert all(g.problems() == [] for g in groups)
    mm = by["spectra/mm"]
    ratio = mm.data["pk"].data / mm.attrs["shot_noise"]
    assert mm.attrs["shot_noise"] == box**3 / n**3 and abs(np.average(ratio, weights=mm.data["n_modes"].data) - 1) < 0.1
    assert by["hmf/vir"].data["counts"].data.sum() == 3 and info["n_distinct_haloes"] == 3
    assert info["n_particles"] == n**3 and info["ng"] == 16 and info["kmax_modes"] == pytest.approx(2 * np.pi / box * 7)
    assert by["spectra/modes"].attrs["kmax"] == info["kmax_modes"]
    g0, i0 = output.products(files, box=box, n=n, particle_mass=m_p)
    assert [g.path for g in g0] == ["spectra/mm", "spectra/modes"] and "n_distinct_haloes" not in i0
    with pytest.raises(ValueError, match=r"the snapshot holds 4096 particles, the run 17\^3 = 4913"):
        output.products(files, box=box, n=17, particle_mass=m_p, ng=16)


def test_mesh_and_mode_sizes():
    assert output.mesh_size(420) == 420 and output.mesh_size(5145) == 1024
    assert output.k_modes(262.0, 1024) == 1.0 and output.k_modes(1310.0, 1024) == 0.5
    assert output.k_modes(2896.0, 420) == 0.2
    attrs = output.root_attrs("r", 4, 0.25, "sha", "v")
    assert attrs["z"] == 3.0 and attrs["format"] == "prod_dmo_nbody.products/1" and attrs["output"] == 4


def test_merger_tree_config():
    from prod_dmo_nbody.config import ctrees

    lines = ctrees.scales([(3, 0.5, 30000), (1, 0.25, 900), (2, 0.4, 20000)])
    assert lines == ["2 0.400000\n", "3 0.500000\n"]
    cfg = ctrees.merger_tree_cfg(omega_m=0.3089, h=0.6774, box=100.0, particle_mass=2.61572e12, inbase="/w",
                                 outbase="/w", n_scales=131, total_bytes=int(5.4e11))
    d = dict(line.split("#")[0].replace(" ", "").split("=", 1) for line in cfg.splitlines() if "=" in line)
    assert d["BOX_DIVISIONS"] == "6" and d["MIN_TIMESTEPS_TRACKED"] == "3" and d["MIN_TIMESTEPS_SUB_TRACKED"] == "6"
    assert d["MAX_PHANTOM"] == "3" and d["MAX_PHANTOM_SMALL"] == "1" and d["MASS_RES_OK"] == "2.61572e+15"
    assert d["Ol"] == "0.6911" and d["SCALEFILE"] == '"/w/outputs/scales.txt"' and d["BOX_WIDTH"] == "100.0"
    small = ctrees.merger_tree_cfg(omega_m=0.3, h=0.7, box=1.0, particle_mass=1.0, inbase="i", outbase="o",
                                   n_scales=5, total_bytes=1)
    assert "BOX_DIVISIONS=1\n" in small and "MIN_TIMESTEPS_SUB_TRACKED = 1\n" in small
    assert "MAX_PHANTOM_SMALL=1\n" in small


def test_bias_of_the_matter_itself_is_one():
    from prod_dmo_nbody.analysis import bias
    from prod_dmo_nbody.analysis.mesh import Mesh

    box, ng = 100.0, 32
    rng = np.random.default_rng(5)
    pos = np.concatenate([rng.normal(50, 8, (3000, 3)), rng.uniform(0, box, (6000, 3))]) % box
    d_m = Mesh(box, ng).add(pos).modes()
    edges = np.array([1e12, 1e13, 1e14])
    res = bias.halo_spectra(d_m, box, ng, pos, np.full(len(pos), 2e12), edges)
    b = int(np.flatnonzero(res["n_halos"])[0])
    assert res["n_halos"][b] == len(pos) and res["mean_mass"][b] == pytest.approx(2e12)
    np.testing.assert_allclose(res["p_hm"][b], res["p_mm"], rtol=1e-12)
    np.testing.assert_allclose(res["p_hh"][b], res["p_mm"], rtol=1e-12)
    assert np.isnan(res["p_hm"][b + 1]).all() and np.isnan(res["shot_noise"][b + 1])
    assert res["shot_noise"][b] == pytest.approx(box**3 / len(pos))
    assert res["k"].max() <= 0.5 * np.pi * ng / box
    gs = bias.groups("200m", res, edges, ng=ng)
    assert [g.path for g in gs] == ["spectra/hm/200m", "spectra/hh/200m", "bias/200m"]
    assert all(g.problems() == [] for g in gs)
    # on a folded mesh too, and joined over the folds
    d_4 = Mesh(box, ng, 4).add(pos).modes()
    res4 = bias.halo_spectra(d_4, box, ng, pos, np.full(len(pos), 2e12), edges, fold=4)
    joined = bias.join([res4, res], kmax=2.0)
    np.testing.assert_allclose(joined["p_hm"][b], joined["p_mm"], rtol=1e-12)
    assert joined["folds"] == [1, 4] and np.all(np.diff(joined["k"]) > 0) and joined["k"].max() <= 2.0
    assert joined["k"].max() > 0.5 * np.pi * ng / box and set(joined["fold"]) == {1, 4}
    assert joined["p_hh"].shape == (2, len(joined["k"]))
    gj = bias.groups("200m", joined, edges, ng=ng, kmax=2.0)
    assert gj[0].attrs["folds"] == [1, 4] and all(g.problems() == [] for g in gj)


def test_threshold_spectra_are_the_weighted_sums_of_the_bins():
    from prod_dmo_nbody.analysis import bias
    from prod_dmo_nbody.analysis.mesh import Mesh

    box, ng = 100.0, 32
    rng = np.random.default_rng(7)
    pos = rng.uniform(0, box, (4000, 3))
    d_m = Mesh(box, ng).add(pos).modes()
    masses = 10 ** rng.uniform(12, 14, len(pos))
    edges = np.array([1e12, 1e13, 3e13, 1e15])
    thr = bias.thresholds_of(edges)
    assert thr.tolist() == [1e12, 1e13, 3e13]
    res = bias.halo_spectra(d_m, box, ng, pos, masses, edges, thresholds=thr)
    assert res["n_halos_thr"].tolist() == [int((masses >= t).sum()) for t in thr]
    assert res["n_halos_thr"][0] == len(pos) == res["n_halos"].sum()
    for j in range(len(thr)):  # delta of the union = count-weighted mean of the bins' delta
        n = res["n_halos"][j:]
        np.testing.assert_allclose(res["p_hm_thr"][j], n @ res["p_hm"][j:] / n.sum(), rtol=1e-10)
    np.testing.assert_allclose(res["p_hh_thr"][-1], res["p_hh"][-1], rtol=1e-12)
    joined = bias.join([res], kmax=1.0)
    gs = bias.groups("200m", joined, edges, ng=ng, kmax=1.0)
    assert [g.path for g in gs] == ["spectra/hm/200m", "spectra/hh/200m", "bias/200m", "spectra/hm_thr/200m",
                                    "spectra/hh_thr/200m", "bias_thr/200m"]
    assert all(g.problems() == [] for g in gs)
    assert "p_hm_thr" not in bias.halo_spectra(d_m, box, ng, pos, masses, edges)


def test_folds_of_the_suite():
    from prod_dmo_nbody.analysis import output

    # L0261_N5145: 4 k_Nyq = 248 h/Mpc needs fold 64 of a 1024^3 mesh; the haloes reach 10 h/Mpc with fold 4
    assert output.kmax_matter(261.0, 5145) == pytest.approx(4 * np.pi * 5145 / 261)
    assert output.folds_for(261.0, 1024, output.kmax_matter(261.0, 5145)) == (1, 4, 16, 64)
    assert output.kmax_halo(261.0, 5145) == 10.0 and output.folds_for(261.0, 1024, 10.0) == (1, 4)
    # L2896_N0420: k_Nyq = 0.456 h/Mpc
    assert output.folds_for(2896.0, 420, output.kmax_matter(2896.0, 420)) == (1, 4, 16)
    assert output.folds_for(2896.0, 420, output.kmax_halo(2896.0, 420)) == (1, 4)
    assert output.kmax_matter(10.0, 4096) == 300.0


def test_fit_of_b0_and_b2():
    from prod_dmo_nbody.analysis import bias

    k = np.linspace(0.005, 0.2, 40)
    n = 4 * np.pi * (k / 0.005) ** 2
    p_mm = 1e4 / (1 + (k / 0.05) ** 2)
    b_true = 1.5 + 2.0 * k**2
    shot = 300.0
    b0, e0, b2, e2, chi2, nk = bias.fit_b0(k, n, p_mm, b_true * p_mm, b_true**2 * p_mm + shot)
    assert nk == 16 and b0 == pytest.approx(1.5, abs=1e-12) and b2 == pytest.approx(2.0, abs=1e-9)
    assert chi2 == pytest.approx(0.0, abs=1e-20) and 0 < e0 < 0.05 and e2 > 0
    out = bias.fit_b0(k, n, p_mm, b_true * p_mm, b_true**2 * p_mm + shot, kfit=0.01)
    assert np.isnan(out[:5]).all() and out[5] == 2


def test_mean_bias_by_both_spectra_and_the_methods():
    from prod_dmo_nbody.analysis import bias
    from prod_dmo_nbody.io import schema

    k = np.linspace(0.005, 0.2, 40)
    n = 4 * np.pi * (k / 0.005) ** 2
    p_mm = 1e4 / (1 + (k / 0.05) ** 2)
    shot = 300.0
    for spectrum in ("hm", "hh"):  # a scale-independent bias of 1.7 is recovered exactly by both estimators
        b, e, nk = bias.mean_bias(k, n, p_mm, 1.7 * p_mm, 1.7**2 * p_mm + shot, shot, 0.1, spectrum)
        assert b == pytest.approx(1.7, rel=1e-12) and nk == 20 and 0 < e < 0.05
    e_hm = bias.mean_bias(k, n, p_mm, 1.7 * p_mm, 1.7**2 * p_mm + shot, shot, 0.1, "hm")[1]
    e_hh = bias.mean_bias(k, n, p_mm, 1.7 * p_mm, 1.7**2 * p_mm + shot, shot, 0.1, "hh")[1]
    assert e_hh > e_hm  # the sample variance cancels in P_hm / P_mm only
    assert np.isnan(bias.mean_bias(k, n, p_mm, p_mm, p_mm, shot, 0.001)[0])
    with pytest.raises(ValueError, match="unknown spectrum 'mm': 'hm' or 'hh'"):
        bias.mean_bias(k, n, p_mm, p_mm, p_mm, shot, 0.1, "mm")
    assert schema.BIAS_METHODS == {m: v["kind"] for m, v in bias.METHODS.items()}


def test_radius_and_concentration():
    from prod_dmo_nbody import cosmology
    from prod_dmo_nbody.analysis import conc

    m, om = 1e14, 0.3089
    r200m = cosmology.radius(m, "200m", 0.5, om)
    assert 4 / 3 * np.pi * r200m**3 * 200 * om * cosmology.RHO_CRIT == pytest.approx(m)
    r200c = cosmology.radius(m, "200c", 1.0, om)
    assert 4 / 3 * np.pi * r200c**3 * 200 * cosmology.RHO_CRIT == pytest.approx(m)
    assert cosmology.delta_vir(1.0, om) == pytest.approx(18 * np.pi**2 + 82 * (om - 1) - 39 * (om - 1) ** 2)
    assert cosmology.delta_vir(1e-3, om) == pytest.approx(18 * np.pi**2, rel=1e-6)
    assert cosmology.radius(m, "500c", 1.0, om) < r200c < cosmology.radius(m, "vir", 1.0, om) < r200m * 1.5
    with pytest.raises(ValueError, match="unknown mass definition '200b'"):
        cosmology.radius(m, "200b", 1.0)
    c = conc.concentrations(np.array([m, m]), np.array([r200c / 5, 0.0]), "200c", 1.0, om)
    assert c[0] == pytest.approx(5.0) and np.isnan(c[1])
    rng = np.random.default_rng(1)
    masses = np.concatenate([np.full(400, 1e13), np.full(3, 1e15)])
    cs = np.exp(rng.normal(np.log(6.0), 0.3, len(masses)))
    edges = np.array([1e12, 1e14, 1e16])
    st = conc.statistics(masses, cs, edges)
    b = 0
    assert st["n_halos"][b] == 400 and abs(st["mean_lnc"][b] - np.log(6.0)) < 3 * 0.3 / 20
    assert st["sigma_lnc"][b] == pytest.approx(0.3, rel=0.1) and st["c16"][b] < st["c50"][b] < st["c84"][b]
    b15 = 1
    assert st["n_halos"][b15] == 3 and np.isnan(st["mean_lnc"][b15])
    assert conc.group("vir", st, 1e10, edges).problems() == []


def test_adaptive_bins_hold_200_haloes():
    from prod_dmo_nbody.analysis import bias

    rng = np.random.default_rng(2)
    m = 1e12 * rng.uniform(0, 1, 1050) ** (-1 / 0.9)
    edges = bias.adaptive_edges(m, 1e12)
    counts = np.histogram(m, edges)[0]
    assert np.all(np.diff(edges) > 0) and edges[-1] > m.max() and edges[0] >= 1e12 and edges[0] < 1e12 * 10**0.05
    assert counts.min() >= 200 and counts.sum() == np.sum(m >= edges[0]) and len(counts) == 4
    # every bin but the last (lowest) closes on the slice that brings it to 200
    widths = np.diff(np.log10(edges)) / 0.05
    np.testing.assert_allclose(widths, np.round(widths), atol=1e-6)
    few = bias.adaptive_edges(m[:150], 1e12)
    assert len(few) == 2 and np.histogram(m[:150], few)[0].tolist() == [np.sum(m[:150] >= few[0])]
    assert bias.adaptive_edges(np.array([5e11]), 1e12).tolist() == [1e12]
    # haloes far above m_min: the empty slices below the last full bin join it, so no bin is empty
    high = bias.adaptive_edges(m * 100, 1e12)
    assert 1e12 <= high[0] < 1e12 * 10**0.05 and np.histogram(m * 100, high)[0].min() >= 200


def test_halo_table():
    from prod_dmo_nbody.analysis import halotable

    rng = np.random.default_rng(9)
    n = 6000
    m = 10 ** rng.uniform(12.01, 12.09, n)  # one bin of 0.1 dex: 2 000 kept of 6 000
    h = {c: np.ones(n) for c in rockstar.COLUMNS}
    h.update({"ID": np.arange(n), "M200b": m, "Mvir": m, "M200c": 0.8 * m, "M500c": 0.5 * m, "Rvir": np.full(n, 300.0),
              "Rs": np.full(n, 30.0), "Xoff": np.full(n, 30.0), "Spin": np.full(n, 0.03)})
    gs = halotable.groups(h, 1.0, 0.3089, 1e9, halotable.seed("c00_L0100_N0016", 5))
    mc = [f"halotable/mc/{x}" for x in ("vir", "200m", "200c", "500c")]
    assert [g.path for g in gs] == ["halotable/table", *mc, "halotable/mxs/vir", "halotable/mxs/200m"]
    assert all(g.problems() == [] for g in gs)
    tab = gs[0].data
    assert len(tab["id"].data) == 2000 and np.all(tab["weight"].data == 3.0)
    assert len(np.unique(tab["id"].data)) == 2000
    assert tab["Rvir"].data[0] == pytest.approx(0.3) and tab["rs"].data[0] == pytest.approx(0.03)
    assert gs[1].data["counts"].data.sum() == n and gs[5].data["counts"].data.sum() == n
    again = halotable.groups(h, 1.0, 0.3089, 1e9, halotable.seed("c00_L0100_N0016", 5))[0].data["id"].data
    np.testing.assert_array_equal(again, tab["id"].data)
    assert halotable.seed("a", 1) != halotable.seed("a", 2)
    keep, w = halotable.sample(np.array([5e10, 2e11]), 1e9, 0)
    assert keep.tolist() == [1] and w.tolist() == [1.0]
    # Rockstar's NFW fit failed on a disturbed halo (out_101 of c00_L0369_N0256): the halo stays, rs is NaN
    h["Rs"][tab["id"].data[0]] = np.nan
    gs = halotable.groups(h, 1.0, 0.3089, 1e9, halotable.seed("c00_L0100_N0016", 5))
    assert all(g.problems() == [] for g in gs)
    assert len(gs[0].data["id"].data) == 2000 and np.isnan(gs[0].data["rs"].data).sum() == 1
    assert gs[1].data["counts"].data.sum() == n - 1 and gs[5].data["counts"].data.sum() == n
