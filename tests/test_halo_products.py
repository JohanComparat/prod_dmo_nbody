"""Rockstar catalogues and the products of one output."""

import gzip
import shutil

import numpy as np
import pytest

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


def test_products_of_a_poisson_output(tmp_path):
    n, box, m_p = 16, 100.0, 2e10
    rng = np.random.default_rng(3)
    pos = rng.uniform(0, box, (n**3, 3))
    files = snapshots.write_snapshot(tmp_path / "snapdir_002", 2, 0.5, box, m_p, pos, np.zeros_like(pos),
                                     np.arange(n**3), 3, 0.3, 0.7)
    cat = rockstar.write_out_list(tmp_path / "out_2.list", 0.5, catalogue())
    groups, info = output.products(files, box=box, n=n, particle_mass=m_p, catalogue=cat)
    by = {g.path: g for g in groups}
    assert list(by) == ["spectra/mm", "spectra/modes", "hmf/vir", "hmf/200m", "hmf/200c", "hmf/500c"]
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
