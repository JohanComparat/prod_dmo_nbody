"""Density and velocity profiles of the sampled haloes."""

import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

from prod_dmo_nbody.analysis import output, profiles
from prod_dmo_nbody.io import rockstar, snapshots

BOX = 100.0


def haloes(pos, radius, vel=None):
    n = len(radius)
    return {"id": np.arange(n), "M200m": np.full(n, 1e14), "R200m": np.asarray(radius, float),
            "pos": np.asarray(pos, float), "vel": np.zeros((n, 3)) if vel is None else np.asarray(vel, float),
            "rs": np.full(n, 0.1), "Mvir": np.full(n, 1e14)}


def directions(n, rng):
    u = rng.normal(size=(n, 3))
    return u / np.linalg.norm(u, axis=1)[:, None]


def shell_particles(centre, radius, rng, a=0.25, vh=(0.0, 0.0, 0.0), vr=100.0, vt=50.0):
    """k + 1 particles in shell k at its geometric centre, 3 inside R_MIN and 5 beyond R_MAX; their velocities."""
    e = profiles.r_edges()
    r = np.concatenate([np.repeat(np.sqrt(e[:-1] * e[1:]), np.arange(1, profiles.N_R + 1)),
                        [0.0, 0.001, 0.005], np.full(5, 5.01)]) * radius
    u = directions(len(r), rng)
    t = np.cross(u, directions(len(r), rng))
    t /= np.linalg.norm(t, axis=1)[:, None]
    v = np.asarray(vh) + vr * u + vt * t
    return np.mod(centre + r[:, None] * u, BOX), v / np.sqrt(a)


def test_selection_and_seed():
    m_p = 1e9
    m = np.concatenate([np.full(30, 5e12), np.full(5, 2e13), np.full(4, 9.9e12), np.full(3, 9e11)])
    sel = profiles.select(m, m_p, 1, n_per_bin=10)
    assert len(sel) == 19 and (m[sel] >= 1000 * m_p).all() and sel.tolist() == sorted(sel.tolist())
    assert profiles.select(m, m_p, 1, n_per_bin=10).tolist() == sel.tolist()
    assert profiles.select(m, m_p, 2, n_per_bin=10).tolist() != sel.tolist()
    assert profiles.select(m, 1e11, 1).tolist() == []
    assert profiles.seed("res_L25_N256", 58) == 1600496186  # zlib.crc32(b"res_L25_N256_058"), the feasibility's
    e = profiles.r_edges()
    assert len(e) == 41 and e[0] == 0.01 and e[-1] == pytest.approx(5.0)
    hosts = {"ID": np.arange(3), "M200b": np.array([2e13, 5e12, 1.1e13]), "pos": np.ones((3, 3)),
             "VX": np.array([1.0, 2.0, 3.0]), "VY": np.zeros(3), "VZ": np.zeros(3), "Rs": np.full(3, 50.0),
             "Mvir": np.ones(3)}
    h, n_above = profiles.sample(hosts, 0.5, 0.3, 1e10, 0)
    assert n_above == 2 and h["id"].tolist() == [0, 2] and h["vel"][:, 0].tolist() == [1.0, 3.0]
    assert h["rs"].tolist() == [0.05, 0.05]
    # R200m = (3 M / (4 pi 200 Omega_m rho_crit))^(1/3) = 0.6594 Mpc/h for 2e13 Msun/h at Omega_m = 0.3
    assert h["R200m"][0] == pytest.approx(0.65941, rel=1e-4)


def test_counts_and_velocities_in_each_shell():
    rng = np.random.default_rng(4)
    a = 0.25
    centres = np.array([[0.3, 99.9, 50.0], [60.0, 40.0, 20.0]])  # the first across two faces of the box
    radius = np.array([0.8, 1.5])
    vh = np.array([[300.0, -200.0, 50.0], [0.0, 0.0, 0.0]])
    parts = [shell_particles(c, r, rng, a, v) for c, r, v in zip(centres, radius, vh, strict=True)]
    pos = np.concatenate([p for p, _ in parts])
    vel = np.concatenate([v for _, v in parts])
    pr = profiles.Profiles(BOX, a, haloes(centres, radius, vh)).add(pos, vel)
    n_shell = np.arange(1, 41)
    assert pr.counts.tolist() == [n_shell.tolist()] * 2 and pr.inner.tolist() == [3, 3]
    np.testing.assert_allclose(pr.svr, 100.0 * n_shell[None, :].repeat(2, 0), rtol=1e-9)
    np.testing.assert_allclose(pr.svr2, 1e4 * n_shell[None, :].repeat(2, 0), rtol=1e-9)
    np.testing.assert_allclose(pr.svt2, 2500.0 * n_shell[None, :].repeat(2, 0), rtol=1e-9)
    assert len(pos) - 10 <= pr.n_near <= len(pos)  # all but those beyond R_MAX are in a flagged cell
    g = pr.group(7, 11, 1e10)
    assert g.problems() == [] and g.path == "profiles/200m" and g.attrs["n_hosts_above_min"] == 7
    assert g.data["counts"].data.dtype == np.int32 and g.data["sum_vr"].data.dtype == np.float32


def test_chunks_give_the_same_sums():
    rng = np.random.default_rng(5)
    centres = rng.uniform(0, BOX, (12, 3))
    radius = rng.uniform(0.3, 2.0, 12)
    clumps = [np.mod(c + rng.normal(0, 2 * r, (3000, 3)), BOX) for c, r in zip(centres, radius, strict=True)]
    pos = np.concatenate(clumps + [rng.uniform(0, BOX, (20000, 3))])
    vel = rng.normal(0, 300, pos.shape)
    h = haloes(centres, radius, rng.normal(0, 100, (12, 3)))
    ref = profiles.Profiles(BOX, 0.5, h).add(pos, vel)
    assert ref.counts.sum() > 20000 and ref.n_near < len(pos)
    for pieces in (2, 7, 16):
        order = rng.permutation(len(pos))
        pr = profiles.Profiles(BOX, 0.5, h)
        for idx in np.array_split(order, pieces):
            pr.add(pos[idx], vel[idx])
        assert pr.counts.tolist() == ref.counts.tolist() and pr.inner.tolist() == ref.inner.tolist()
        assert pr.n_near == ref.n_near
        for k in ("svr", "svr2", "svt2"):
            np.testing.assert_allclose(getattr(pr, k), getattr(ref, k), rtol=1e-10, atol=1e-6)


def test_no_haloes_and_no_particles_near():
    pr = profiles.Profiles(BOX, 0.5, haloes(np.zeros((0, 3)), np.zeros(0)))
    assert len(pr) == 0 and pr.near(np.ones((4, 3))).tolist() == [False] * 4
    g = pr.group(0, 0, 1e10)
    assert g.problems() == [] and g.data["counts"].data.shape == (0, 40)
    far = profiles.Profiles(BOX, 0.5, haloes([[10.0, 10.0, 10.0]], [0.5]))
    far.add(np.full((5, 3), 60.0), np.zeros((5, 3)))
    assert far.counts.sum() == 0 and far.n_near == 0


def test_rows_read_only_the_blocks_selected(tmp_path):
    data = np.arange(30.0).reshape(10, 3)
    with h5py.File(tmp_path / "f.h5", "w") as f:
        f["v"] = data
    with h5py.File(tmp_path / "f.h5", "r") as f:
        rows = snapshots.Rows(f["v"], 2, 9)
        mask = np.array([1, 0, 0, 0, 0, 1, 0], bool)
        assert len(rows) == 7 and rows.take(mask, block=2).tolist() == data[2:9][mask].tolist()
        assert rows.take(np.zeros(7, bool)).shape == (0, 3)
        with pytest.raises(ValueError, match="a mask of 3 rows for 7 rows"):
            rows.take(np.ones(3, bool))


def test_profiles_in_the_products(tmp_path):
    n, m_p, a = 16, 2e10, 0.5
    rng = np.random.default_rng(6)
    centre = np.array([40.0, 60.0, 99.5])
    pos = np.concatenate([rng.uniform(0, BOX, (n**3 - 1500, 3)), np.mod(centre + rng.normal(0, 1.0, (1500, 3)), BOX)])
    vel = rng.normal(0, 200, pos.shape)
    files = snapshots.write_snapshot(tmp_path / "snapdir_003", 3, a, BOX, m_p, pos, vel, np.arange(n**3), 3, 0.3, 0.7)
    cat = {c: np.zeros(2) for c in rockstar.COLUMNS}
    cat.update({"ID": np.array([7, 8]), "Mvir": np.array([1e14, 1e12]), "M200b": np.array([1.1e14, 1.2e12]),
                "Rvir": np.full(2, 1000.0), "Rs": np.full(2, 200.0), "VX": np.array([100.0, 0.0]),
                "X": np.array([centre[0], 10.0]), "Y": np.array([centre[1], 10.0]), "Z": np.array([centre[2], 10.0])})
    cat["M200c"], cat["M500c"] = 0.8 * cat["Mvir"], 0.5 * cat["Mvir"]
    path = rockstar.write_out_list(tmp_path / "out_3.list", a, cat)
    chunks = list(snapshots.iter_chunks(files, ("Coordinates", "Velocities")))
    pos = np.concatenate([c["Coordinates"] for c in chunks]).astype(np.float64)  # as stored, in float32
    vel = np.concatenate([c["Velocities"] for c in chunks]).astype(np.float64)
    groups, info = output.products(files, box=BOX, n=n, particle_mass=m_p, catalogue=path, profile_seed=3)
    g = {x.path: x for x in groups}["profiles/200m"]
    assert g.problems() == [] and g.data["id"].data.tolist() == [7] and info["n_profiles"] == 1
    assert g.attrs["seed"] == 3 and g.attrs["n_hosts_above_min"] == 1  # 1.2e12 is 60 particles
    r200 = g.data["radius"].data[0]
    d = pos - centre
    d -= BOX * np.rint(d / BOX)
    r = np.sqrt((d**2).sum(axis=1)) / r200
    shell = np.floor(np.log(r / 0.01) / (np.log(500.0) / 40)).astype(int)
    inside = (r >= 0.01) & (r < 5.0)
    assert g.data["counts"].data[0].tolist() == np.bincount(shell[inside], minlength=40).tolist()
    assert g.data["n_inner"].data[0] == (r < 0.01).sum()
    u = (vel * np.sqrt(a) - [100.0, 0.0, 0.0])[inside]
    vr = (u * d[inside]).sum(axis=1) / (r[inside] * r200)
    np.testing.assert_allclose(g.data["sum_vr"].data[0], np.bincount(shell[inside], vr, 40), rtol=1e-5, atol=1e-2)
    assert g.attrs["n_particles_near"] >= inside.sum()


@pytest.mark.mpi
def test_two_ranks_give_the_serial_profiles(tmp_path):
    pytest.importorskip("mpi4py")
    mpirun = shutil.which("mpirun", path=str(Path(sys.executable).parent)) or shutil.which("mpirun")
    if mpirun is None:
        pytest.skip("no mpirun")
    script = tmp_path / "run.py"
    script.write_text('''
import numpy as np
from prod_dmo_nbody import parallel
from prod_dmo_nbody.analysis import profiles
comm = parallel.world()
rank, size = parallel.rank_size(comm)
rng = np.random.default_rng(0)
pos, vel = rng.uniform(0, 50.0, (40000, 3)), rng.normal(0, 100, (40000, 3))
h = {"id": np.arange(3), "M200m": np.ones(3), "R200m": np.array([1.0, 2.0, 3.0]), "pos": rng.uniform(0, 50, (3, 3)),
     "vel": np.zeros((3, 3)), "rs": np.ones(3), "Mvir": np.ones(3)}
pr = profiles.Profiles(50.0, 0.5, h)
for i in parallel.share(10, comm):
    pr.add(np.array_split(pos, 10)[i], np.array_split(vel, 10)[i])
pr.reduce(comm)
if rank == 0:
    ref = profiles.Profiles(50.0, 0.5, h).add(pos, vel)
    assert pr.counts.tolist() == ref.counts.tolist() and pr.n_near == ref.n_near
    np.testing.assert_allclose(pr.svr2, ref.svr2, rtol=1e-10)
    print("ranks", size, "ok")
''')
    out = subprocess.run([mpirun, "-n", "2", "--oversubscribe", sys.executable, str(script)], capture_output=True,
                         text=True, timeout=300)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "ranks 2 ok" in out.stdout
