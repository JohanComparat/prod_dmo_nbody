import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from prod_dmo_nbody import parallel


def test_serial_path():
    a = np.arange(5.0)
    assert parallel.reduce_sum(a) is a and parallel.allreduce_sum(a) is a
    assert parallel.sum_scalar(3) == 3 and parallel.bcast("x") == "x"
    assert parallel.rank_size() == (0, 1) and parallel.share(5) == [0, 1, 2, 3, 4]


class FakeComm:
    """Two ranks seen from one: Reduce and Allreduce add the other rank's copy (a constant)."""

    def __init__(self, rank, other):
        self.rank, self.other, self.calls = rank, other, []

    def Get_rank(self):
        return self.rank

    def Get_size(self):
        return 2

    def Reduce(self, send, recv, op, root):
        self.calls.append(("Reduce", len(recv if self.rank == root else send)))
        if self.rank == root:
            recv += self.other

    def Allreduce(self, send, recv, op):
        self.calls.append(("Allreduce", len(recv)))
        recv += self.other


def test_reductions_go_in_pieces(monkeypatch):
    pytest.importorskip("mpi4py")
    monkeypatch.setattr(parallel, "CHUNK", 4)
    a = np.zeros((2, 5))
    comm = FakeComm(0, 1.0)
    parallel.reduce_sum(a, comm)
    assert a.tolist() == [[1.0] * 5] * 2 and comm.calls == [("Reduce", 4), ("Reduce", 4), ("Reduce", 2)]
    b = np.zeros(6)
    other = FakeComm(1, 1.0)
    parallel.reduce_sum(b, other)
    assert b.tolist() == [0.0] * 6
    parallel.allreduce_sum(b, other)
    assert b.tolist() == [1.0] * 6 and parallel.share(5, other) == [1, 3]
    with pytest.raises(ValueError, match="need a C-contiguous array"):
        parallel.reduce_sum(np.zeros((4, 4))[:, ::2], comm)


@pytest.mark.mpi
def test_two_ranks_give_the_serial_spectrum(tmp_path):
    pytest.importorskip("mpi4py")
    mpirun = shutil.which("mpirun", path=str(Path(sys.executable).parent)) or shutil.which("mpirun")
    if mpirun is None:
        pytest.skip("no mpirun")
    script = tmp_path / "run.py"
    script.write_text('''
import sys
import numpy as np
from prod_dmo_nbody import parallel
from prod_dmo_nbody.analysis import mesh, spectra
comm = parallel.world()
rank, size = parallel.rank_size(comm)
pos = np.random.default_rng(0).uniform(0, 50.0, (30000, 3))
m = mesh.Mesh(50.0, 16)
for i in parallel.share(10, comm):
    m.add(np.array_split(pos, 10)[i])
m.reduce(comm)
if rank == 0:
    ref = spectra.shells(mesh.Mesh(50.0, 16).add(pos).modes(), 50.0, 16).pk
    got = spectra.shells(m.modes(), 50.0, 16).pk
    np.testing.assert_allclose(got, ref, rtol=1e-10)
    print("ranks", size, "ok")
''')
    out = subprocess.run([mpirun, "-n", "2", "--oversubscribe", sys.executable, str(script)], capture_output=True,
                         text=True, timeout=300)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "ranks 2 ok" in out.stdout


def test_cores_is_the_affinity_of_the_process():
    import os

    before = os.sched_getaffinity(0)
    assert parallel.cores() == len(before)
    os.sched_setaffinity(0, {min(before)})
    try:
        assert parallel.cores() == 1  # a cpuset of one core gives one thread
    finally:
        os.sched_setaffinity(0, before)


@pytest.mark.mpi
def test_products_with_the_halo_meshes_spread_over_ranks_equal_the_serial_ones(tmp_path):
    """Three ranks share the snapshot files and the halo meshes; rank 0's products equal one rank's."""
    pytest.importorskip("mpi4py")
    mpirun = shutil.which("mpirun", path=str(Path(sys.executable).parent)) or shutil.which("mpirun")
    if mpirun is None:
        pytest.skip("no mpirun")
    from prod_dmo_nbody import cosmology
    from prod_dmo_nbody.io import snapshots
    from prod_dmo_nbody.io.rockstar import COLUMNS, write_out_list

    box, n = 100.0, 32
    rng = np.random.default_rng(3)
    pos = rng.uniform(0, box, (n**3, 3))
    m_p = cosmology.particle_mass(box, n, 0.3089)
    snapshots.write_snapshot(tmp_path / "snap", 1, 0.5, box, m_p, pos, np.zeros_like(pos), np.arange(n**3), 4,
                             0.3089, 0.6774)
    k_ = 300
    mvir = 60.0 * m_p * rng.uniform(0.0, 1.0, k_) ** (-1.0 / 0.9)
    cat = {c: np.zeros(k_) for c in COLUMNS}
    cat.update({"ID": np.arange(k_), "DescID": -np.ones(k_), "Mvir": mvir, "M200b": 1.1 * mvir, "M200c": 0.8 * mvir,
                "M500c": 0.6 * mvir, "Np": mvir / m_p, "Rvir": np.full(k_, 300.0), "Rs": np.full(k_, 30.0),
                "X": rng.uniform(0, box, k_), "Y": rng.uniform(0, box, k_), "Z": rng.uniform(0, box, k_)})
    write_out_list(tmp_path / "out_1.list", 0.5, cat)
    script = tmp_path / "run.py"
    script.write_text(f"""
import numpy as np
from prod_dmo_nbody import parallel
from prod_dmo_nbody.analysis import output
from prod_dmo_nbody.io import snapshots
k = np.geomspace(1e-4, 50, 400)
plin = (k, 2e4 * (k / 0.02) / (1 + (k / 0.02) ** 2.6))
comm = parallel.world()
rank, size = parallel.rank_size(comm)
files = snapshots.snapshot_files("{tmp_path / 'snap'}")
kw = dict(box={box}, n={n}, particle_mass={m_p!r}, catalogue="{tmp_path / 'out_1.list'}", omega_m=0.3089,
          plin=plin if rank == 0 else None)
got, _ = output.products([files[i] for i in parallel.share(len(files), comm)], comm=comm, own_files=True, **kw)
if rank == 0:
    ref, _ = output.products(files, **kw)
    assert [g.path for g in got] == [g.path for g in ref]
    bad = []
    for g, r in zip(got, ref):
        for name, col in r.data.items():
            a, b = np.asarray(g.data[name].data), np.asarray(col.data)
            scale = float(np.nanmax(np.abs(b), initial=1.0)) if b.size and np.isfinite(b).any() else 1.0
            if a.dtype.kind in "fc" and not np.allclose(a, b, rtol=1e-9, atol=1e-12 * scale, equal_nan=True):
                bad.append(g.path + "/" + name)
            elif a.dtype.kind not in "fc" and not np.array_equal(a, b):
                bad.append(g.path + "/" + name)
    print("GROUPS", len(ref), "BAD", bad)
""")
    out = subprocess.run([mpirun, "-n", "3", "--oversubscribe", sys.executable, str(script)], capture_output=True,
                         text=True, timeout=900)
    assert out.returncode == 0, out.stderr[-2000:]
    line = next(x for x in out.stdout.splitlines() if "GROUPS" in x)  # Open MPI may prefix escape codes
    line = line[line.index("GROUPS"):]
    assert line.endswith("BAD []") and int(line.split()[1]) > 20


def test_each_mpi_rank_has_its_own_numba_cache(tmp_path):
    env = {**__import__("os").environ, "NUMBA_CACHE_DIR": str(tmp_path / "c"), "OMPI_COMM_WORLD_RANK": "3"}
    code = "import os, prod_dmo_nbody; print(os.environ['NUMBA_CACHE_DIR'])"
    out = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True).stdout.strip()
    assert out == str(tmp_path / "c" / "rank-3")
    env.pop("OMPI_COMM_WORLD_RANK")
    out = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True).stdout.strip()
    assert out == str(tmp_path / "c")
