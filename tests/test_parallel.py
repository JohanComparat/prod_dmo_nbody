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
