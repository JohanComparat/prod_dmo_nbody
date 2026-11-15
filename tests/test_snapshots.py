import h5py
import numpy as np
import pytest

from prod_dmo_nbody.analysis import mesh, spectra
from prod_dmo_nbody.io import snapshots


def distribute_file(n_tasks, n_files, task):
    """GADGET-4's IO_Def::distribute_file, line for line: (file, master) of a task."""
    tasks_per_file, left = divmod(n_tasks, n_files)
    if left == 0:
        group = task // tasks_per_file
        return group, group * tasks_per_file
    tpf = n_tasks / n_files
    last = -1
    for i in range(n_files):
        master = last + 1
        last = int((i + 1) * tpf)
        if last >= n_tasks:
            last -= 1
        if i == n_files - 1:
            last = n_tasks - 1
        if master <= task <= last:
            return i, master


@pytest.mark.parametrize("n_tasks,n_files", [(192, 16), (576, 48), (100, 7), (13, 13), (50, 16)])
def test_file_master_is_gadget_distribute_file(n_tasks, n_files):
    masters = {}
    for t in range(n_tasks):
        i, m = distribute_file(n_tasks, n_files, t)
        masters[i] = m
    assert [snapshots.file_master(i, n_files, n_tasks) for i in range(n_files)] == [masters[i] for i in range(n_files)]


def test_sixteen_files_per_node_are_written_by_their_node():
    assert [snapshots.writer_node(i, 48, 576, 192) for i in range(48)] == [i // 16 for i in range(48)]
    with pytest.raises(ValueError, match="file 48 is not in 0..47"):
        snapshots.file_master(48, 48, 576)
    with pytest.raises(ValueError, match="20 files for 10 tasks"):
        snapshots.file_master(0, 20, 10)


def write(tmp_path, n=3000, n_files=7, seed=0):
    rng = np.random.default_rng(seed)
    pos = rng.uniform(0, 50.0, (n, 3))
    vel = rng.normal(0, 100, (n, 3))
    ids = np.arange(1, n + 1, dtype=np.uint64)
    d = snapshots.snapshot_dir(tmp_path, 5)
    files = snapshots.write_snapshot(d, 5, 0.5, 50.0, 1e10, pos, vel, ids, n_files, 0.3, 0.7)
    return d, files, pos, ids


def test_write_find_check_and_read_in_chunks(tmp_path):
    d, files, pos, ids = write(tmp_path)
    assert d.name == "snapdir_005" and snapshots.snapshot_files(d) == files
    assert files[-1].name == "snapshot_005.6.hdf5"
    assert snapshots.check_complete(files) == 3000
    chunks = list(snapshots.iter_chunks(files, ("Coordinates", "ParticleIDs"), chunk=100))
    assert max(len(c["ParticleIDs"]) for c in chunks) == 100
    got = np.concatenate([c["ParticleIDs"] for c in chunks])
    assert np.array_equal(got, ids)
    xyz = np.concatenate([c["Coordinates"] for c in chunks])
    assert xyz == pytest.approx(pos.astype(np.float32))
    assert snapshots.header(files[0])["NumFilesPerSnapshot"] == 7


def test_missing_files_are_detected(tmp_path):
    d, files, _, _ = write(tmp_path)
    with pytest.raises(ValueError, match="the 6 files hold 2571 particles of 3000"):
        snapshots.check_complete(files[:-1])
    with pytest.raises(FileNotFoundError, match="no snapshot files in"):
        snapshots.snapshot_files(tmp_path)


def test_spectrum_from_files_equals_the_one_from_memory(tmp_path):
    """The chunked, multi-file path gives the spectrum of the particles held at once."""
    _, files, _, _ = write(tmp_path, n=20000)
    pos = np.concatenate([c["Coordinates"] for c in snapshots.iter_chunks(files)])
    ref = spectra.shells(mesh.Mesh(50.0, 16).add(pos).modes(), 50.0, 16)
    m = mesh.Mesh(50.0, 16)
    for i in reversed(range(len(files))):  # any order of files
        for c in snapshots.iter_chunks([files[i]], chunk=999):
            m.add(c["Coordinates"])
    np.testing.assert_allclose(spectra.shells(m.modes(), 50.0, 16).pk, ref.pk, rtol=1e-10)


def test_add_rockstar_header(tmp_path):
    _, files, _, _ = write(tmp_path)
    assert snapshots.add_rockstar_header(files[0]) is True
    assert snapshots.add_rockstar_header(files[0]) is False
    with h5py.File(files[0]) as f:
        h = f["Header"].attrs
        assert list(h["NumPart_Total"]) == [0, 3000, 0, 0, 0, 0]
        assert h["MassTable"][1] == 1.0 and len(h["NumPart_Total_HighWord"]) == 6
        assert h["Omega0"] == 0.3 and h["HubbleParam"] == 0.7
        assert f["PartType1/ParticleIDs"].shape == (428,)
