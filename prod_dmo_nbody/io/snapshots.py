"""Multi-file GADGET-4 HDF5 snapshots: which node wrote each file, chunked reading, the header Rockstar needs.

A snapshot of ``NumFilesPerSnapshot`` files lives in ``snapdir_NNN/snapshot_NNN.<i>.hdf5``.
GADGET-4 gives file i to a contiguous group of MPI tasks whose first task writes it
(``IO_Def::distribute_file``); with ranks placed on the nodes in order, :func:`writer_node` returns the
node of that task, so that the analysis reads every file from the local disk it was written to.
:func:`iter_chunks` reads the particles of a set of files in chunks of bounded size, the unit the meshes
and histograms accumulate; a dataset needed for a few particles only comes as :class:`Rows`, read on demand.
:func:`add_rockstar_header` adds what Rockstar's AREPO reader expects to a file's header (port of the
feasibility study, ``wp1feas/snapshots.py``).
:func:`write_snapshot` writes a multi-file snapshot in the same layout, for the tests and the fake codes.
"""

import re
from pathlib import Path

import h5py
import numpy as np

NTYPES_ROCKSTAR = 6
CHUNK = 16_777_216
"""Particles read at once (about 400 MB of positions and velocities in float32, with indices)."""
BLOCK = 1 << 20
"""Rows of a :class:`Rows` read at once by a sparse selection."""


def file_master(i, n_files, n_tasks):
    """Return the first MPI task of the group that writes file `i` of `n_files`, as GADGET-4's ``distribute_file``."""
    if not 0 <= i < n_files:
        raise ValueError(f"file {i} is not in 0..{n_files - 1}")
    if n_files > n_tasks:
        raise ValueError(f"{n_files} files for {n_tasks} tasks: GADGET-4 needs at least one task per file")
    tasks_per_file, left = divmod(n_tasks, n_files)
    if left == 0:
        return i * tasks_per_file
    tpf = n_tasks / n_files
    last = -1
    for j in range(i + 1):
        master = last + 1
        last = int((j + 1) * tpf)
        if last >= n_tasks:
            last -= 1
    return master


def writer_node(i, n_files, n_tasks, ranks_per_node):
    """Return the node that writes file `i` of `n_files` written by `n_tasks` ranks, `ranks_per_node` on each node
    in order (``mpirun`` by slot); on several nodes these are GADGET-4's compute ranks, its listeners left out.
    """
    return file_master(i, n_files, n_tasks) // ranks_per_node


def snapshot_dir(output_dir, num):
    """Return the directory of snapshot `num`: ``<output_dir>/snapdir_NNN``."""
    return Path(output_dir) / f"snapdir_{num:03d}"


def snapshot_files(snapdir):
    """Return the files of a multi-file snapshot, sorted by file number; raise FileNotFoundError if there are none."""
    snapdir = Path(snapdir)
    rx = re.compile(r"^snapshot_\d{3}\.(\d+)\.hdf5$")
    found = sorted((int(m.group(1)), p) for p in snapdir.iterdir() if (m := rx.match(p.name)))
    if not found:
        raise FileNotFoundError(f"no snapshot files in {snapdir}")
    return [p for _, p in found]


def header(path):
    """Return the Header attributes of one snapshot file as a dictionary."""
    with h5py.File(path, "r") as f:
        return dict(f["Header"].attrs)


def check_complete(files):
    """Raise ValueError unless the files hold every particle of the snapshot exactly once (NumPart_Total)."""
    total, seen = None, 0
    for p in files:
        h = header(p)
        n_tot = int(np.asarray(h["NumPart_Total"])[1])
        total = n_tot if total is None else total
        if n_tot != total:
            raise ValueError(f"{p}: NumPart_Total {n_tot} differs from {total}")
        seen += int(np.asarray(h["NumPart_ThisFile"])[1])
    if seen != total:
        raise ValueError(f"the {len(files)} files hold {seen} particles of {total}")
    return total


class Rows:
    """Rows ``start:stop`` of one dataset of an open file, read on demand.

    :meth:`take` reads only the blocks of :data:`BLOCK` rows that hold a selected row, so that a sparse selection
    (the particles near the haloes of :mod:`~prod_dmo_nbody.analysis.profiles`) costs less than the whole chunk.
    """

    def __init__(self, dataset, start, stop):
        self.dataset, self.start, self.stop = dataset, int(start), int(stop)

    def __len__(self):
        return self.stop - self.start

    def take(self, mask, block=None):
        """Return the rows where `mask` (one boolean per row) is True."""
        mask = np.asarray(mask, bool)
        if len(mask) != len(self):
            raise ValueError(f"a mask of {len(mask)} rows for {len(self)} rows")
        block = BLOCK if block is None else int(block)
        parts = []
        for i in range(0, len(mask), block):
            m = mask[i : i + block]
            if m.any():
                parts.append(self.dataset[self.start + i : self.start + i + len(m)][m])
        if not parts:
            return np.zeros((0,) + self.dataset.shape[1:], self.dataset.dtype)
        return np.concatenate(parts)


def iter_chunks(files, fields=("Coordinates",), chunk=CHUNK, lazy=()):
    """Yield dictionaries of PartType1 datasets, `chunk` particles at most at a time, over `files`.

    The datasets of `fields` are read; those of `lazy` are given as :class:`Rows` of the same particles, valid
    until the next chunk is requested.
    """
    names = tuple(fields) + tuple(lazy)
    for p in files:
        with h5py.File(p, "r") as f:
            if "PartType1" not in f:
                continue
            g = f["PartType1"]
            n = g[names[0]].shape[0]
            for i0 in range(0, n, chunk):
                out = {k: g[k][i0 : i0 + chunk] for k in fields}
                out.update({k: Rows(g[k], i0, min(i0 + chunk, n)) for k in lazy})
                yield out


def add_rockstar_header(path):
    """Add to a file's Header what the AREPO reader of rockstar-galaxies expects; return False if already done.

    GADGET-4 keeps Omega0, OmegaLambda and HubbleParam in the Parameters group, writes no
    NumPart_Total_HighWord, and sizes the header arrays by NTYPES (2 here) where Rockstar asserts 6.
    The cosmology is copied into Header, the arrays are padded with zeros to 6 types and the high word is
    added (zero: N < 2^32).  The particle data are not touched.
    """
    with h5py.File(path, "r+") as f:
        hdr = f["Header"].attrs
        if "NumPart_Total_HighWord" in hdr:
            return False
        par = f["Parameters"].attrs
        for key in ("Omega0", "OmegaLambda", "HubbleParam"):
            hdr[key] = np.float64(par[key])
        for key in ("NumPart_ThisFile", "NumPart_Total", "MassTable"):
            old = np.asarray(hdr[key])
            new = np.zeros(NTYPES_ROCKSTAR, dtype=old.dtype)
            new[: len(old)] = old
            del hdr[key]
            hdr[key] = new
        hdr["NumPart_Total_HighWord"] = np.zeros(NTYPES_ROCKSTAR, dtype=np.uint32)
    return True


def write_snapshot(snapdir, num, a, box, particle_mass, pos, vel, ids, n_files, omega_m, h):
    """Write a snapshot in GADGET-4's multi-file layout (NTYPES = 2) and return its files.

    Positions in comoving Mpc/h, wrapped into [0, box); velocities in GADGET's km/s / sqrt(a); particle mass
    in Msun/h.  The particles are split into `n_files` contiguous pieces.
    """
    snapdir = Path(snapdir)
    snapdir.mkdir(parents=True, exist_ok=True)
    n = len(ids)
    bounds = np.linspace(0, n, n_files + 1).astype(np.int64)
    paths = []
    for i in range(n_files):
        s = slice(bounds[i], bounds[i + 1])
        path = snapdir / f"snapshot_{num:03d}.{i}.hdf5"
        with h5py.File(path, "w") as f:
            hdr = f.create_group("Header").attrs
            hdr["BoxSize"] = np.float64(box)
            hdr["Time"] = np.float64(a)
            hdr["Redshift"] = np.float64(1.0 / a - 1.0)
            hdr["NumFilesPerSnapshot"] = np.int32(n_files)
            hdr["NumPart_ThisFile"] = np.array([0, bounds[i + 1] - bounds[i]], np.uint64)
            hdr["NumPart_Total"] = np.array([0, n], np.uint64)
            hdr["MassTable"] = np.array([0.0, particle_mass / 1e10])
            par = f.create_group("Parameters").attrs
            par["Omega0"] = np.float64(omega_m)
            par["OmegaLambda"] = np.float64(1.0 - omega_m)
            par["HubbleParam"] = np.float64(h)
            g = f.create_group("PartType1")
            g["Coordinates"] = np.mod(np.asarray(pos[s], np.float64), box).astype(np.float32)
            g["Velocities"] = np.asarray(vel[s], np.float32)
            g["ParticleIDs"] = np.asarray(ids[s], np.uint64)
        paths.append(path)
    return paths
