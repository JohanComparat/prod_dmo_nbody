"""The products of one output: what the nbody stage computes from a snapshot and its halo catalogue.

:func:`products` streams the particles of the snapshot files in chunks onto the meshes of :data:`FOLDS`,
sums the meshes over the MPI ranks (each rank reads its share of the files), and returns, on rank 0:

* ``spectra/mm``, the matter power spectrum joined over the foldings;
* ``spectra/modes``, the matter modes with ``|k| <= kmax`` of :func:`k_modes`;
* ``hmf/<mdef>`` at the four mass definitions, for the distinct haloes of the catalogue, when there is one
  (every output but the initial conditions).

The halo-matter and halo-halo spectra, bias, concentration, profiles, beta^NL and the halo tables are added
to the same list as their kernels are ported.
"""

import time

import numpy as np

from prod_dmo_nbody import parallel
from prod_dmo_nbody.analysis import hmf, spectra
from prod_dmo_nbody.analysis.mesh import Mesh
from prod_dmo_nbody.io import rockstar, snapshots
from prod_dmo_nbody.io.schema import FORMAT, MASS_DEFINITIONS

FOLDS = (1, 4, 16)
"""Folding factors of the meshes (Jenkins et al. 1998); fold 16 reaches 8 times the Nyquist frequency of fold 1."""
NG_MAX = 1024
"""Largest mesh side on one rank (2 x 1024^3 doubles, 17 GB per fold); the distributed mesh of P4 lifts it."""
K_MODES, K_MODES_SMALL, K_MODES_LARGE = 0.5, 1.0, 0.2
"""Largest ``|k|`` of the matter modes kept, in h/Mpc, in boxes of 500-2 000 Mpc/h, below and above."""
SMALL_BOX, LARGE_BOX = 500.0, 2000.0


def mesh_size(n):
    """Return the mesh side for a run of n^3 particles: n, at most :data:`NG_MAX`."""
    return min(int(n), NG_MAX)


def k_modes(box, ng):
    """Return the largest ``|k|`` (h/Mpc) of the matter modes kept for a box of side `box` (Mpc/h) and an ng^3 mesh.

    The feasibility study's choice (``wp1feas/products.py``): 1.0 h/Mpc up to 500 Mpc/h, 0.2 h/Mpc above
    2 000 Mpc/h and 0.5 h/Mpc between, capped below the Nyquist frequency of the mesh.
    """
    k = K_MODES_SMALL if box <= SMALL_BOX else (K_MODES_LARGE if box > LARGE_BOX else K_MODES)
    return min(k, 2.0 * np.pi / box * (ng // 2 - 1))


def root_attrs(run_id, output, a, suite_sha256, code_version):
    """Return the root attributes of a product file."""
    return {"format": FORMAT, "run_id": run_id, "output": int(output), "a": float(a), "z": 1.0 / float(a) - 1.0,
            "code_version": code_version, "suite_sha256": suite_sha256}


def halo_groups(catalogue, box, particle_mass, edges=hmf.MASS_EDGES):
    """Return the ``hmf/<mdef>`` groups of a Rockstar catalogue and the number of distinct haloes."""
    cat = rockstar.read(catalogue)
    host = rockstar.flag_hosts(np.stack([cat["X"], cat["Y"], cat["Z"]], axis=1), 1e-3 * cat["Rvir"], cat["Mvir"],
                               box)
    groups = []
    for mdef in MASS_DEFINITIONS:
        counts, msum = hmf.histogram(rockstar.masses(cat, mdef)[host], edges)
        groups.append(hmf.group(mdef, counts, msum, edges, box**3, particle_mass))
    return groups, int(host.sum())


def products(files, *, box, n, particle_mass, catalogue=None, folds=FOLDS, ng=None, comm=None, workers=None):
    """Return (groups, info) of one output; groups is None on the ranks other than 0.

    Parameters
    ----------
    files : list of path-like
        The files of the snapshot (:func:`~prod_dmo_nbody.io.snapshots.snapshot_files`).
    box : float
        Side of the box, in Mpc/h.
    n : int
        Particles per dimension of the run.
    particle_mass : float
        Particle mass, in Msun/h.
    catalogue : path-like, optional
        The Rockstar catalogue of the output; None for the initial conditions.
    folds : tuple of int
        Folding factors of the meshes.
    ng : int, optional
        Mesh side; :func:`mesh_size` of `n` by default.
    comm : mpi4py communicator, optional
        The ranks that share the files; None runs serially.
    workers : int, optional
        Threads of the FFTs.
    """
    t0 = time.time()
    ng = mesh_size(n) if ng is None else int(ng)
    rank, _ = parallel.rank_size(comm)
    meshes = [Mesh(box, ng, f) for f in folds]
    n_read = 0
    for i in parallel.share(len(files), comm):
        for chunk in snapshots.iter_chunks([files[i]], ("Coordinates",)):
            pos = np.asarray(chunk["Coordinates"], np.float64)
            for m in meshes:
                m.add(pos)
            n_read += len(pos)
    for m in meshes:
        m.reduce(comm)
    n_read = parallel.sum_scalar(n_read, comm)
    if n_read != n**3:
        raise ValueError(f"the snapshot holds {n_read} particles, the run {n}^3 = {n**3}")
    if rank != 0:
        return None, {}
    sps, kmax = [], k_modes(box, ng)
    groups = []
    for m in meshes:
        d = m.modes(workers)
        sps.append(spectra.shells(d, box, ng, m.fold))
        if m.fold == 1:
            groups.append(spectra.modes_group(*spectra.low_modes(d, box, ng, kmax), kmax, ng))
        m.rho = None
        del d
    groups.insert(0, spectra.matter_group(spectra.combine(sps, box, ng), box, ng, n_read))
    info = {"n_particles": n_read, "ng": ng, "folds": list(folds), "kmax_modes": kmax}
    if catalogue is not None:
        hgroups, n_hosts = halo_groups(catalogue, box, particle_mass)
        groups += hgroups
        info["n_distinct_haloes"] = n_hosts
    info["products_wall_s"] = time.time() - t0
    return groups, info
