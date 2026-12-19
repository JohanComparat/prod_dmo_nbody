"""The products of one output: what the nbody stage computes from a snapshot and its halo catalogue.

:func:`products` streams the particles of the snapshot files in chunks onto the folded meshes of :func:`folds_for`,
sums the meshes over the MPI ranks (each rank reads its share of the files), and returns, on rank 0:

* ``spectra/mm``, the matter power spectrum joined over the foldings up to :func:`kmax_matter`;
* ``spectra/modes``, the matter modes with ``|k| <= kmax`` of :func:`k_modes`;
* for the distinct haloes of the catalogue, when there is one (every output but the initial conditions), at the
  four mass definitions: ``hmf/<mdef>``, ``spectra/hm/<mdef>``, ``spectra/hh/<mdef>``, ``bias/<mdef>``, and
  for the mass thresholds ``spectra/hm_thr/<mdef>``, ``spectra/hh_thr/<mdef>`` and ``bias_thr/<mdef>``, the
  halo power spectra joined over the foldings up to :func:`kmax_halo` (:mod:`~prod_dmo_nbody.analysis.bias`), and
  ``conc/<mdef>`` (:mod:`~prod_dmo_nbody.analysis.conc`);
* with P_lin given, ``bnl/<mdef>`` and ``bnl/sigma`` (:mod:`~prod_dmo_nbody.analysis.bnl`), which also use the
  modes and the power spectrum of output 0 when given;
* ``halotable/...``, the halo properties (:mod:`~prod_dmo_nbody.analysis.halotable`);
* ``halostats/...``, ``subhalos`` and ``alignments`` (:mod:`~prod_dmo_nbody.analysis.halostats`), whose
  quadratic, tidal and secondary bias and alignments use the modes of output 0 when given;
* ``profiles/200m``, the density and velocity profiles of a sample of the distinct haloes
  (:mod:`~prod_dmo_nbody.analysis.profiles`), accumulated in the same pass over the particles;
* with the links to the output before, ``accretion/<mdef>`` and ``accretion_dyn/200m``
  (:mod:`~prod_dmo_nbody.analysis.accretion`).

Rank 0 reads the catalogue before that pass and sends the sample of the profiles to the other ranks.
It computes the accretion groups then, from the catalogues alone, and writes the state of the main branches for
the next output.
"""

import time

import numpy as np

from prod_dmo_nbody import cosmology, parallel
from prod_dmo_nbody.analysis import accretion as accretion_mod
from prod_dmo_nbody.analysis import bias, bnl, conc, halostats, halotable, hmf, profiles, spectra
from prod_dmo_nbody.analysis.mesh import Mesh
from prod_dmo_nbody.io import rockstar, snapshots
from prod_dmo_nbody.io.schema import FORMAT, MASS_DEFINITIONS
from prod_dmo_nbody.timing import phase

FOLD_STEP = 4
"""Ratio of consecutive folding factors of the meshes (Jenkins et al. 1998): 1, 4, 16, 64, ..."""
K_MAX = 300.0
"""Largest k of any power spectrum, in h/Mpc: the top of the k grid of emu_pk (``emu_pk.grid.K_MAX``)."""
NYQUIST_FACTOR = 4.0
"""The matter power spectrum is measured to this multiple of the Nyquist frequency of the particles; a loader cuts it
lower, the frequency being stored."""
K_MAX_HALO = 10.0
"""Largest k of the halo power spectra, in h/Mpc: the top of the range emu_pk is trusted in."""
NG_MAX = 1024
"""Largest mesh side on one rank (2 x 1024^3 doubles, 17 GB per fold); the distributed mesh of P4 lifts it."""
K_MODES, K_MODES_SMALL, K_MODES_LARGE = 0.5, 1.0, 0.2
"""Largest ``|k|`` of the matter modes kept, in h/Mpc, in boxes of 500-2 000 Mpc/h, below and above."""
SMALL_BOX, LARGE_BOX = 500.0, 2000.0


def mesh_size(n):
    """Return the mesh side for a run of n^3 particles: n, at most :data:`NG_MAX`."""
    return min(int(n), NG_MAX)


def k_nyquist_particles(box, n):
    """Return the Nyquist frequency of n^3 particles in a box of side `box` (Mpc/h): pi n / box, in h/Mpc."""
    return np.pi * int(n) / float(box)


def kmax_matter(box, n):
    """Return the largest k of the matter power spectrum: :data:`NYQUIST_FACTOR` times the particles' Nyquist frequency,
    at most :data:`K_MAX`."""
    return min(K_MAX, NYQUIST_FACTOR * k_nyquist_particles(box, n))


def kmax_halo(box, n):
    """Return the largest k of the halo power spectra: the particles' Nyquist frequency, at most :data:`K_MAX_HALO`."""
    return min(K_MAX_HALO, k_nyquist_particles(box, n))


def folds_for(box, ng, kmax, kmax_fraction=spectra.KMAX_FRACTION):
    """Return the folding factors 1, 4, 16, ... of an ng^3 mesh in a box of side `box` (Mpc/h) whose last fold
    reaches `kmax` (h/Mpc) within `kmax_fraction` of its Nyquist frequency."""
    folds = [1]
    while kmax_fraction * np.pi * int(ng) * folds[-1] / float(box) < kmax:
        folds.append(folds[-1] * FOLD_STEP)
    return tuple(folds)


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


def read_all(catalogue, box):
    """Return every halo of a catalogue: its columns, the positions wrapped into the box (Mpc/h) and the index of
    the distinct halo that holds each halo, -1 for a distinct one
    (:func:`~prod_dmo_nbody.io.rockstar.ultimate_hosts`)."""
    cat = rockstar.read(catalogue)
    pos = np.mod(np.stack([cat["X"], cat["Y"], cat["Z"]], axis=1), box)
    return cat, pos, rockstar.ultimate_hosts(pos, 1e-3 * cat["Rvir"], cat["Mvir"], box)


def read_catalogue(catalogue, box):
    """Return the distinct haloes and the subhaloes of a catalogue.

    The distinct haloes keep every column read, with ``pos`` (wrapped into the box, Mpc/h); the subhaloes have
    ``pos``, ``Mvir`` and ``host``, the index of their distinct halo among the former
    (:func:`~prod_dmo_nbody.io.rockstar.ultimate_hosts`).
    """
    return split_hosts(*read_all(catalogue, box))


def split_hosts(cat, pos, up):
    """Return the distinct haloes and the subhaloes of :func:`read_all`, as :func:`read_catalogue` does."""
    host = up == -1
    hosts = {k: v[host] for k, v in cat.items()}
    hosts["pos"] = pos[host]
    where = np.cumsum(host) - 1
    subs = {"pos": pos[~host], "Mvir": cat["Mvir"][~host], "host": where[up[~host]]}
    return hosts, subs


def host_catalogue(catalogue, box):
    """Return the columns of the distinct haloes of a catalogue, with ``pos`` (wrapped into the box, Mpc/h)."""
    return read_catalogue(catalogue, box)[0]


def read_hosts(catalogue, box):
    """Return the positions (Mpc/h), the masses at each mass definition (Msun/h) and the NFW scale radii (comoving
    Mpc/h) of the distinct haloes of a catalogue."""
    h = host_catalogue(catalogue, box)
    return h["pos"], {m: rockstar.masses(h, m) for m in MASS_DEFINITIONS}, 1e-3 * h["Rs"]


def halo_groups(catalogue, box, particle_mass, edges=hmf.MASS_EDGES):
    """Return the ``hmf/<mdef>`` groups of a Rockstar catalogue and the number of distinct haloes."""
    _, masses, _ = read_hosts(catalogue, box)
    groups = []
    for mdef in MASS_DEFINITIONS:
        counts, msum = hmf.histogram(masses[mdef], edges)
        groups.append(hmf.group(mdef, counts, msum, edges, box**3, particle_mass))
    return groups, len(masses["vir"])


def products(files, *, box, n, particle_mass, catalogue=None, omega_m=cosmology.OMEGA_M, plin=None, initial=None,
             table_seed=0, profile_seed=0, folds=None, ng=None, comm=None, workers=None, own_files=False,
             accretion=None, clock=None):
    """Return (groups, info) of one output; groups is None on the ranks other than 0.

    Parameters
    ----------
    files : list of path-like
        The files of the snapshot (:func:`~prod_dmo_nbody.io.snapshots.snapshot_files`), shared among the ranks;
        with `own_files`, the files this rank reads (those on its node, :mod:`~prod_dmo_nbody.stages.analyse`).
    box : float
        Side of the box, in Mpc/h.
    n : int
        Particles per dimension of the run.
    particle_mass : float
        Particle mass, in Msun/h.
    catalogue : path-like, optional
        The Rockstar catalogue of the output; None for the initial conditions.
    omega_m : float
        Omega_m of the run, for the radii R_Delta and sigma(M).
    plin : tuple, optional
        (k, P_lin) at z = 0 of the cosmology (h/Mpc, (Mpc/h)^3), for beta^NL.
    initial : dict, optional
        Output 0, for beta^NL and the halo statistics: its ``a``, the ``index`` and ``delta`` of its modes, the
        ``k`` and ``pk`` of its matter spectrum.
    table_seed : int
        Seed of the random draw of the halo table (:func:`prod_dmo_nbody.analysis.halotable.seed`).
    profile_seed : int
        Seed of the random draw of the haloes profiled (:func:`prod_dmo_nbody.analysis.profiles.seed`).
    folds : tuple of int, optional
        Folding factors of the meshes; by default those reaching :func:`kmax_matter` (:func:`folds_for`).
        The halo power spectra take those of them that reach :func:`kmax_halo`.
    ng : int, optional
        Mesh side; :func:`mesh_size` of `n` by default.
    comm : mpi4py communicator, optional
        The ranks that share the files; None runs serially.
    workers : int, optional
        Threads of the FFTs.
    own_files : bool
        `files` are this rank's own share.
    accretion : prod_dmo_nbody.analysis.accretion.Task, optional
        The link to the output before and the directory of the state files, for the accretion groups; rank 0 alone
        reads it.
    clock : prod_dmo_nbody.timing.PhaseClock, optional
        Times the phases of the output on this rank: ``catalogue``, ``accretion``, ``sample``, ``read``,
        ``paint``, ``profiles_add``, ``reduce``, ``fft``, ``bcast_modes``, ``halo_spectra``, ``hmf_conc``,
        ``halotable``, ``halostats``, ``bnl``, ``join``.
    """
    t0 = time.time()
    ng = mesh_size(n) if ng is None else int(ng)
    k_mm, k_h = kmax_matter(box, n), kmax_halo(box, n)
    folds = folds_for(box, ng, k_mm) if folds is None else tuple(folds)
    halo_folds = tuple(f for f in folds if f <= max(folds_for(box, ng, k_h)))
    rank, _ = parallel.rank_size(comm)
    meshes = [Mesh(box, ng, f) for f in folds]
    prof = None
    if catalogue is not None:
        cat = None
        if rank == 0:
            with phase(clock, "catalogue"):
                every, cpos, up = read_all(catalogue, box)
                hosts, subs = split_hosts(every, cpos, up)
                a = rockstar.scale_factor(catalogue)
            agroups, ainfo = [], {}
            if accretion is not None:  # from the catalogues alone, and freed before the pass over the particles
                with phase(clock, "accretion"):
                    agroups, ainfo = accretion_mod.run(accretion, every, up, a, box=box, omega_m=omega_m,
                                                       particle_mass=particle_mass)
            del every, cpos, up
            with phase(clock, "sample"):
                cat = (a, *profiles.sample(hosts, a, omega_m, particle_mass, profile_seed))
        with phase(clock, "sample"):
            a, chosen, n_above = parallel.bcast(cat, comm)
        prof = profiles.Profiles(box, a, chosen)
    lazy = ("Velocities",) if prof is not None and len(prof) else ()
    n_read = 0
    for i in range(len(files)) if own_files else parallel.share(len(files), comm):
        chunks = snapshots.iter_chunks([files[i]], ("Coordinates",), lazy=lazy)
        while True:
            with phase(clock, "read"):
                chunk = next(chunks, None)
                if chunk is not None:
                    pos = np.asarray(chunk["Coordinates"], np.float64)
            if chunk is None:
                break
            with phase(clock, "paint"):
                for m in meshes:
                    m.add(pos)
            if lazy:
                with phase(clock, "profiles_add"):
                    prof.add(pos, chunk["Velocities"])
            n_read += len(pos)
    with phase(clock, "reduce"):
        for m in meshes:
            m.reduce(comm)
            if rank != 0:  # only rank 0's sums are transformed: 16 GiB per fold freed at 1024^3 (R28)
                m.rho = None
        if prof is not None:
            prof.reduce(comm)
        n_read = parallel.sum_scalar(n_read, comm)
    if n_read != n**3:
        raise ValueError(f"the snapshot holds {n_read} particles, the run {n}^3 = {n**3}")
    halo = catalogue is not None
    spread = comm is not None and halo  # the halo meshes are shared by every rank (prod_dmo_nbody.costmodel)
    if rank != 0 and not spread:
        return None, {}
    sps, kmax = [], k_modes(box, ng)
    groups, hgroups, info = [], [], {"n_particles": n_read, "ng": ng, "folds": list(folds),
                                     "halo_folds": list(halo_folds), "kmax_modes": kmax}
    sub = comm if spread else None
    if halo:
        if rank == 0:
            pos, rs = hosts["pos"], 1e-3 * hosts["Rs"]
            masses = {md: rockstar.masses(hosts, md) for md in MASS_DEFINITIONS}
            edges = {md: bias.adaptive_edges(masses[md], bias.MIN_PARTICLES * particle_mass)
                     for md in MASS_DEFINITIONS}
            info["n_distinct_haloes"] = len(pos)
        if spread:
            with phase(clock, "bcast_haloes"):
                pos, masses, edges, plin, initial = parallel.bcast(
                    (pos, masses, edges, plin, initial) if rank == 0 else None, comm)
        hres = {md: [] for md in MASS_DEFINITIONS}
    for m in sorted(meshes, key=lambda m: m.fold):
        need = halo and (m.fold in halo_folds or (m.fold == 1 and plin is not None))
        if rank != 0 and not need:
            m.rho = None
            continue
        d = None
        if rank == 0:
            with phase(clock, "fft"):
                d = m.modes(workers)
                sps.append(spectra.shells(d, box, ng, m.fold))
        m.rho = None
        if spread and need:
            with phase(clock, "bcast_modes"):
                d = parallel.bcast_array(d, comm)
        if halo and m.fold in halo_folds:  # the haloes on the mesh of the same folding
            with phase(clock, "halo_spectra"):
                for mdef in MASS_DEFINITIONS:
                    r = bias.halo_spectra(d, box, ng, pos, masses[mdef], edges[mdef], workers=workers, fold=m.fold,
                                          comm=sub, thresholds=bias.thresholds_of(edges[mdef]))
                    hres[mdef].append(r)
        if m.fold == 1:
            if rank == 0:
                groups.append(spectra.modes_group(*spectra.low_modes(d, box, ng, kmax), kmax, ng))
            if halo and rank == 0:
                with phase(clock, "hmf_conc"):
                    for mdef in MASS_DEFINITIONS:
                        counts, msum = hmf.histogram(masses[mdef])
                        hgroups.append(hmf.group(mdef, counts, msum, hmf.MASS_EDGES, box**3, particle_mass))
                        c = conc.concentrations(masses[mdef], rs, mdef, a, omega_m)
                        hgroups.append(conc.group(mdef, conc.statistics(masses[mdef], c, edges[mdef]),
                                                  particle_mass, edges[mdef]))
                with phase(clock, "halotable"):
                    hgroups += halotable.groups(hosts, a, omega_m, particle_mass, table_seed)
                with phase(clock, "halostats"):
                    hgroups += halostats.groups(hosts, subs, box=box, a=a, omega_m=omega_m,
                                                particle_mass=particle_mass, d_m=d, initial=initial, workers=workers)
                hgroups.append(prof.group(n_above, profile_seed, particle_mass))
                info.update(n_profiles=len(prof), profiles_wall_s=prof.wall_s)
            if halo and plin is not None:
                with phase(clock, "bnl"):
                    bg = bnl.products(box=box, n_run=n, a=a, omega_m=omega_m, particle_mass=particle_mass,
                                      pos=pos, masses=masses, d_m=d, plin=plin, initial=initial, workers=workers,
                                      comm=sub)
                if rank == 0:
                    hgroups += bg
        del d
    if rank != 0:
        return None, {}
    with phase(clock, "join"):
        if halo:
            for mdef in MASS_DEFINITIONS:
                hgroups += bias.groups(mdef, bias.join(hres[mdef], k_h), edges[mdef], ng=ng, kmax=k_h)
        groups.insert(0, spectra.matter_group(spectra.combine(sps, box, ng, kmax=k_mm), box, ng, n_read,
                                              kmax=k_mm))
    groups += hgroups
    if halo:
        groups += agroups
        info.update(ainfo)
    info["products_wall_s"] = time.time() - t0
    return groups, info
