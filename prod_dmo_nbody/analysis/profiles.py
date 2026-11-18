"""Density and velocity profiles of a sample of distinct haloes, from the particles of one output.

For a random sample of the distinct haloes above :data:`MIN_PARTICLES` particles of M200m, at most
:data:`N_PER_BIN` per 0.1 dex of M200m, this module counts, per halo, the particles in :data:`N_R` logarithmic
shells of r / R200m from :data:`R_MIN` to :data:`R_MAX`, and those inside R_MIN R200m apart.
M(<r), and hence the concentration at any mass definition whose radius lies in that range, can then be refitted
from the products alone.
For the velocities it sums, per halo and shell, the radial peculiar velocity relative to the halo's velocity in
the catalogue (Rockstar's core velocity), its square, and the square of the tangential velocity, in physical km/s.
The Hubble flow is not added: it shifts the mean radial velocity and leaves the dispersions unchanged.
A stacked profile in any bin of mass is the sum of the rows of its haloes.

The profiles are sums over particles.
:class:`Profiles` adds the particles of each chunk a rank reads, and :meth:`Profiles.reduce` sums them over the
ranks, as the meshes are summed.
Only the particles in the cells of an :data:`NC_MASK`^3 grid that come within R_MAX R200m of a sampled halo are
kept, and their velocities are read only in the blocks of rows that hold one
(:meth:`prod_dmo_nbody.io.snapshots.Rows.take`).

Ported from the feasibility study (``wp1feas/profiles.py``), with the same selection, shells and seed; a sparse
cell list over the particles kept replaces its dense one, so that the memory follows those particles.
"""

import time
import zlib

import numba
import numpy as np

from prod_dmo_nbody import cosmology, parallel
from prod_dmo_nbody.io.store import Column, Group

MIN_PARTICLES = 1000
"""Particles of M200m of the smallest halo sampled: the work plan's profile fits above 1 000 particles."""
N_PER_BIN = 1000
"""Haloes per 0.1 dex of M200m at most, drawn at random, so that the cost does not grow with the box."""
DLOG = 0.1
"""Width of the bins of the draw, in dex of M200m."""
N_R = 40
R_MIN, R_MAX = 0.01, 5.0
"""Range of the shells, in units of each halo's R200m."""
NC_MAX = 4096
"""Cells per side of the cell list, at most."""
NC_MASK = 256
"""Cells per side of the grid that selects the particles near a sampled halo."""


def seed(run_id, output):
    """Return the seed of the draw of the sampled haloes of an output: a CRC32 of ``<run_id>_<NNN>``."""
    return zlib.crc32(f"{run_id}_{int(output):03d}".encode())


def r_edges():
    """Return the N_R + 1 edges of the shells, in units of R200m."""
    return np.geomspace(R_MIN, R_MAX, N_R + 1)


def select(m200m, particle_mass, rng_seed, n_per_bin=N_PER_BIN):
    """Return the sorted indices of the haloes sampled: above MIN_PARTICLES particles, at most n_per_bin per 0.1 dex.

    Parameters
    ----------
    m200m : array_like
        M200m of the distinct haloes, in Msun/h.
    particle_mass : float
        Particle mass, in Msun/h.
    rng_seed : int
        Seed of the draw (:func:`seed`).
    n_per_bin : int
        Haloes kept per bin at most.
    """
    m200m = np.asarray(m200m, float)
    ok = np.flatnonzero(m200m >= MIN_PARTICLES * particle_mass)
    if not len(ok):
        return ok
    rng = np.random.default_rng(rng_seed)
    b = np.floor(np.log10(m200m[ok]) / DLOG).astype(int)
    keep = []
    for v in np.unique(b):
        idx = ok[b == v]
        keep.append(idx if len(idx) <= n_per_bin else rng.choice(idx, n_per_bin, replace=False))
    return np.sort(np.concatenate(keep))


def sample(hosts, a, omega_m, particle_mass, rng_seed):
    """Return (haloes, n_above): the columns of the sampled haloes and the number of haloes above MIN_PARTICLES.

    The haloes have ``id``, ``M200m`` (Msun/h), ``R200m`` (comoving Mpc/h, from M200m and the mean matter
    density), ``pos`` (comoving Mpc/h), ``vel`` (physical peculiar km/s), ``rs`` (comoving Mpc/h) and ``Mvir``
    (Msun/h), from the distinct haloes `hosts` of :func:`prod_dmo_nbody.analysis.output.read_catalogue`.
    """
    m = np.asarray(hosts["M200b"], float)
    sel = select(m, particle_mass, rng_seed)
    haloes = {
        "id": np.asarray(hosts["ID"], np.int64)[sel],
        "M200m": m[sel],
        "R200m": cosmology.radius(m[sel], "200m", a, omega_m),
        "pos": np.asarray(hosts["pos"], float).reshape(-1, 3)[sel],
        "vel": np.stack([np.asarray(hosts[c], float) for c in ("VX", "VY", "VZ")], axis=1).reshape(-1, 3)[sel],
        "rs": 1e-3 * np.asarray(hosts["Rs"], float)[sel],
        "Mvir": np.asarray(hosts["Mvir"], float)[sel],
    }
    return haloes, int((m >= MIN_PARTICLES * particle_mass).sum())


@numba.njit(cache=True)
def _flag_cells(centre, reach, cs, nc):
    flag = np.zeros(nc**3, np.bool_)
    lo = np.empty(3, np.int64)
    n_c = np.empty(3, np.int64)
    for h in range(centre.shape[0]):
        for d in range(3):
            lo[d] = int(np.floor((centre[h, d] - reach[h]) / cs))
            n_c[d] = min(int(np.floor((centre[h, d] + reach[h]) / cs)) - lo[d] + 1, nc)
        for a in range(n_c[0]):
            for b in range(n_c[1]):
                for c in range(n_c[2]):
                    flag[(((lo[0] + a) % nc) * nc + (lo[1] + b) % nc) * nc + (lo[2] + c) % nc] = True
    return flag


@numba.njit(parallel=True, cache=True)
def _in_flagged(pos, flag, cs, nc):
    out = np.zeros(pos.shape[0], np.bool_)
    for i in numba.prange(pos.shape[0]):
        ix = int(pos[i, 0] / cs) % nc
        iy = int(pos[i, 1] / cs) % nc
        iz = int(pos[i, 2] / cs) % nc
        out[i] = flag[(ix * nc + iy) * nc + iz]
    return out


@numba.njit(cache=True)
def _keys(pos, cs, nc):
    keys = np.empty(pos.shape[0], np.int64)
    for i in range(pos.shape[0]):
        ix = int(pos[i, 0] / cs) % nc
        iy = int(pos[i, 1] / cs) % nc
        iz = int(pos[i, 2] / cs) % nc
        keys[i] = (ix * nc + iy) * nc + iz
    return keys


@numba.njit(parallel=True, cache=True)
def _shells(pos, vel, vfac, cells, starts, cs, nc, box, centre, radius, hvel, rmin, rmax, nr,
            counts, inner, svr, svr2, svt2):
    lnr0 = np.log(rmin)
    dlnr = np.log(rmax / rmin) / nr
    half = 0.5 * box
    for h in numba.prange(centre.shape[0]):
        rr = rmax * radius[h]
        lo = np.empty(3, np.int64)
        n_c = np.empty(3, np.int64)
        for d in range(3):
            lo[d] = int(np.floor((centre[h, d] - rr) / cs))
            n_c[d] = min(int(np.floor((centre[h, d] + rr) / cs)) - lo[d] + 1, nc)
        for a in range(n_c[0]):
            ix = (lo[0] + a) % nc
            for b in range(n_c[1]):
                iy = (lo[1] + b) % nc
                for c in range(n_c[2]):
                    key = (ix * nc + iy) * nc + (lo[2] + c) % nc
                    j = np.searchsorted(cells, key)
                    if j == cells.shape[0] or cells[j] != key:
                        continue
                    for p in range(starts[j], starts[j + 1]):
                        dx = pos[p, 0] - centre[h, 0]
                        dy = pos[p, 1] - centre[h, 1]
                        dz = pos[p, 2] - centre[h, 2]
                        if abs(dx) > half:
                            dx -= box * np.rint(dx / box)
                        if abs(dy) > half:
                            dy -= box * np.rint(dy / box)
                        if abs(dz) > half:
                            dz -= box * np.rint(dz / box)
                        r2 = dx * dx + dy * dy + dz * dz
                        if r2 >= rr * rr:
                            continue
                        r = np.sqrt(r2)
                        if r < rmin * radius[h]:
                            inner[h] += 1
                            continue
                        k = max(0, min(int(np.floor((np.log(r / radius[h]) - lnr0) / dlnr)), nr - 1))
                        counts[h, k] += 1
                        vx = vel[p, 0] * vfac - hvel[h, 0]
                        vy = vel[p, 1] * vfac - hvel[h, 1]
                        vz = vel[p, 2] * vfac - hvel[h, 2]
                        vr = (vx * dx + vy * dy + vz * dz) / r
                        svr[h, k] += vr
                        svr2[h, k] += vr * vr
                        svt2[h, k] += vx * vx + vy * vy + vz * vz - vr * vr


class Profiles:
    """The shell sums of a sample of haloes, accumulated over the chunks of particles of one output.

    Parameters
    ----------
    box : float
        Side of the box, in comoving Mpc/h.
    a : float
        Scale factor of the output; the snapshot's velocities times sqrt(a) are peculiar velocities in km/s.
    haloes : dict
        The sampled haloes of :func:`sample`.
    """

    def __init__(self, box, a, haloes):
        self.box, self.a, self.haloes = float(box), float(a), haloes
        nh = len(haloes["M200m"])
        self.counts = np.zeros((nh, N_R), np.int64)
        self.inner = np.zeros(nh, np.int64)
        self.svr, self.svr2, self.svt2 = (np.zeros((nh, N_R)) for _ in range(3))
        self.n_near = 0
        self.wall_s = 0.0
        self.centre = np.ascontiguousarray(np.mod(haloes["pos"], box), np.float64).reshape(-1, 3)
        self.radius = np.ascontiguousarray(haloes["R200m"], np.float64)
        self.hvel = np.ascontiguousarray(haloes["vel"], np.float64).reshape(-1, 3)
        reach = R_MAX * self.radius
        self.flag = _flag_cells(self.centre, reach, self.box / NC_MASK, NC_MASK) if nh else None
        self.nc = int(max(3, min(NC_MAX, np.floor(self.box / reach.min())))) if nh else 3

    def __len__(self):
        return len(self.radius)

    def near(self, pos):
        """Return True for the particles in a cell of the NC_MASK^3 grid within R_MAX R200m of a sampled halo."""
        pos = np.ascontiguousarray(pos, np.float64)
        if not len(self):
            return np.zeros(len(pos), bool)
        return _in_flagged(np.mod(pos, self.box), self.flag, self.box / NC_MASK, NC_MASK)

    def add(self, pos, velocities):
        """Add a chunk of particles; return self.

        Parameters
        ----------
        pos : array_like
            Comoving positions of the chunk's particles, one row of three per particle, in Mpc/h.
        velocities : ndarray or prod_dmo_nbody.io.snapshots.Rows
            The velocities of the same particles as stored by GADGET (km/s / sqrt(a)); only the rows of the
            particles near a sampled halo are read from a :class:`~prod_dmo_nbody.io.snapshots.Rows`.
        """
        t0 = time.time()
        mask = self.near(pos)
        if mask.any():
            p = np.mod(np.asarray(pos, np.float64)[mask], self.box)
            v = velocities[mask] if isinstance(velocities, np.ndarray) else velocities.take(mask)
            cs = self.box / self.nc
            keys = _keys(p, cs, self.nc)
            order = np.argsort(keys, kind="stable")
            cells, first = np.unique(keys[order], return_index=True)
            starts = np.append(first, len(order)).astype(np.int64)
            _shells(np.ascontiguousarray(p[order]), np.ascontiguousarray(np.asarray(v, np.float64)[order]),
                    np.sqrt(self.a), cells, starts, cs, self.nc, self.box, self.centre, self.radius, self.hvel,
                    R_MIN, R_MAX, N_R,
                    self.counts, self.inner, self.svr, self.svr2, self.svt2)
            self.n_near += int(mask.sum())
        self.wall_s += time.time() - t0
        return self

    def reduce(self, comm=None, root=0):
        """Sum the shell sums over the ranks of `comm` into rank `root`; return self."""
        for arr in (self.counts, self.inner, self.svr, self.svr2, self.svt2):
            parallel.reduce_sum(arr, comm, root)
        self.n_near = parallel.sum_scalar(self.n_near, comm)
        return self

    def group(self, n_above, rng_seed, particle_mass):
        """Return the ``profiles/200m`` group.

        Parameters
        ----------
        n_above : int
            Distinct haloes above MIN_PARTICLES particles of M200m (:func:`sample`).
        rng_seed : int
            Seed of the draw.
        particle_mass : float
            Particle mass, in Msun/h.
        """
        h = self.haloes
        f32 = np.float32
        data = {
            "r_edges": Column(r_edges(), "1", "edges of the shells, in units of each halo's R200m"),
            "id": Column(h["id"], "1", "Rockstar ID in the output's catalogue"),
            "mass": Column(h["M200m"], "Msun/h", "M200m (Rockstar's M200b, bound particles)"),
            "radius": Column(h["R200m"], "Mpc/h", "comoving R200m from M200m and the mean matter density"),
            "pos": Column(np.asarray(h["pos"], np.float64), "Mpc/h", "comoving centre (Rockstar), as measured"),
            "vel": Column(h["vel"].astype(f32), "km/s", "halo velocity, physical peculiar (Rockstar's core)"),
            "rs": Column(h["rs"].astype(f32), "Mpc/h",
                         "comoving NFW scale radius (Rockstar's fit; NaN where it failed)"),
            "Mvir": Column(h["Mvir"], "Msun/h", "Rockstar's Mvir (Bryan & Norman 1998)"),
            "counts": Column(self.counts.astype(np.int32), "1", "particles per shell; times particle_mass, the mass"),
            "n_inner": Column(self.inner.astype(np.int32), "1", "particles inside the first edge"),
            "sum_vr": Column(self.svr.astype(f32), "km/s", "sum of the radial peculiar velocity relative to vel"),
            "sum_vr2": Column(self.svr2.astype(f32), "(km/s)^2", "sum of its square"),
            "sum_vt2": Column(self.svt2.astype(f32), "(km/s)^2",
                              "sum of the square of the tangential velocity (two components)"),
        }
        attrs = {"mass_definition": "200m", "min_particles": MIN_PARTICLES, "n_per_bin": N_PER_BIN,
                 "seed": int(rng_seed), "n_hosts_above_min": int(n_above), "particle_mass": float(particle_mass),
                 "n_particles_near": int(self.n_near)}
        return Group("profiles/200m", data, attrs)
