"""Cloud-in-cell meshes accumulated particle chunk by particle chunk, interlaced, folded and summed over MPI ranks.

A :class:`Mesh` holds the CIC counts of one field on two ng^3 meshes, the second shifted by half a
cell (interlacing; Sefusatti et al. 2016, MNRAS 460, 3624), in a box of side L / fold.
Folding maps every position modulo L / fold, so that the mesh samples the modes of the full box
at k = fold k_f q (Jenkins et al. 1998, ApJ 499, 20): with folds 1, 4 and 16 an ng = 512 mesh reaches
16 times its own Nyquist frequency.
Painting is additive, so the counts of disjoint particle sets add: :meth:`Mesh.add` takes the
particles in any number of chunks, and :meth:`Mesh.reduce` sums the meshes of every MPI rank.
The result does not depend on how the particles were split, beyond the order of floating-point
additions (the chunk-invariance tests check 1, 2, 7 and 16 pieces).
:meth:`Mesh.modes` returns the Fourier modes of the density contrast, interlaced and divided by the
CIC window, normalised so that ``P(k) = |delta_k|^2 / V`` with V the volume of the full box at every fold.

The painting runs in parallel with numba over slabs of the first axis: slab s writes planes s and s + 1,
so even slabs never share a plane, nor do odd ones (port of the feasibility study, ``wp1feas/spectra.py``).
The particles are sorted by slab with a stable counting sort, itself in parallel over blocks of particles
(:func:`_slab_order_blocks`), so that every cell adds its particles in the order of the chunk whatever the threads.
"""

import numba
import numpy as np
import scipy.fft as sfft

from prod_dmo_nbody import parallel


@numba.njit(cache=True)
def _slab_order(ix, ng):
    """Return the particle indices sorted by slab (counting sort) and the start of each slab."""
    starts = np.zeros(ng + 1, np.int64)
    for i in range(ix.shape[0]):
        starts[ix[i] + 1] += 1
    for s in range(ng):
        starts[s + 1] += starts[s]
    fill = starts[:-1].copy()
    order = np.empty(ix.shape[0], np.int64)
    for i in range(ix.shape[0]):
        s = ix[i]
        order[fill[s]] = i
        fill[s] += 1
    return order, starts


SORT_BLOCK = 1 << 20
"""Particles per block of the parallel counting sort of :func:`_slab_order_blocks`."""


@numba.njit(parallel=True, cache=True)
def _slab_order_blocks(pos, inv_cell, shift, ng, block):
    """Return the result of :func:`_slab_order` of the slabs of `pos`, computed in parallel over blocks of particles.

    The slab of a particle is ``floor(x inv_cell - shift) mod ng``, as :func:`paint` computes it; each block counts
    its particles per slab, the blocks' offsets come from the counts of the slabs and blocks before, and each block
    then places its particles in their order, so that the sort stays stable and equal to the serial one.
    """
    n = pos.shape[0]
    nb = (n + block - 1) // block
    ix = np.empty(n, np.int64)
    counts = np.zeros((nb, ng), np.int64)
    for b in numba.prange(nb):
        for i in range(b * block, min(n, (b + 1) * block)):
            s = int(np.floor(pos[i, 0] * inv_cell - shift)) % ng
            ix[i] = s
            counts[b, s] += 1
    starts = np.zeros(ng + 1, np.int64)
    offset = np.empty((nb, ng), np.int64)
    run = 0
    for s in range(ng):
        starts[s] = run
        for b in range(nb):
            offset[b, s] = run
            run += counts[b, s]
    starts[ng] = run
    order = np.empty(n, np.int64)
    for b in numba.prange(nb):
        fill = offset[b].copy()
        for i in range(b * block, min(n, (b + 1) * block)):
            s = ix[i]
            order[fill[s]] = i
            fill[s] += 1
    return order, starts


@numba.njit(cache=True)
def _paint_slab(pos, w, order, starts, s, ng, inv_cell, shift, rho):
    for j in range(starts[s], starts[s + 1]):
        i = order[j]
        x = pos[i, 0] * inv_cell - shift
        y = pos[i, 1] * inv_cell - shift
        z = pos[i, 2] * inv_cell - shift
        x0 = np.floor(x)
        y0 = np.floor(y)
        z0 = np.floor(z)
        dx, dy, dz = x - x0, y - y0, z - z0
        ix0 = int(x0) % ng
        iy0 = int(y0) % ng
        iz0 = int(z0) % ng
        ix1, iy1, iz1 = (ix0 + 1) % ng, (iy0 + 1) % ng, (iz0 + 1) % ng
        m = w[i] if w.shape[0] > 0 else 1.0
        tx0, tx1 = (1.0 - dx) * m, dx * m
        ty0, ty1 = 1.0 - dy, dy
        tz0, tz1 = 1.0 - dz, dz
        rho[ix0, iy0, iz0] += tx0 * ty0 * tz0
        rho[ix0, iy0, iz1] += tx0 * ty0 * tz1
        rho[ix0, iy1, iz0] += tx0 * ty1 * tz0
        rho[ix0, iy1, iz1] += tx0 * ty1 * tz1
        rho[ix1, iy0, iz0] += tx1 * ty0 * tz0
        rho[ix1, iy0, iz1] += tx1 * ty0 * tz1
        rho[ix1, iy1, iz0] += tx1 * ty1 * tz0
        rho[ix1, iy1, iz1] += tx1 * ty1 * tz1


@numba.njit(parallel=True, cache=True)
def _paint(pos, w, order, starts, ng, inv_cell, shift, rho):
    # For odd ng the last slab (even) shares plane 0 with slab 0, so it goes alone at the end.
    last = ng - 1 if ng % 2 else ng
    for parity in range(2):
        n_par = (last - parity + 1) // 2
        for k in numba.prange(n_par):
            _paint_slab(pos, w, order, starts, parity + 2 * k, ng, inv_cell, shift, rho)
    if ng % 2:
        _paint_slab(pos, w, order, starts, ng - 1, ng, inv_cell, shift, rho)


def paint(rho, pos, box, shift=0.0, weights=None):
    """Add the CIC counts of points to the mesh `rho` (ng^3, float64), in place, and return it.

    Parameters
    ----------
    rho : numpy.ndarray
        Mesh of shape (ng, ng, ng), float64, C-contiguous.
    pos : numpy.ndarray
        Positions, shape (n, 3), in Mpc/h; any value is wrapped periodically into the box.
    box : float
        Side of the (folded) box, in Mpc/h.
    shift : float
        Offset of the mesh, in cells (0.5 for the interlaced mesh).
    weights : numpy.ndarray, optional
        Weight of each point (1 if absent).
    """
    ng = rho.shape[0]
    if len(pos) == 0:
        return rho
    pos = np.ascontiguousarray(pos, dtype=np.float64)
    inv_cell = ng / box
    order, starts = _slab_order_blocks(pos, inv_cell, float(shift), ng, SORT_BLOCK)
    w = np.empty(0) if weights is None else np.ascontiguousarray(weights, dtype=np.float64)
    _paint(pos, w, order, starts, ng, inv_cell, shift, rho)
    return rho


@numba.njit(parallel=True, cache=True)
def _combine(d1, d2, px, py, pz, inv_w_x, inv_w_y, inv_w_z, scale):
    """d1 <- scale (d1 + d2 px py pz) / 2 times the inverse CIC window, in place."""
    n0, n1, n2 = d1.shape
    for i in numba.prange(n0):
        for j in range(n1):
            pij = px[i] * py[j]
            wij = inv_w_x[i] * inv_w_y[j] * scale * 0.5
            for k in range(n2):
                d1[i, j, k] = (d1[i, j, k] + d2[i, j, k] * pij * pz[k]) * (wij * inv_w_z[k])


@numba.njit(parallel=True, cache=True)
def _contrast(rho, norm):
    """Return rho norm - 1, a new array, computed on every thread (rho is left as it is)."""
    n0, n1, n2 = rho.shape
    out = np.empty_like(rho)
    for i in numba.prange(n0):
        for j in range(n1):
            for k in range(n2):
                out[i, j, k] = rho[i, j, k] * norm - 1.0
    return out


def _factors(ng):
    """Return the 1D phase factors e^{-i pi q / ng} and inverse squared sincs of the three axes of an rfft mesh."""
    q = sfft.fftfreq(ng, d=1.0 / ng)
    qz = sfft.rfftfreq(ng, d=1.0 / ng)

    def ph(x):
        return np.exp(-1j * np.pi / ng * x)

    def iw(x):
        return 1.0 / np.sinc(x / ng) ** 2

    return ph(q), ph(q), ph(qz), iw(q), iw(q), iw(qz)


class Mesh:
    """CIC counts of one field on two interlaced ng^3 meshes in a box of side L / fold.

    Parameters
    ----------
    box : float
        Side of the simulation box, in Mpc/h.
    ng : int
        Cells per side of the mesh.
    fold : int
        Folding factor: positions are taken modulo box / fold (1: no folding).
    """

    def __init__(self, box, ng, fold=1):
        self.box, self.ng, self.fold = float(box), int(ng), int(fold)
        self.rho = np.zeros((2, ng, ng, ng))
        self.weight = 0.0

    @property
    def side(self):
        """Side of the folded box, in Mpc/h."""
        return self.box / self.fold

    def add(self, pos, weights=None):
        """Paint one chunk of points (positions in Mpc/h, optional weights) on both meshes."""
        paint(self.rho[0], pos, self.side, 0.0, weights)
        paint(self.rho[1], pos, self.side, 0.5, weights)
        self.weight += float(len(pos) if weights is None else np.sum(weights))
        return self

    def reduce(self, comm=None, root=0):
        """Sum the meshes and the total weight of every rank into rank `root` (no-op without MPI)."""
        parallel.reduce_sum(self.rho, comm, root)
        self.weight = parallel.sum_scalar(self.weight, comm)
        return self

    def modes(self, workers=None):
        """Return the rfft modes of the density contrast of the full box, interlaced and window-divided.

        Mode q of a folded mesh is the mode k = fold k_f q of the full box, and the modes are normalised so that
        ``P(k) = |delta_k|^2 / V`` with V = L^3 the volume of the full box at every fold.
        (The folded field's own contrast is the full one divided by fold^3, since the folded box holds all the
        mass in a volume fold^3 smaller; the scale (L / ng)^3 restores it.)
        Raise ValueError on an empty mesh.
        """
        if self.weight <= 0:
            raise ValueError("the mesh is empty: no particle was painted")
        norm = self.ng**3 / self.weight
        d1 = sfft.rfftn(_contrast(self.rho[0], norm), workers=workers, overwrite_x=True)
        d2 = sfft.rfftn(_contrast(self.rho[1], norm), workers=workers, overwrite_x=True)
        # The shifted mesh samples the field at x + cell/2, so its transform carries e^{+ik.cell/2}: remove it.
        _combine(d1, d2, *_factors(self.ng), (self.box / self.ng) ** 3)
        return d1
