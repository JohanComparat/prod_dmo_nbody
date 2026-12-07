"""Shell-averaged power spectra from the modes of :class:`~prod_dmo_nbody.analysis.mesh.Mesh`, over several foldings.

The modes of an ng^3 mesh in a box of side L / fold sit at k = fold k_f q, with k_f = 2 pi / L.
:func:`shells` averages Re(delta_1 delta_2^*) / L^3 over shells of width fold k_f: shell i holds the
modes with ``i + 1/2 <= |q| < i + 3/2``, up to the Nyquist frequency, and the rfft modes with
0 < q_z < ng/2 count twice (the full sphere).
The sums run in numba over the mesh, without storing ``|k|``, so the memory is that of the modes.
:func:`combine` joins the power spectra of increasing foldings: each fold contributes the shells with
k <= kmax_fraction k_Nyq(fold) above the last k kept from the fold before, up to a largest k if given.
:func:`low_modes` returns the modes with ``0 < |k| <= kmax``, kept to build the linear modes of the run.
"""

from dataclasses import dataclass

import numba
import numpy as np

from prod_dmo_nbody.io.store import Column, Group

KMAX_FRACTION = 0.5
"""Fraction of each fold's Nyquist frequency up to which its shells are kept."""


@numba.njit(parallel=True, cache=True)
def _shell_sums(d1, d2, ng, nbins):
    n0, n1, n2 = d1.shape
    part = np.zeros((n0, 3, nbins))
    half = ng // 2
    for i in numba.prange(n0):
        qx = i if i < (ng + 1) // 2 else i - ng
        for j in range(n1):
            qy = j if j < (ng + 1) // 2 else j - ng
            for k in range(n2):
                q2 = qx * qx + qy * qy + k * k
                if q2 == 0:
                    continue
                q = np.sqrt(q2)
                b = int(np.floor(q + 0.5)) - 1
                if b >= nbins:
                    continue
                w = 1.0 if (k == 0 or (ng % 2 == 0 and k == half)) else 2.0
                a = d1[i, j, k]
                c = d2[i, j, k]
                part[i, 0, b] += w * (a.real * c.real + a.imag * c.imag)
                part[i, 1, b] += w
                part[i, 2, b] += w * q
    return part.sum(axis=0)


@dataclass(frozen=True)
class Spectrum:
    """A binned power spectrum.

    Attributes
    ----------
    k : numpy.ndarray
        Mode-weighted mean ``|k|`` of each shell, in h/Mpc.
    pk : numpy.ndarray
        Re<delta_1 delta_2^*> / V of each shell, in (Mpc/h)^3; shot noise not subtracted.
    n_modes : numpy.ndarray
        Number of modes of each shell, over the full sphere.
    fold : numpy.ndarray
        Folding factor of the mesh each shell comes from.
    """

    k: np.ndarray
    pk: np.ndarray
    n_modes: np.ndarray
    fold: np.ndarray


def shells(d1, box, ng, fold=1, d2=None):
    """Return the :class:`Spectrum` of the modes `d1` (and `d2` for a cross power spectrum) of a folded mesh.

    Parameters
    ----------
    d1, d2 : numpy.ndarray
        rfft modes of shape (ng, ng, ng // 2 + 1), from :meth:`~prod_dmo_nbody.analysis.mesh.Mesh.modes`.
    box : float
        Side of the simulation box, in Mpc/h.
    ng : int
        Cells per side of the mesh.
    fold : int
        Folding factor of the mesh.
    """
    nbins = ng // 2
    s = _shell_sums(d1, d1 if d2 is None else d2, ng, nbins)
    side = box / fold
    kf = 2.0 * np.pi / side
    n = s[1]
    return Spectrum(kf * s[2] / n, s[0] / n / box**3, n, np.full(nbins, fold, dtype=np.int32))


def combine(spectra, box, ng, kmax_fraction=KMAX_FRACTION, kmax=np.inf):
    """Join the power spectra of increasing foldings into one :class:`Spectrum`.

    Fold f contributes the shells with k <= kmax_fraction pi ng f / L whose k exceeds the largest k kept from
    the folds before it; the first fold contributes from its first shell; no shell beyond `kmax` (h/Mpc) is kept.
    """
    parts, kmax_prev = [], 0.0
    for sp in sorted(spectra, key=lambda s: int(s.fold[0])):
        knyq = np.pi * ng * int(sp.fold[0]) / box
        sel = (sp.k <= kmax_fraction * knyq) & (sp.k > kmax_prev) & (sp.k <= kmax)
        parts.append(Spectrum(sp.k[sel], sp.pk[sel], sp.n_modes[sel], sp.fold[sel]))
        if sel.any():
            kmax_prev = float(sp.k[sel].max())
    return Spectrum(*(np.concatenate([getattr(p, f) for p in parts]) for f in ("k", "pk", "n_modes", "fold")))


def low_modes(d, box, ng, kmax):
    """Return the integer wavevectors (n, 3) and complex64 values of the modes with ``0 < |k| <= kmax`` (h/Mpc).

    The wavevector of an rfft mode is (q_x, q_y, q_z) with q_z >= 0, in units of k_f = 2 pi / L; `d` must be
    the modes of an unfolded mesh.
    """
    kf = 2.0 * np.pi / box
    qmax = int(np.floor(kmax / kf))
    if qmax >= ng // 2:
        raise ValueError(f"kmax = {kmax} h/Mpc is beyond the Nyquist frequency of the mesh ({np.pi * ng / box:.4g})")
    q = np.arange(-qmax, qmax + 1)
    qx, qy, qz = np.meshgrid(q, q, np.arange(qmax + 1), indexing="ij")
    keep = (qx**2 + qy**2 + qz**2 > 0) & ((qx**2 + qy**2 + qz**2) * kf**2 <= kmax**2)
    idx = np.stack([qx[keep], qy[keep], qz[keep]], axis=1).astype(np.int32)
    return idx, d[idx[:, 0] % ng, idx[:, 1] % ng, idx[:, 2]].astype(np.complex64)


ESTIMATOR = "CIC, interlaced, window-divided; shells of width fold k_f"


def matter_group(sp, box, ng, n_particles, kmax_fraction=KMAX_FRACTION, kmax=np.inf):
    """Return the product group ``spectra/mm`` of a combined matter :class:`Spectrum`.

    The attribute ``shot_noise`` is V / N_particles, in (Mpc/h)^3; it is not subtracted from ``pk``.
    ``kmax`` is the largest k measured and ``k_nyquist_particles`` pi N^(1/3) / L, the Nyquist frequency of the
    particles, in h/Mpc.
    """
    return Group("spectra/mm", {
        "k": Column(sp.k, "h/Mpc", "mode-weighted mean |k| of the shell"),
        "pk": Column(sp.pk, "(Mpc/h)^3", "matter power spectrum, shot noise not subtracted"),
        "n_modes": Column(sp.n_modes, "1", "modes in the shell, full sphere"),
        "fold": Column(sp.fold, "1", "folding factor of the mesh the shell comes from"),
    }, {"estimator": ESTIMATOR, "ng": int(ng), "folds": sorted({int(f) for f in sp.fold}),
        "kmax_fraction": float(kmax_fraction), "shot_noise": box**3 / float(n_particles), "kmax": float(kmax),
        "k_nyquist_particles": float(np.pi * round(n_particles ** (1.0 / 3.0)) / box)})


def modes_group(idx, delta, kmax, ng):
    """Return the product group ``spectra/modes`` of the output of :func:`low_modes`."""
    return Group("spectra/modes", {
        "index": Column(idx, "1", "integer wavevector (q_x, q_y, q_z), k = 2 pi q / L, q_z >= 0"),
        "delta": Column(delta, "(Mpc/h)^3", "matter density mode, P = |delta|^2 / V"),
    }, {"kmax": float(kmax), "ng": int(ng)})
