"""Linear matter power spectrum of a suite cosmology, from CAMB, and the N-GenIC table that seeds the runs.

:func:`camb_power` solves CAMB at z = 0 with the cosmology's own A_s, massless neutrinos and no
non-linear correction, and returns P_lin(k) with the sigma_8 of that same power spectrum.
:func:`ngenic_table` writes the power spectrum in the format of GADGET-4's N-GenIC (log10 k, log10 Delta^2).
The runs set ``Sigma8`` to the sigma_8 returned here, so N-GenIC's renormalisation
(``ReNormalizeInputSpectrum 1``) leaves the amplitude unchanged and the initial conditions follow A_s.
:func:`check_sigma8` compares that sigma_8 with the value frozen in ``suite/suite.yaml``.

For the massless-neutrino runs P_cb equals P_m; the neutrino runs of PKDGRAV3 get their own tables in P5.
"""

from dataclasses import dataclass

import numpy as np

KMIN = 1e-5
"""Smallest wavenumber of the tables, in h/Mpc."""
KMAX = 400.0
"""Largest wavenumber of the tables, in h/Mpc; above the Nyquist frequency of every run of the suite."""
NPOINTS = 2000
"""Points of the tables, log-spaced in k."""
SIGMA8_RTOL = 1e-3
"""Largest relative difference allowed between CAMB's sigma_8 and the frozen value."""


@dataclass(frozen=True)
class LinearPower:
    """P_lin(k) at z = 0 of one cosmology.

    Attributes
    ----------
    k : numpy.ndarray
        Wavenumbers, in h/Mpc.
    pk : numpy.ndarray
        Linear matter power spectrum at z = 0, in (Mpc/h)^3.
    sigma8 : float
        rms of the linear density contrast in spheres of 8 Mpc/h at z = 0, from CAMB.
    camb_version : str
        Version of CAMB that solved the spectrum.
    """

    k: np.ndarray
    pk: np.ndarray
    sigma8: float
    camb_version: str


def camb_power(cosmo, kmin=KMIN, kmax=KMAX, npoints=NPOINTS):
    """Return the linear matter power spectrum at z = 0 of a suite cosmology, from CAMB.

    Parameters
    ----------
    cosmo : dict
        A cosmology of ``suite/suite.yaml``: ``omega_m``, ``omega_b``, ``h``, ``n_s`` and ``A_s_1e9``
        (10^9 A_s at the pivot 0.05/Mpc).  Flat, w = -1, massless neutrinos.
    kmin, kmax : float
        Range of the table, in h/Mpc.
    npoints : int
        Number of points, log-spaced in k.
    """
    import camb

    h = cosmo["h"]
    pars = camb.set_params(H0=100.0 * h, ombh2=cosmo["omega_b"] * h * h,
                           omch2=(cosmo["omega_m"] - cosmo["omega_b"]) * h * h, mnu=0.0, num_massive_neutrinos=0,
                           As=cosmo["A_s_1e9"] * 1e-9, ns=cosmo["n_s"], WantTransfer=True, kmax=1.05 * kmax * h,
                           redshifts=[0.0])
    pars.NonLinear = camb.model.NonLinear_none
    res = camb.get_results(pars)
    k, _, pk = res.get_matter_power_spectrum(minkh=kmin, maxkh=kmax, npoints=npoints)
    return LinearPower(np.asarray(k), np.asarray(pk[0]), float(res.get_sigma8_0()), camb.__version__)


def check_sigma8(lin, cosmo, rtol=SIGMA8_RTOL):
    """Raise ValueError if the sigma_8 of `lin` differs from the frozen ``cosmo["sigma8"]`` by more than `rtol`."""
    rel = lin.sigma8 / cosmo["sigma8"] - 1.0
    if abs(rel) > rtol:
        raise ValueError(f"cosmology {cosmo['id']}: CAMB sigma8 = {lin.sigma8:.6f} differs from the frozen "
                         f"{cosmo['sigma8']:.6f} by {rel:+.2e} (tolerance {rtol:.0e})")
    return rel


def tophat(x):
    """Return the Fourier transform of a spherical top-hat of unit volume, W(x) = 3 (sin x - x cos x) / x^3."""
    x = np.asarray(x, float)
    small = x < 1e-3
    xs = np.where(small, 1.0, x)
    return np.where(small, 1.0 - x**2 / 10.0, 3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3)


SIGMA_BLOCK = 4096
"""Radii evaluated together by :func:`sigma_r`: about 65 MB per array of a block against a table of 2 000 k."""


def sigma_r(k, pk, r, block=SIGMA_BLOCK):
    """Return the rms linear density contrast in top-hat spheres of radius `r` (Mpc/h).

    This is sigma^2(R) = 1 / (2 pi^2) times the integral of k^2 P(k) W^2(kR) dk, by the trapezoidal rule in
    ln k over the table; the table must extend well beyond 1/R on both sides.
    The radii are taken `block` at a time, so that the memory does not grow with their number; each radius gets
    the same value whatever the block.
    Equal radii are evaluated once: the masses of a Rockstar catalogue are written with five significant digits,
    so the 1.4 million haloes of output 6 of ``c00_L0480_N0752`` hold 3 519 to 5 053 distinct masses per mass
    definition (R28).

    Parameters
    ----------
    k : numpy.ndarray
        Wavenumbers, in h/Mpc, increasing and log-spaced.
    pk : numpy.ndarray
        Power spectrum, in (Mpc/h)^3.
    r : float or numpy.ndarray
        Radii, in Mpc/h.
    block : int
        Radii evaluated together.
    """
    r, inverse = np.unique(np.atleast_1d(np.asarray(r, float)), return_inverse=True)
    k, pk = np.asarray(k, float), np.asarray(pk, float)
    dlnk = np.diff(np.log(k))[None, :]
    out = np.empty(len(r))
    for i0 in range(0, len(r), int(block)):
        rb = r[i0 : i0 + int(block)]
        f = k[None, :] ** 3 * pk[None, :] * tophat(k[None, :] * rb[:, None]) ** 2 / (2.0 * np.pi**2)
        out[i0 : i0 + len(rb)] = np.sqrt(np.sum(0.5 * (f[:, 1:] + f[:, :-1]) * dlnk, axis=1))
    return out[inverse.reshape(-1)]


def ngenic_table(k, pk):
    """Return the N-GenIC table of a power spectrum: lines of log10 k (h/Mpc) and log10 Delta^2 = log10(k^3 P / 2 pi^2).
    """
    delta2 = np.asarray(k) ** 3 * np.asarray(pk) / (2.0 * np.pi**2)
    return "".join(f"{a:.8e} {b:.8e}\n" for a, b in zip(np.log10(k), np.log10(delta2), strict=True))


def read_ngenic_table(text):
    """Return (k, P) in h/Mpc and (Mpc/h)^3 from the text of an N-GenIC table, the inverse of :func:`ngenic_table`."""
    arr = np.loadtxt(text.splitlines(), ndmin=2)
    k = 10.0 ** arr[:, 0]
    return k, 10.0 ** arr[:, 1] * 2.0 * np.pi**2 / k**3
