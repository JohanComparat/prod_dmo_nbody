"""The halo counts of a box at low particle number: mass quantisation and the smooth resolution deficit.

A halo of a box of particle mass m_p has a mass n m_p with n an integer, so a bin of the mass function between
M_lo and M_hi holds the haloes of the integers in [M_lo / m_p, M_hi / m_p), whose number differs from the width
of the bin in particles by up to one.
At 20-50 particles and 0.1-dex bins that changes the count of a bin by -13 to +11 per cent against a box of
continuous masses, a pattern fixed by m_p and the bin edges alone (:func:`quantisation`): it is the same in two
cosmologies of equal Omega_m (equal m_p in a ratio box) and differs between two cosmologies of different Omega_m.
What remains, the smooth deficit S(n) of a coarse box against a box of 64 times more particles from the same
modes (the cancellation test C8, :mod:`prod_dmo_nbody.cancellation`), is modelled as

    S(n, nu) = 1 - A (n / 20)^(-alpha) (nu / nu_0)^beta,

with n the particles of the bin centre and nu = delta_c / sigma(M, z) its peak height (:func:`fit`).
The ratio scheme needs S_c(n_c, nu_c) / S_Planck(n_P, nu_P) = 1 within 1 per cent at the edge of each window,
in every cosmology of the suite (:func:`ratio`, :func:`required_particles`).
"""

import numpy as np
from scipy import optimize

from prod_dmo_nbody import cosmology, linear

DELTA_C = 1.686
"""Linear collapse threshold of the peak height nu = delta_c / sigma."""
NU_0 = 2.0
"""Pivot of the peak-height term of the deficit."""
N_PIVOT = 20.0
"""Pivot of the particle-number term of the deficit."""


def integers_in(lo, hi):
    """Return the integers n with lo <= n < hi."""
    return np.arange(np.ceil(lo), np.ceil(hi))


def quantisation(edges, m_p, slope):
    """Return, per bin of `edges` (Msun/h), the count of a box of particle mass `m_p` over that of continuous masses.

    The haloes of n particles fall in the bin that holds n m_p; with dN/dn proportional to n^-slope in the bin,
    the factor is sum_n n^-slope over the integers of the bin, over the integral of n^-slope across it.

    Parameters
    ----------
    edges : array_like
        Mass bin edges, in Msun/h.
    m_p : float
        Particle mass, in Msun/h.
    slope : float or array_like
        Logarithmic slope of dN/dn (per bin, or one for all), about 1.9 at these masses.
    """
    e = np.asarray(edges, float) / float(m_p)
    s = np.broadcast_to(np.asarray(slope, float), (len(e) - 1,))
    out = np.empty(len(e) - 1)
    for i, (lo, hi) in enumerate(zip(e[:-1], e[1:], strict=True)):
        n = integers_in(lo, hi)
        integral = np.log(hi / lo) if abs(s[i] - 1) < 1e-9 else (hi ** (1 - s[i]) - lo ** (1 - s[i])) / (1 - s[i])
        out[i] = np.sum(n ** -s[i]) / integral if integral > 0 else np.nan
    return out


def local_slope(counts, edges):
    """Return the slope of dN/dn per bin from counts of log-spaced bins (centred difference, ends one-sided).

    For bins of equal width in ln M, N_bin ∝ M^(1 - slope), so slope = 1 - dln N_bin / dln M.
    """
    c = np.asarray(counts, float)
    lm = np.log(np.sqrt(np.asarray(edges)[1:] * np.asarray(edges)[:-1]))
    with np.errstate(divide="ignore", invalid="ignore"):
        g = np.gradient(np.log(np.where(c > 0, c, np.nan)), lm)
    return 1.0 - g


def peak_height(m, a, plin, omega_m):
    """Return nu = delta_c / sigma(M, a) of masses `m` (Msun/h).

    `plin` is the linear power spectrum at z = 0 (:class:`~prod_dmo_nbody.linear.LinearPower`).
    """
    r = (3.0 * np.asarray(m, float) / (4.0 * np.pi * cosmology.rho_m(omega_m))) ** (1.0 / 3.0)
    return DELTA_C / (linear.sigma_r(plin.k, plin.pk, r) * cosmology.growth_factor(a, omega_m))


def model(theta, n, nu):
    """Return S(n, nu) = 1 - A (n / 20)^-alpha (nu / nu_0)^beta for theta = (A, alpha, beta)."""
    amp, alpha, beta = theta
    return 1.0 - amp * (np.asarray(n) / N_PIVOT) ** -alpha * (np.asarray(nu) / NU_0) ** beta


def fit(n, nu, s, err, beta=True):
    """Return the least-squares fit of :func:`model` to the smooth deficits `s` (errors `err`) at (`n`, `nu`).

    The result holds ``theta`` (A, alpha, beta), its covariance ``cov``, ``chi2`` and ``dof``; with `beta` False
    the peak-height term is held at beta = 0.
    """
    n, nu, s, err = map(lambda x: np.asarray(x, float), (n, nu, s, err))

    def f(_, amp, alpha, b=0.0):
        return model((amp, alpha, b), n, nu)

    p0 = (0.2, 0.7, 0.0) if beta else (0.2, 0.7)
    p, cov = optimize.curve_fit(f, None, s, p0=p0, sigma=err, absolute_sigma=True)
    theta = np.array([*p, 0.0]) if not beta else p
    if not beta:
        cov = np.pad(cov, ((0, 1), (0, 1)))
    chi2 = float(np.sum(((s - model(theta, n, nu)) / err) ** 2))
    return {"theta": theta.tolist(), "cov": cov.tolist(), "chi2": chi2, "dof": int(len(s) - len(p0))}


def ratio(theta, n_c, nu_c, n_p, nu_p):
    """Return S_c / S_Planck of a bin with n_c, nu_c in cosmology c and n_p, nu_p at Planck (:func:`model`)."""
    return model(theta, n_c, nu_c) / model(theta, n_p, nu_p)


def ratio_err(theta, cov, n_c, nu_c, n_p, nu_p, eps=1e-6):
    """Return the error of :func:`ratio` from the covariance `cov` of `theta` (linear propagation)."""
    theta = np.asarray(theta, float)
    g = np.empty((len(theta),) + np.shape(np.broadcast_arrays(n_c, nu_c)[0]))
    for i in range(len(theta)):
        d = np.zeros_like(theta)
        d[i] = eps
        g[i] = (ratio(theta + d, n_c, nu_c, n_p, nu_p) - ratio(theta - d, n_c, nu_c, n_p, nu_p)) / (2 * eps)
    return np.sqrt(np.einsum("i...,ij,j...->...", g, np.asarray(cov), g))


def required_particles(theta, cov, cases, tol=0.01, n_grid=None, k_sigma=1.0):
    """Return the smallest particle number at Planck at which every case keeps ``|S_c / S_P - 1| + k_sigma err <= tol``.

    Parameters
    ----------
    theta, cov : array_like
        Parameters of :func:`model` and their covariance (:func:`fit`).
    cases : dict
        {name: callable}; ``case(n_p)`` returns (n_c, nu_c, nu_p) of the bins whose Planck particle number is
        `n_p` (scalars or arrays, for instance over the outputs of a run).
    tol : float
        Largest departure of S_c / S_P from 1.
    n_grid : array_like, optional
        Particle numbers tried, in increasing order; 241 log-spaced values from 10 to 2 000 by default.
    k_sigma : float
        Multiple of the model error added to the departure.

    Returns
    -------
    dict
        ``n``, the first particle number of the grid that passes (None if none does), ``worst``, the case with the
        largest departure there, and ``deviation``, that departure.
    """
    grid = np.unique(np.round(np.geomspace(10, 2000, 241), 1)) if n_grid is None else np.asarray(n_grid, float)
    for n_p in grid:
        worst = (0.0, None)
        for name, case in cases.items():
            n_c, nu_c, nu_p = case(n_p)
            r = ratio(theta, n_c, nu_c, n_p, nu_p)
            e = ratio_err(theta, cov, n_c, nu_c, n_p, nu_p)
            dev = float(np.max(np.abs(r - 1) + k_sigma * e))
            if dev > worst[0]:
                worst = (dev, name)
        if worst[0] <= tol:
            return {"n": float(n_p), "worst": worst[1], "deviation": worst[0]}
    return {"n": None, "worst": None, "deviation": None}
