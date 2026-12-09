"""Errors of the suite on b, dn/dM and c per 0.5-dex window of M_200m, at a particle cut of the ratio boxes.

Ported from the feasibility study (``scripts/70_suite_errors.py``, ``docs/24_suite_errors.md``), whose formulas
were tested on periodic boxes with fixed amplitudes (``scripts/71``).
In a box of side L and particle mass m_p, a window of abundance n and bias b entering above n_p m_p at its lower
edge has

- b: sigma_b / b = [b^2 n sum_{2 pi / L <= k <= 0.1} N_k P(k)]^(-1/2);
- dn/dM: sigma_n / n = (n L^3)^(-1/2) (Poisson);
- c: sigma_<ln c> = sigma_ln c / (n L^3)^(1/2).

The boxes of a set that resolve a window are combined in inverse variance.
A ratio to Planck with the same phases keeps a fraction `s` of the noise of two independent boxes, so the ratio
error is sqrt(2) s times that of the ratio boxes combined.
The error of one cosmology is the reference and the ratio added in quadrature.
A window that no ratio box resolves has no ratio, and its total is infinite rather than the reference alone.
"""

import numpy as np

QUANTITIES = ("b", "dn/dM", "c")
HALF_DEX = 0.25
"""Half width of a window, in dex of M_200m."""
K_MAX = 0.1
"""Largest wavenumber of the bias error, in h/Mpc."""
S_DESIGN = 0.35
"""Noise kept by a same-phase ratio (feasibility, the largest measured by scripts/71)."""
REFERENCE_CUTS = {"b": 200, "dn/dM": 500, "c": 2000}
"""Particles at the lower edge of a window in a reference box (D30)."""


def ratio_cuts(n_cut):
    """Return the particles at the lower edge of a window in a ratio box: `n_cut` for b and dn/dM, 2 000 for c."""
    return {"b": n_cut, "dn/dM": n_cut, "c": 2000}


def large_scale_sum(box, k, pk, kmax=K_MAX):
    """Return sum_k N_k P(k) from 2 pi / `box` to `kmax`, as V / (2 pi^2) int k^2 P dk (box in Mpc/h, P in (Mpc/h)^3).

    Zero when the fundamental mode exceeds `kmax`.
    """
    kf = 2.0 * np.pi / box
    if kf >= kmax:
        return 0.0
    q = np.geomspace(kf, kmax, 300)
    return float(np.trapezoid(box**3 / (2.0 * np.pi**2) * q**2 * np.interp(q, k, pk), q))


def box_errors(box, mp, cuts, log10m, windows, sigma_lnc, sp):
    """Return {quantity: fractional error per window} of one box; NaN where the window is not resolved.

    Parameters
    ----------
    box : float
        Side, comoving Mpc/h.
    mp : float
        Particle mass, Msun/h.
    cuts : dict
        Particles at the lower edge of a window, per quantity.
    log10m : array
        Window centres, log10 M_200m in Msun/h.
    windows : array, shape (len(log10m), 2)
        Abundance n ((Mpc/h)^-3) and mean bias of each window.
    sigma_lnc : array
        Scatter of ln c in each window.
    sp : float
        :func:`large_scale_sum` of the box.
    """
    log10m = np.asarray(log10m, float)
    n, b = np.asarray(windows, float).T
    lo = 10.0 ** (log10m - HALF_DEX)
    vol = box**3
    with np.errstate(divide="ignore"):
        err = {"b": np.sqrt(1.0 / (n * sp)) / b if sp > 0 else np.full(n.size, np.inf),
               "dn/dM": 1.0 / np.sqrt(n * vol),
               "c": np.asarray(sigma_lnc, float) / np.sqrt(n * vol)}
    return {q: np.where(lo >= cuts[q] * mp, err[q], np.nan) for q in QUANTITIES}


def combine(errs):
    """Return the inverse-variance combination of several :func:`box_errors`; NaN where no box resolves a window."""
    out = {}
    for q in QUANTITIES:
        w = np.nansum(np.array([e[q] for e in errs], float) ** -2.0, axis=0)
        out[q] = np.where(w > 0, 1.0 / np.sqrt(np.where(w > 0, w, 1.0)), np.nan)
    return out


def suite_errors(reference, ratio, s=S_DESIGN):
    """Return (reference, ratio, total) errors per window from lists of :func:`box_errors` of each set.

    The ratio error is sqrt(2) `s` times the combined ratio boxes; the total adds the two in quadrature and is
    infinite where either is not resolved.
    """
    r, t = combine(reference), combine(ratio)
    t = {q: np.sqrt(2.0) * s * v for q, v in t.items()}
    tot = {q: np.where(np.isfinite(r[q]) & np.isfinite(t[q]), np.hypot(r[q], t[q]), np.inf) for q in QUANTITIES}
    return r, t, tot
