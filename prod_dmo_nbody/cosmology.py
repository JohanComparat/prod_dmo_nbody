"""Background quantities of the flat Lambda-CDM runs: densities, particle mass, cosmic time.

The runs are flat, with massless neutrinos and w = -1, and GADGET-4 integrates them without radiation;
the cosmic time here follows the same convention, so that output times computed here are the times the
code reaches.  The fiducial cosmology is the Planck 2015 cosmology of Uchuu.
"""

import numpy as np
from scipy.special import hyp2f1

# Planck 2015 as in Uchuu (Ishiyama et al. 2021), the fiducial c00 of the suite.
H = 0.6774
OMEGA_M = 0.3089
OMEGA_B = 0.0486
N_S = 0.9667
SIGMA_8 = 0.8159

RHO_CRIT = 2.775366e11
"""Critical density today, in Msun/h per (Mpc/h)^3."""

GYR_KM_S_MPC = 977.7922216807891
"""1 / (1 km/s/Mpc) in Gyr."""


def rho_m(omega_m=OMEGA_M):
    """Return the comoving mean matter density, in Msun/h per (Mpc/h)^3.

    Parameters
    ----------
    omega_m : float
        Total matter density today (cold dark matter and baryons; massless neutrinos).
    """
    return omega_m * RHO_CRIT


def particle_mass(box, n, omega_m=OMEGA_M):
    """Return the particle mass, in Msun/h, of an n^3 run in a periodic box.

    Parameters
    ----------
    box : float
        Box side, in comoving Mpc/h.
    n : int
        Particles per dimension.
    omega_m : float
        Total matter density today.
    """
    return rho_m(omega_m) * (box / n) ** 3


def cosmic_time(a, omega_m=OMEGA_M, h=H):
    """Return the age of the universe, in Gyr, at scale factor `a`, flat Lambda-CDM without radiation.

    This is t(a) = 2 / (3 H0 sqrt(Omega_L)) asinh(sqrt(Omega_L / Omega_m) a^{3/2}).
    """
    omega_l = 1.0 - omega_m
    h0 = 100.0 * h / GYR_KM_S_MPC
    return 2.0 / (3.0 * h0 * np.sqrt(omega_l)) * np.arcsinh(
        np.sqrt(omega_l / omega_m) * np.asarray(a, float) ** 1.5)


def scale_factor(t_gyr, omega_m=OMEGA_M, h=H):
    """Return the scale factor at cosmic time `t_gyr` (Gyr), the inverse of :func:`cosmic_time`."""
    omega_l = 1.0 - omega_m
    h0 = 100.0 * h / GYR_KM_S_MPC
    x = np.sinh(1.5 * h0 * np.sqrt(omega_l) * np.asarray(t_gyr, float))
    return (x / np.sqrt(omega_l / omega_m)) ** (2.0 / 3.0)


C_KM_S = 299792.458
"""Speed of light, in km/s."""


def hubble_e(a, omega_m=OMEGA_M):
    """Return E(a) = H(a) / H0 of a flat Lambda-CDM universe without radiation."""
    a = np.asarray(a, float)
    return np.sqrt(omega_m / a**3 + 1.0 - omega_m)


def growth_factor(a, omega_m=OMEGA_M):
    """Return the linear growth factor D(a) of a flat Lambda-CDM universe without radiation, with D(1) = 1.

    This is the closed form D(a) proportional to a 2F1(1/3, 1; 11/6; -a^3 Omega_L / Omega_m) of the growing mode
    (equivalent to Heath 1977, Eq. 13).
    """
    def g(x):
        return x * hyp2f1(1.0 / 3.0, 1.0, 11.0 / 6.0, -(x**3) * (1.0 - omega_m) / omega_m)

    return g(np.asarray(a, float)) / g(1.0)


def comoving_distance(z, omega_m=OMEGA_M):
    """Return the comoving distance to redshift `z`, in Mpc/h, of a flat Lambda-CDM universe without radiation.

    This is (c / H0) times the integral from 0 to z of dz' / E(z'); GADGET-4 places its light-cone shells with the
    same relation (``Driftfac.get_comoving_distance``).
    """
    z = np.atleast_1d(np.asarray(z, float))
    zz = np.linspace(0.0, max(float(z.max()), 1e-6), 40001)
    f = 1.0 / hubble_e(1.0 / (1.0 + zz), omega_m)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(zz))])
    return C_KM_S / 100.0 * np.interp(z, zz, cum)


def redshift_at_distance(chi, omega_m=OMEGA_M, z_max=20.0):
    """Return the redshift at comoving distance `chi` (Mpc/h), the inverse of :func:`comoving_distance`."""
    zz = np.linspace(0.0, z_max, 40001)
    return np.interp(np.asarray(chi, float), comoving_distance(zz, omega_m), zz)


def delta_vir(a, omega_m=OMEGA_M):
    """Return the virial overdensity over the critical density, Bryan & Norman (1998), as Rockstar's ``vir``.

    Delta_c = 18 pi^2 + 82 x - 39 x^2 with x = Omega_m(a) - 1, flat cosmology.
    """
    x = omega_m / (omega_m + (1.0 - omega_m) * np.asarray(a, float) ** 3) - 1.0
    return 18.0 * np.pi**2 + 82.0 * x - 39.0 * x**2


def radius(m, mdef, a, omega_m=OMEGA_M):
    """Return the comoving radius R_Delta, in Mpc/h, of haloes of mass `m` (Msun/h) at scale factor `a`.

    200m is 200 times the mean matter density, 200c and 500c 200 and 500 times the critical density, and vir
    :func:`delta_vir` times the critical density; in comoving units the mean matter density is constant and the
    critical density is RHO_CRIT (Omega_m + Omega_Lambda a^3).
    """
    rho_c = RHO_CRIT * (omega_m + (1.0 - omega_m) * np.asarray(a, float) ** 3)
    if mdef == "200m":
        rho = 200.0 * rho_m(omega_m)
    elif mdef in ("200c", "500c"):
        rho = float(mdef[:3]) * rho_c
    elif mdef == "vir":
        rho = delta_vir(a, omega_m) * rho_c
    else:
        raise ValueError(f"unknown mass definition {mdef!r}: one of vir, 200m, 200c, 500c")
    return (3.0 * np.asarray(m, float) / (4.0 * np.pi * rho)) ** (1.0 / 3.0)
