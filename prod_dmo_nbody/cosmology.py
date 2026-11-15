"""Background quantities of the flat Lambda-CDM runs: densities, particle mass, cosmic time.

The runs are flat, with massless neutrinos and w = -1, and GADGET-4 integrates them without radiation;
the cosmic time here follows the same convention, so that output times computed here are the times the
code reaches.  The fiducial cosmology is the Planck 2015 cosmology of Uchuu.
"""

import numpy as np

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

