"""The output times of every run: the start at z = 49 and 131 outputs from z = 5 to 0, at most 100 Myr apart.

The times are computed once, at the Planck cosmology, and shared by every run, so that a ratio box and its
Planck twin are compared at the same scale factor.
Ported from ``wp1feas/runs.py`` of the feasibility study.
"""

import numpy as np

from prod_dmo_nbody import cosmology

A_BEGIN = 1.0 / 50.0
"""Starting scale factor (z = 49)."""

KEEP_Z = (0.0, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0)
"""Redshifts reached exactly; 0.25 stands for the Uchuu-UM time, a = 0.80122."""

A_UCHUU = 0.80122
"""Scale factor of the Uchuu-UM snapshot (z = 0.248)."""

DT_OUTPUT_MYR = 100.0
"""Largest cosmic-time spacing of two outputs below z = 5, in Myr."""

MAX_SIZE_TIMESTEP_EARLY = 0.025
"""GADGET-4 MaxSizeTimestep (in ln a) above z = 5, where no output is written."""


def output_times(dt_myr=DT_OUTPUT_MYR, z_max=5.0):
    """Return the scale factors of the outputs, the starting time first.

    The outputs are uniform in cosmic time between consecutive redshifts of :data:`KEEP_Z`, with the fewest
    steps of at most `dt_myr`: no gap exceeds `dt_myr` and none is shorter than half of it, so that the
    smallest spacing in ln a stays above GADGET-4's MaxSizeTimestep (see :func:`max_timestep`).
    """
    special = sorted({A_UCHUU if z == 0.25 else 1.0 / (1.0 + z) for z in KEEP_Z if z <= z_max}
                     | {1.0 / (1.0 + z_max), 1.0})
    t = cosmology.cosmic_time(np.array(special))
    pts = [t[0]]
    for t0, t1 in zip(t[:-1], t[1:], strict=False):
        n = int(np.ceil((t1 - t0) * 1e3 / dt_myr - 1e-9))
        pts.extend(np.linspace(t0, t1, n + 1)[1:])
    a = np.round(cosmology.scale_factor(np.array(pts)), 6)
    for s in special:
        a[np.argmin(abs(a - s))] = round(s, 6)
    return np.concatenate([[A_BEGIN], a])


def max_timestep(a_out):
    """Return GADGET-4's MaxSizeTimestep for an output list: 0.9 of its smallest spacing in ln a, floored to 1e-4.

    GADGET-4 refuses outputs closer together than MaxSizeTimestep; the first entry (the start) is excluded.
    """
    return float(np.floor(0.9 * np.diff(np.log(np.asarray(a_out)[1:])).min() * 1e4) / 1e4)
