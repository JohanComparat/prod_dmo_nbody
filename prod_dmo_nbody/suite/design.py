"""The 27 cosmologies of the suite: Planck 2015 and a face-centred central composite design around it.

The design covers the box of ``emu_hmf`` in the five parameters that GADGET-4 and its initial conditions
vary: Omega_m, Omega_b, h, n_s and A_s.
The runs are flat, with w0 = -1, wa = 0 and massless neutrinos.
The 27 points are Planck (c00), the ten axial points (c01-c10, one parameter at a face of the box, the
others at Planck) and the sixteen corners (c11-c26) of the half fraction 2^(5-1) with E = ABCD, which
determine a full quadratic in the five parameters (21 coefficients) with six to spare.
Ported from ``wp1feas/design.py`` of the feasibility study.
"""

import itertools

import numpy as np

from prod_dmo_nbody import cosmology

NAMES = ("omega_m", "omega_b", "h", "n_s", "A_s_1e9")
"""The five varied parameters; A_s_1e9 is 10^9 A_s."""

BOX = {"omega_m": (0.24, 0.40), "omega_b": (0.04, 0.06), "h": (0.60, 0.80), "n_s": (0.92, 1.00),
       "A_s_1e9": (1.7, 2.5)}
"""The box of ``emu_hmf`` in the five parameters (lower and upper face)."""

LN10AS_PLANCK = 3.028135
"""ln(10^10 A_s) that gives sigma_8 = 0.8159 at the Uchuu cosmology (ggah_mod CambPk, feasibility 08_plin_ggah)."""

PLANCK = {"omega_m": cosmology.OMEGA_M, "omega_b": cosmology.OMEGA_B, "h": cosmology.H,
          "n_s": cosmology.N_S, "A_s_1e9": float(np.exp(LN10AS_PLANCK) / 10)}

FIXED = {"w0": -1.0, "wa": 0.0, "m_nu_eV": 0.0, "omega_k": 0.0}
"""Parameters held fixed in every GADGET-4 cosmology."""


def design():
    """Return the 27 cosmologies, in order: c00 Planck, c01-c10 axial, c11-c26 corners.

    Each entry holds ``id``, ``stage`` (fiducial, axial, corners), ``role``, the five parameters of
    :data:`NAMES`, ``ln10A_s`` and the fixed parameters of :data:`FIXED`.
    """
    pts = [{"id": "c00", "stage": "fiducial", "role": "Planck 2015 (Uchuu): the absolute level and the "
                                                       "reference of every ratio", **PLANCK}]
    for name in NAMES:
        for side, edge in (("lower", 0), ("upper", 1)):
            p = dict(PLANCK)
            p[name] = BOX[name][edge]
            pts.append({"id": f"c{len(pts):02d}", "stage": "axial",
                        "role": f"{name} at the {side} face of the box, the others at Planck", **p})
    for signs in itertools.product((-1, 1), repeat=4):
        s = list(signs) + [int(np.prod(signs))]  # E = ABCD
        p = {name: BOX[name][(si + 1) // 2] for name, si in zip(NAMES, s, strict=True)}
        label = ", ".join(f"{n}{'+' if si > 0 else '-'}" for n, si in zip(NAMES, s, strict=True))
        pts.append({"id": f"c{len(pts):02d}", "stage": "corners",
                    "role": f"corner ({label}) of the half fraction 2^(5-1)", **p})
    for p in pts:
        p["ln10A_s"] = float(np.log(10 * p["A_s_1e9"]))
        p.update(FIXED)
    return pts
