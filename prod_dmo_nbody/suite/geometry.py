"""The box geometries of the suite: eight reference boxes at Planck and ten ratio boxes run at every cosmology.

The geometries are frozen from the feasibility study (``results/73_suite_amended_tables.json``, through
``tools/import_feasibility.py``): box side, particles per dimension, softening, PMGRID, Kraken nodes and
the 0.5-dex windows of M200m each serves, for dn/dM, b and c.
The boxes are sized so that the statistical error of one cosmology, the reference and the ratio added in
quadrature, stays within the tolerance of the halo layer in every window (feasibility ``docs/24_suite_errors.md``).
A reference box resolves the lower edge of a window with 500 particles for dn/dM, 200 for b and 2 000 for c;
a ratio box with 200, 200 and 2 000 (D41), and seven of the nine ratio boxes of D30 are replaced to keep their windows
at that cut (D44); ``L1334_N0315``, whose runs were done, stays beside its replacement.
In a ratio box the particle mass scales with Omega_m of the cosmology, the box and N being the same.
"""

import json
import math
from dataclasses import dataclass
from functools import cache
from importlib import resources

from prod_dmo_nbody import cosmology

SOFTENING_FRACTION = 1.0 / 40.0
"""Plummer-equivalent softening as a fraction of the mean interparticle spacing."""

BYTES_PER_PARTICLE = 250
"""GADGET-4 memory per particle used for planning (230 measured on Kraken, feasibility conc_L0134_N0420)."""


@cache
def feasibility():
    """Return the frozen feasibility numbers (``prod_dmo_nbody/suite/data/feasibility.json``)."""
    return json.loads(resources.files("prod_dmo_nbody.suite").joinpath("data/feasibility.json").read_text())


@dataclass(frozen=True)
class Geometry:
    """One box geometry: side `box` (comoving Mpc/h), `n`^3 particles, softening `eps` (kpc/h)."""

    name: str
    set: str
    box: float
    n: int
    eps: float
    pmgrid: int
    min_particles: int
    masses: tuple
    """The windows served: one entry per quantity, ``{"quantity", "log10M": [first, last centre], "min_particles"}``."""
    nodes: int

    def particle_mass(self, omega_m=cosmology.OMEGA_M):
        """Return the particle mass in Msun/h at `omega_m`."""
        return cosmology.particle_mass(self.box, self.n, omega_m)

    def mass_min(self, omega_m=cosmology.OMEGA_M):
        """Return the smallest analysed halo mass in Msun/h: `min_particles` particles at `omega_m`.

        `min_particles` is the smallest over the quantities the box serves (200 for b in a reference box).
        """
        return self.min_particles * self.particle_mass(omega_m)

    def memory_bytes(self):
        """Return the planned GADGET-4 memory of a run, in bytes."""
        return BYTES_PER_PARTICLE * self.n**3


RATIO_CUT = 200
"""Particles at the lower edge of a window of b or dn/dM in a ratio box (D41, ``docs/validation/r1_cut.md``)."""
D44 = {"L0369_N1701": (171.0, 1701), "L0492_N1568": (228.0, 1568), "L0644_N1372": (298.0, 1372),
       "L0842_N1225": (390.0, 1225), "L1334_N0315": (1334.0, 686), "L2034_N0405": (2034.0, 875),
       "L3103_N0512": (3103.0, 1120)}
"""Ratio geometries of D30 replaced by D44 (box in Mpc/h, N), so that their windows hold 200 particles at the lower edge
as they held 20 (``docs/validation/ratio_variants.md``): the galaxy boxes keep N in a side 10^(1/3) times smaller,
rounded down to a whole Mpc/h; the cluster boxes keep their side with 10^(1/3) times N, rounded up to a 7-smooth
number."""
D44_KEPT = ("L1334_N0315",)
"""Replaced geometries that stay in the suite beside their replacement: their runs were done before D44 (D38)."""
NODE_BYTES = 672e9
"""Memory of a Kraken CPU node, for the nodes of a new geometry."""
COST_LAW = (-3.59, -0.092)
"""Core-hours per particle of a GADGET-4 run on Kraken, 10^a m_p^b with m_p in Msun/h (feasibility
``docs/24_suite_errors.md``; it gives the frozen predictions of the ratio runs to 1 per cent)."""


def law_core_hours(box, n, omega_m=cosmology.OMEGA_M):
    """Return the predicted core-hours of a GADGET-4 run of `n`^3 particles in a box of `box` Mpc/h at `omega_m`."""
    return n**3 * 10 ** COST_LAW[0] * cosmology.particle_mass(box, n, omega_m) ** COST_LAW[1]


def _d30():
    return [Geometry(name=g["geometry"], set=g["set"], box=g["box"], n=g["N"], eps=g["eps"], pmgrid=g["pmgrid"],
                     min_particles=g["min_particles"], masses=tuple(g["masses"]), nodes=g["nodes"])
            for g in feasibility()["geometries"]]


def _ratio_cut(masses):
    return tuple(dict(w, min_particles=RATIO_CUT) if w["quantity"] in ("b", "dn/dM") else w for w in masses)


def geometries(d30=False):
    """Return the geometries, reference first, each set in increasing box side.

    With `d30`, the 17 geometries of D30 as imported from the feasibility study; otherwise those of D44: the ratio
    boxes of :data:`D44` replaced, those of :data:`D44_KEPT` kept beside their replacement, and every ratio box serving
    b and dn/dM from :data:`RATIO_CUT` particles.
    """
    old = _d30()
    if d30:
        return old
    out = [g for g in old if g.set == "reference"]
    ratio = []
    for g in old:
        if g.set != "ratio":
            continue
        masses = _ratio_cut(g.masses)
        if g.name in D44:
            box, n = D44[g.name]
            nodes = g.nodes if n == g.n else max(1, math.ceil(BYTES_PER_PARTICLE * n**3 / NODE_BYTES))
            ratio.append(Geometry(name=f"L{round(box):04d}_N{n:04d}", set="ratio", box=box, n=n,
                                  eps=1000.0 * box / n * SOFTENING_FRACTION, pmgrid=2 * n, min_particles=RATIO_CUT,
                                  masses=masses, nodes=nodes))
            if g.name not in D44_KEPT:
                continue
        low = min(w["min_particles"] for w in masses) if masses else g.min_particles
        ratio.append(Geometry(**{**g.__dict__, "masses": masses, "min_particles": low}))
    return out + sorted(ratio, key=lambda g: (g.box, g.n))


def smooth7(n):
    """Return the smallest integer >= `n` whose prime factors are all 2, 3, 5 or 7 (an FFT-friendly size)."""
    m = math.ceil(n - 1e-9)
    while True:
        k = m
        for p in (2, 3, 5, 7):
            while k % p == 0:
                k //= p
        if k == 1:
            return m
        m += 1
