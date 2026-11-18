"""The 17 box geometries of the suite: eight reference boxes at Planck and nine ratio boxes run at every cosmology.

The geometries are frozen from the feasibility study (``results/73_suite_amended_tables.json``, through
``tools/import_feasibility.py``): box side, particles per dimension, softening, PMGRID, Kraken nodes and
the 0.5-dex windows of M200m each serves, for dn/dM, b and c.
The boxes are sized so that the statistical error of one cosmology, the reference and the ratio added in
quadrature, stays within the tolerance of the halo layer in every window (feasibility ``docs/24_suite_errors.md``).
A reference box resolves the lower edge of a window with 500 particles for dn/dM, 200 for b and 2 000 for c;
a ratio box with 20, 20 and 2 000.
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


def geometries():
    """Return the 17 geometries, reference first, each set in increasing box side."""
    return [Geometry(name=g["geometry"], set=g["set"], box=g["box"], n=g["N"], eps=g["eps"], pmgrid=g["pmgrid"],
                     min_particles=g["min_particles"], masses=tuple(g["masses"]), nodes=g["nodes"])
            for g in feasibility()["geometries"]]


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
