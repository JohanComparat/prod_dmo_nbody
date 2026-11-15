"""The ten box geometries of the suite: five absolute boxes at Planck and five ratio boxes run at every cosmology.

The geometries are frozen from the feasibility study (``results/65_suite_tables.json``, through
``tools/import_feasibility.py``): box side, particles per dimension, softening, PMGRID, Kraken nodes and
the mass windows each serves.
An absolute box resolves its smallest analysed mass with 500 particles at Planck, a ratio box with 20.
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
    nodes: int

    def particle_mass(self, omega_m=cosmology.OMEGA_M):
        """Return the particle mass in Msun/h at `omega_m`."""
        return cosmology.particle_mass(self.box, self.n, omega_m)

    def mass_min(self, omega_m=cosmology.OMEGA_M):
        """Return the smallest analysed halo mass in Msun/h: `min_particles` particles at `omega_m`."""
        return self.min_particles * self.particle_mass(omega_m)

    def memory_bytes(self):
        """Return the planned GADGET-4 memory of a run, in bytes."""
        return BYTES_PER_PARTICLE * self.n**3


def geometries():
    """Return the ten geometries, absolute first, each set in increasing box side."""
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
