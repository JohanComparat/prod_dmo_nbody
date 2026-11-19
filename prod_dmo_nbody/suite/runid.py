"""Run identifiers: ``<cosmology>_L<LLLL>_N<NNNN>[_pkd<MMM>|_twin000]``.

``c00_L0262_N1764`` is a GADGET-4 run of cosmology c00 in the 262 Mpc/h box with 1764^3 particles;
``c00_L0262_N1764_pkd006`` is its PKDGRAV3 rerun with a total neutrino mass of 0.06 eV (MMM in units of
0.01 eV);
``c00_L0262_N1764_twin000`` is the GADGET-4 twin of ``c00_L0262_N1764_pkd000``, started from the initial
conditions of that run (its output 0), so that the two share their phases (D36).
"""

import re
from dataclasses import dataclass

_RE = re.compile(r"^(c\d{2})_(L\d{4}_N\d{4})(?:_pkd(\d{3})|(_twin000))?$")


@dataclass(frozen=True)
class RunId:
    """The parts of a run identifier."""

    cosmology: str
    geometry: str
    code: str
    m_nu_eV: float
    twin: bool = False

    def __str__(self):
        base = f"{self.cosmology}_{self.geometry}"
        if self.twin:
            return f"{base}_twin000"
        return base if self.code == "gadget4" else f"{base}_pkd{round(self.m_nu_eV * 100):03d}"

    @property
    def ics_from(self):
        """The run whose output 0 a twin starts from (``_pkd000`` of the same geometry), or None."""
        return f"{self.cosmology}_{self.geometry}_pkd000" if self.twin else None


def make(cosmology, geometry, code="gadget4", m_nu_eV=0.0, twin=False):
    """Return the identifier string of a run; `twin` names the GADGET-4 twin of the ``_pkd000`` run."""
    if twin and code != "gadget4":
        raise ValueError("a twin is a GADGET-4 run started from the initial conditions of a PKDGRAV3 run")
    if code not in ("gadget4", "pkdgrav3"):
        raise ValueError(f"unknown N-body code {code!r}: use 'gadget4' or 'pkdgrav3'")
    if code == "gadget4" and m_nu_eV != 0.0:
        raise ValueError("GADGET-4 runs are massless-neutrino runs; use code='pkdgrav3' for m_nu_eV > 0")
    rid = str(RunId(cosmology, geometry, code, m_nu_eV, bool(twin)))
    parse(rid)
    return rid


def parse(run_id):
    """Return the :class:`RunId` of an identifier string; raise ValueError if it is malformed."""
    m = _RE.match(run_id)
    if not m:
        raise ValueError(f"malformed run id {run_id!r}: expected c<NN>_L<LLLL>_N<NNNN>[_pkd<MMM>|_twin000]")
    cosmo, geom, mnu, twin = m.groups()
    if twin:
        return RunId(cosmo, geom, "gadget4", 0.0, True)
    if mnu is None:
        return RunId(cosmo, geom, "gadget4", 0.0)
    return RunId(cosmo, geom, "pkdgrav3", int(mnu) / 100.0)
