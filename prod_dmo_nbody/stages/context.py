"""The context of one run: its suite entry, cosmology, geometry, site, directories, resources and ledger."""

from dataclasses import dataclass
from pathlib import Path

from prod_dmo_nbody import __version__, provenance
from prod_dmo_nbody import site as site_mod
from prod_dmo_nbody.config import pkdgrav
from prod_dmo_nbody.config import run as run_config
from prod_dmo_nbody.ledger import Ledger
from prod_dmo_nbody.suite import spec


@dataclass
class Context:
    """Everything a stage needs to know about one run."""

    suite: dict
    suite_path: Path
    suite_sha256: str
    run: dict
    cosmo: dict
    geom: dict
    site: site_mod.Site
    layout: run_config.Layout
    resources: run_config.Resources
    ledger: Ledger

    @classmethod
    def load(cls, run_id, site=None, suite_path=spec.DEFAULT_PATH, resources=True):
        """Return the context of `run_id` in the suite at `suite_path` on `site` (the resolved site by default).

        Without `resources`, the cores and memory of the run are not worked out and ``resources`` is None: a
        command that reads what a finished run kept does not need the nodes its N-body code needs.
        """
        site = site or site_mod.resolve()
        suite = spec.load(suite_path)
        run = spec.run(suite, run_id)
        cosmo = next(c for c in suite["cosmologies"] if c["id"] == run["cosmology"])
        geom = next(g for g in suite["geometries"] if g["name"] == run["geometry"])
        planned = None
        if resources:
            planned = (pkdgrav.resources if run["code"] == "pkdgrav3" else run_config.resources)(site, run, geom)
        return cls(suite=suite, suite_path=Path(suite_path), suite_sha256=spec.sha256(suite_path), run=run,
                   cosmo=cosmo, geom=geom, site=site, layout=run_config.layout(site, run),
                   resources=planned,
                   ledger=Ledger(site.require("PDN_DATA") / "ledger"))

    @property
    def id(self):
        """The run identifier."""
        return self.run["id"]

    @property
    def box(self):
        """Box side, in Mpc/h."""
        return float(self.geom["box"])

    @property
    def n(self):
        """Particles per dimension."""
        return int(self.geom["N"])

    @property
    def particle_mass(self):
        """Particle mass, in Msun/h: the suite's, or for a PKDGRAV3 run that of Ω_cb (D33)."""
        if self.run.get("code") == "pkdgrav3":
            return pkdgrav.particle_mass(self.run, self.cosmo)
        return float(self.run["particle_mass"])

    @property
    def n_outputs(self):
        """Number of outputs, the initial conditions (output 0) included."""
        return len(self.suite["outputs"]["a"])

    @property
    def keep_catalogues(self):
        """True if the run keeps its Rockstar catalogues."""
        return self.run["catalogues"] == "full"

    def code_version(self):
        """Return the version string written into the products: package version and git hash."""
        return f"prod_dmo_nbody {__version__} ({provenance.git_hash()})"
