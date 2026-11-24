"""Shared fixtures: a small suite of 100 Mpc/h test runs on a laptop site under a temporary PDN_DATA.

Every test runs as on a laptop: the ``PDN_*`` variables of the caller (a job on Kraken exports all of them) are
removed, except ``PDN_CODES`` (where the external codes are), ``PDN_CONDA`` and ``PDN_ENV`` (the conda env a
GADGET-4 build activates) and ``PDN_PAPER_REPO``, and ``PDN_SITE`` is laptop.
"""

import os
import sys
from pathlib import Path

import numpy as np
import pytest

from prod_dmo_nbody.codes import Codes
from prod_dmo_nbody.io.atomic import write_text
from prod_dmo_nbody.linear import LinearPower, sigma_r
from prod_dmo_nbody.site import resolve
from prod_dmo_nbody.stages.context import Context
from prod_dmo_nbody.suite import spec

FAKES = Path(__file__).resolve().parent / "fakes"
RUN = "c00_L0100_N0016"


def fake_solver(cosmo):
    """A smooth P_lin normalised to the frozen sigma_8, in place of CAMB."""
    k = np.logspace(-5, np.log10(400.0), 2000)
    pk = k / (1.0 + (k / 0.02) ** 2.6)
    pk *= (cosmo["sigma8"] / sigma_r(k, pk, 8.0)[0]) ** 2
    return LinearPower(k, pk, float(sigma_r(k, pk, 8.0)[0]), "fake")


KEEP = ("PDN_CODES", "PDN_CONDA", "PDN_ENV", "PDN_PAPER_REPO")


@pytest.fixture(autouse=True)
def analysis_in_process(monkeypatch):
    """The stages analyse an output in their own process unless a test asks for ranks (production: 16)."""
    from prod_dmo_nbody.stages import nbody

    monkeypatch.setattr(nbody, "ANALYSIS_RANKS_ONE_NODE", 1)


@pytest.fixture(autouse=True)
def laptop_site(monkeypatch):
    """Remove the caller's PDN_* variables but KEEP, and run as the laptop site."""
    for k in list(os.environ):
        if k.startswith("PDN_") and k not in KEEP:
            monkeypatch.delenv(k)
    monkeypatch.setenv("PDN_SITE", "laptop")


@pytest.fixture
def tiny(tmp_path):
    """Return a namespace with the test suite file, the site, a context factory and the fake codes."""

    class Tiny:
        suite_path = tmp_path / "tests.yaml"
        env = {"HOME": str(tmp_path), "USER": "u", "PDN_SITE": "laptop", "PDN_DATA": str(tmp_path / "data"),
               "PDN_CORES_PER_NODE": "4", "PDN_MEM_PER_NODE_GB": "8", "PDN_CODES": str(tmp_path / "codes")}
        site = resolve(env=env)
        ctrees = FAKES / "ctrees"
        codes = Codes(gadget=(sys.executable, str(FAKES / "fake_gadget.py")),
                      rockstar=(sys.executable, str(FAKES / "fake_rockstar.py")))

        @classmethod
        def ctx(cls, run=RUN):
            return Context.load(run, site=cls.site, suite_path=cls.suite_path)

    write_text(Tiny.suite_path, spec.dumps(spec.test_suite(spec.load(), every=33)))
    return Tiny
