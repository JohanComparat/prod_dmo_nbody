"""The setup stage: the linear power spectrum of the cosmology, the configuration of the run and its executables.

1. P_lin at z = 0 from CAMB (:func:`prod_dmo_nbody.linear.camb_power`), shared by the runs of a cosmology:
   ``$PDN_DATA/linear/<cosmology>/ngenic_pk.txt`` (the N-GenIC table) and ``plin.json`` (k, P, sigma_8 and the
   CAMB version).
   Setup refuses a cosmology whose CAMB sigma_8 departs from the frozen one
   (:func:`~prod_dmo_nbody.linear.check_sigma8`).
2. The files of :func:`prod_dmo_nbody.config.run.files`, in ``config/``.
3. For a PKDGRAV3 run, its linear input (:func:`pkdgrav_inputs`): a check that the CLASS table of its neutrino
   mass exists (the suite, D34), or the transfer function of the ``tf`` route of the test suites.
4. With ``build``, the GADGET-4 executable of the run's Config.sh (:func:`prod_dmo_nbody.build.build_gadget`), or
   a check that PKDGRAV3 is built, and a check that Rockstar is built.

A stage recorded ``done`` is skipped unless ``force`` is given.
"""

import json
import time

import numpy as np

from prod_dmo_nbody import build as build_mod
from prod_dmo_nbody import linear
from prod_dmo_nbody.config import pkdgrav as pkd_config
from prod_dmo_nbody.config import run as run_config
from prod_dmo_nbody.io.atomic import write_json, write_text

STAGE = "setup"


def linear_tables(ctx, solver=linear.camb_power):
    """Write the linear tables of the run's cosmology unless they exist for the same cosmology; return their sigma_8."""
    d = ctx.layout.linear
    meta = d / "plin.json"
    if meta.exists() and (d / "ngenic_pk.txt").exists():
        old = json.loads(meta.read_text())
        if old["cosmology"] == ctx.cosmo:
            return old["sigma8"]
    lin = solver(ctx.cosmo)
    linear.check_sigma8(lin, ctx.cosmo)
    write_text(d / "ngenic_pk.txt", linear.ngenic_table(lin.k, lin.pk))
    write_json(meta, {"cosmology": ctx.cosmo, "sigma8": lin.sigma8, "camb_version": lin.camb_version, "z": 0.0,
                      "units": {"k": "h/Mpc", "pk": "(Mpc/h)^3"}, "k": np.asarray(lin.k).tolist(),
                      "pk": np.asarray(lin.pk).tolist()})
    return lin.sigma8


def pkdgrav_inputs(ctx):
    """Write or find the linear input of a PKDGRAV3 run and return its path.

    On the ``class`` route (:func:`prod_dmo_nbody.config.pkdgrav.route`, every run of the suite, Σmν = 0 included)
    it is the CLASS table of the neutrino mass, made outside this package, which must exist; on the ``tf`` route of
    the test suites the transfer function of the cosmology's CAMB power spectrum (``pkdgrav_tf.txt``, from
    ``plin.json``).
    Raise FileNotFoundError naming the table if it is missing.
    """
    m_nu = float(ctx.run.get("m_nu_eV", 0.0))
    if pkd_config.route(ctx.suite, ctx.run) == "class":
        table = pkd_config.class_table_path(ctx.layout.linear, m_nu)
        if not table.exists():
            raise FileNotFoundError(f"{table} is missing: the CLASS table of the linear species at {m_nu} eV "
                                    "(CONCEPT's class utility, as in Part C7 of the feasibility study) is not made by "
                                    "this package")
        return table
    k, pk = read_plin(ctx)
    path = ctx.layout.linear / "pkdgrav_tf.txt"
    write_text(path, pkd_config.tf_table(k, pk, ctx.cosmo["n_s"]))
    return path


def read_plin(ctx):
    """Return (k, P_lin) at z = 0 of the run's cosmology, in h/Mpc and (Mpc/h)^3."""
    d = json.loads((ctx.layout.linear / "plin.json").read_text())
    return np.asarray(d["k"]), np.asarray(d["pk"])


def run(ctx, build=True, force=False, solver=linear.camb_power):
    """Run the setup stage of a run; return its ledger record."""
    if not force and ctx.ledger.state(ctx.id, STAGE) == "done":
        return ctx.ledger.get(ctx.id, STAGE)
    ctx.ledger.start(ctx.id, STAGE)
    t0 = time.time()
    try:
        sigma8 = linear_tables(ctx, solver)
        texts = run_config.files(ctx.suite, ctx.id, ctx.site, ctx.suite_sha256)
        for name, text in texts.items():
            write_text(ctx.layout.config / name, text)
        info = {"sigma8_camb": sigma8}
        ic_file = run_config.twin_ics(ctx.site, ctx.suite, ctx.run)
        if ic_file is not None:
            first = ic_file.with_name(ic_file.name + ".0.hdf5")
            if not first.exists():
                raise FileNotFoundError(f"{first} is missing: run {ctx.id} starts from output 0 of "
                                        f"{ctx.run['ics_from']}, which keeps it; run that one first")
            info["ics_from"] = ctx.run["ics_from"]
        if ctx.run["code"] == "pkdgrav3":
            info["linear_input"] = str(pkdgrav_inputs(ctx))
        else:
            info["config_hash"] = json.loads(texts["run.json"])["config_hash"]
        if build:
            codes = ctx.site.require("PDN_CODES")
            if ctx.run["code"] == "pkdgrav3":
                info["pkdgrav3"] = str(build_mod.require(build_mod.pkdgrav_exe(codes), "pkdgrav3/build.sh"))
            else:
                info["gadget"] = str(build_mod.build_gadget(codes, texts["Config.sh"]))
            info["rockstar"] = str(build_mod.require(build_mod.rockstar_exe(codes), "rockstar/build.sh"))
    except Exception as err:
        ctx.ledger.finish(ctx.id, STAGE, "failed", error=f"{type(err).__name__}: {err}")
        raise
    return ctx.ledger.finish(ctx.id, STAGE, "done", wall_s=time.time() - t0, **info)
