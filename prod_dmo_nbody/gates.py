"""Gates: checks that stop a run before more core-hours go to a run gone wrong.

* :func:`disk` (before each part of GADGET-4): the scratch disk holds the snapshots of a part, :data:`SNAPSHOT_BYTES`
  per particle shared over the nodes; a shortfall fails the stage, which the next job retries.
* :func:`growth` (every output after the first): the matter power spectrum of the largest scales grows as linear theory
  from output 0.
  The ratio of the fold-1 shells with k <= :data:`GROWTH_KMAX` (or of the first shell, in a box too small for any)
  to those of output 0, weighted by their modes and divided by (D(a) / D(a_0))^2, departs from 1 by at most
  :data:`GROWTH_TOL` plus the linear variance Delta^2(k, a) at the largest k used, the order of the nonlinear
  growth there.
  The two outputs share one realisation, so the ratio carries no cosmic variance: in the feasibility study's runs
  ``c00_L2896_N0420``, ``c00_L1310_N0882`` and ``c00_L2818_N0800``, the first three shells stay within 0.65 per cent
  of 1 at every output from z = 49 to 0, and the ratio of the gate within 1.2 per cent
  (``tools/calibrate_gates.py``, ``$PDN_DATA/validation/gates_calibration.json``), while GADGET-4 reaching
  ``TimeMax`` too early gave 0.24.
* :func:`hmf` (every output with enough haloes): the mass function at 200m against Tinker et al. (2008), from
  colossus; the median ratio over the bins of at least :data:`HMF_MIN_HALOES` haloes above
  :data:`HMF_MIN_PARTICLES` particles departs from 1 by at most :data:`HMF_TOL`, when there are
  :data:`HMF_MIN_BINS` such bins at z <= :data:`HMF_ZMAX`.
  In the feasibility runs the medians lie between 0.902 and 1.078 where the gate applies; a single bin of 117
  haloes at z = 3.24 gave 1.554, hence the conditions.

A failed :func:`growth` or :func:`hmf` is a physics failure: the nbody stage records the output and itself
``failed-gate``, which a resubmission does not clear.
"""

import shutil
from dataclasses import asdict, dataclass

import numpy as np

from prod_dmo_nbody import cosmology

SNAPSHOT_BYTES = 32
"""Bytes of one particle in a snapshot: positions and velocities in 4-byte floats (GADGET-4's ``FILE_MY_IO_FLOAT``
without ``OUTPUT_IN_DOUBLEPRECISION``) and an 8-byte ID (``IDS_64BIT``)."""
GROWTH_KMAX = 0.03
"""Largest k (h/Mpc) of the shells of the growth gate."""
GROWTH_TOL = 0.02
HMF_MIN_HALOES, HMF_MIN_PARTICLES, HMF_MIN_BINS = 100, 100, 3
HMF_ZMAX = 2.0
HMF_TOL = 0.30


@dataclass(frozen=True)
class Verdict:
    """The result of one gate: passed (True, False, or None where it does not apply), its value and its limit."""

    gate: str
    passed: bool
    value: float = None
    limit: float = None
    detail: str = ""

    def as_dict(self):
        """Return the verdict for the ledger."""
        return asdict(self)


def disk(ctx, chunk, free=None):
    """Return the verdict on the scratch disk: room for `chunk` snapshots, shared over the run's nodes."""
    need = chunk * ctx.n**3 * SNAPSHOT_BYTES / ctx.resources.nodes
    ctx.layout.scratch.mkdir(parents=True, exist_ok=True)
    have = shutil.disk_usage(ctx.layout.scratch).free if free is None else free
    per = need / chunk / 1e9
    return Verdict("disk", have >= need, float(have), float(need),
                   f"{have / 1e9:.1f} GB free in {ctx.layout.scratch} for {chunk} snapshots of {per:.2f} GB per node")


def _fold1(group):
    d = {k: v.data for k, v in group.data.items()}
    keep = (d["fold"] == 1) & (d["n_modes"] > 0)
    order = np.argsort(d["k"][keep])
    return d["k"][keep][order], d["pk"][keep][order], d["n_modes"][keep][order]


def cb_growth_exponent(f_nu):
    """Return p such that the cb density grows as D^p on scales below the free-streaming length.

    `f_nu` is Omega_nu / Omega_m (0 without massive neutrinos, where p = 1); p = (sqrt(1 + 24 (1 - f_nu)) - 1) / 4
    (Bond, Efstathiou & Silk 1980, Eq. 9).
    """
    return (np.sqrt(1.0 + 24.0 * (1.0 - float(f_nu))) - 1.0) / 4.0


def growth(mm, mm0, a, a0, omega_m, plin, f_nu=0.0):
    """Return the verdict of the growth gate from the ``spectra/mm`` groups of an output and of output 0.

    `plin` is (k, P_lin) at z = 0 (h/Mpc, (Mpc/h)^3), for Delta^2 at the largest k used.
    `f_nu` is Omega_nu / Omega_m: the particles of a run with massive neutrinos are the cb field, whose power
    grows as (D/D0)^(2p) (:func:`cb_growth_exponent`) at the k of the gate, above the free-streaming scale.
    """
    k, pk, n = _fold1(mm)
    k0, pk0, _ = _fold1(mm0)
    if len(k) != len(k0) or not np.allclose(k, k0, rtol=1e-6):
        return Verdict("growth", False, detail="the shells of the output differ from those of output 0")
    use = k <= GROWTH_KMAX
    if not use.any():
        use = np.arange(len(k)) == 0
    d_ratio = cosmology.growth_factor(a, omega_m) / cosmology.growth_factor(a0, omega_m)
    g2 = d_ratio ** (2.0 * cb_growth_exponent(f_nu))
    ratio = float(np.sum(n[use] * pk[use] / pk0[use]) / np.sum(n[use]) / g2)
    kmax = float(k[use].max())
    d2 = kmax**3 * float(np.exp(np.interp(np.log(kmax), np.log(plin[0]), np.log(plin[1])))) * \
        float(cosmology.growth_factor(a, omega_m)) ** 2 / (2.0 * np.pi**2)
    tol = GROWTH_TOL + d2
    return Verdict("growth", abs(ratio - 1.0) <= tol, ratio, tol,
                   f"{int(use.sum())} shells to k = {kmax:.4g} h/Mpc, against (D/D0)^2 = {g2:.4g}")


def tinker08(m, z, cosmo):
    """Return dn/dln M of Tinker et al. (2008) at 200m, in (Mpc/h)^-3, for masses `m` (Msun/h), from colossus."""
    from colossus.cosmology import cosmology as cc
    from colossus.lss import mass_function

    cc.setCosmology(f"pdn_{cosmo['id']}", params={
        "flat": True, "H0": 100.0 * cosmo["h"], "Om0": cosmo["omega_m"], "Ob0": cosmo["omega_b"],
        "sigma8": cosmo["sigma8"], "ns": cosmo["n_s"], "relspecies": False}, persistence="")
    return mass_function.massFunction(np.asarray(m, float), z, mdef="200m", model="tinker08", q_out="dndlnM")


def hmf(group, a, cosmo, theory=tinker08):
    """Return the verdict of the mass-function gate from the ``hmf/200m`` group of an output."""
    d = {k: v.data for k, v in group.data.items()}
    z = 1.0 / a - 1.0
    pm = float(group.attrs["particle_mass"])
    ok = (d["counts"] >= HMF_MIN_HALOES) & (d["mean_mass"] >= HMF_MIN_PARTICLES * pm)
    if z > HMF_ZMAX or ok.sum() < HMF_MIN_BINS:
        return Verdict("hmf", None, detail=f"{int(ok.sum())} bins of {HMF_MIN_HALOES} haloes above "
                                            f"{HMF_MIN_PARTICLES} particles at z = {z:.3g}: not applied")
    ratio = float(np.median(d["dndlnm"][ok] / theory(d["mean_mass"][ok], z, cosmo)))
    return Verdict("hmf", abs(ratio - 1.0) <= HMF_TOL, ratio, HMF_TOL,
                   f"median of {int(ok.sum())} bins against Tinker08 at 200m, z = {z:.3g}")


def physics(groups, groups0, a, a0, cosmo, plin, f_nu=0.0, hmf_cosmo=None):
    """Return the verdicts of the physics gates of an output from its groups and those of output 0.

    `f_nu` is Omega_nu / Omega_m of the run (:func:`growth`); `hmf_cosmo` is the cosmology of the mass-function
    gate (that of the cb field with massive neutrinos), `cosmo` by default.
    """
    by, by0 = {g.path: g for g in groups}, {g.path: g for g in groups0}
    out = [growth(by["spectra/mm"], by0["spectra/mm"], a, a0, cosmo["omega_m"], plin, f_nu)]
    if "hmf/200m" in by:
        out.append(hmf(by["hmf/200m"], a, cosmo if hmf_cosmo is None else hmf_cosmo))
    return out
