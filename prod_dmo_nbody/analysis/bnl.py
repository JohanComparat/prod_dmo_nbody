"""The beyond-linear halo bias of Mead & Verde (2021, MNRAS 504, 4219), eq. 23-24, of one output.

    1 + beta_ij(k) = (P_hh,ij(k) - delta_ij V / N_i) / (b_i b_j P_lin(k))

for the distinct haloes in bins of peak height nu = delta_c / sigma(M), at each mass definition.
Ported from the feasibility study (``wp1feas/bnl.py``, format 3), with three changes: the final matter modes
come from the unfolded mesh of the output (every shell, not only those stored), the halo fields are painted on
:class:`~prod_dmo_nbody.analysis.mesh.Mesh`, and the results are product groups.

* The bins are fixed (:data:`NU_EDGES`), so that the bins of every output of every run coincide and can be
  merged afterwards with :func:`merge`; a bin without haloes is NaN.
* The haloes are the distinct haloes above :data:`MIN_PARTICLES` particles of the definition's mass.
* sigma(M) is the top-hat rms of P_lin at the output over the Lagrangian radius (3 M / 4 pi rho_m)^(1/3).
* The halo fields are painted on a mesh whose Nyquist frequency is at least 2 :data:`KMAX`, at most the run's N
  and :data:`NG_MAX` (:func:`mesh_size`), and reduced to their modes in complete shells up to half that
  frequency (:class:`SphereModes`), so that k <= k_Ny / 2 as in the paper.
* b is measured at k <= :data:`K_BIAS` three ways: ``b_auto`` = sqrt(sum n (P_ii - V/N) / sum n P_lin_box),
  the paper's, with P_lin_box the box's own initial field grown to the output; ``b_ic`` = P_hL / P_LL, the
  regression of the halo modes on the grown initial modes; ``b_hm`` = P_hm / P_mm, on the final matter modes.
* beta takes ``b_auto``, and P_lin_box below K_BIAS and P_lin above (the paper's choice, its sect. 3.3).
"""

import numpy as np

from prod_dmo_nbody import cosmology, linear, parallel
from prod_dmo_nbody.analysis.mesh import Mesh
from prod_dmo_nbody.io.store import Column, Group

NU_EDGES = np.round(np.arange(0.3, 5.1001, 0.2), 6)
"""Bins of peak height (24); MDR1's spacing is about 0.4."""
MIN_PARTICLES = 50
"""Smallest halo, in particles of the definition's mass (the paper's lower limit, its sect. 3.2)."""
KMAX = 1.5
"""Largest k of the power spectra, in h/Mpc (MDR1 reaches 0.74, its folded variant 1.48)."""
K_BIAS = 0.08
"""Largest k of the measurement of b and of the use of P_lin_box, in h/Mpc."""
NG_MAX = 512
"""Largest mesh of the halo fields (the paper's for MDR1)."""
DELTA_C = 1.686
"""The delta_c of nu."""
R_SIGMA = np.logspace(np.log10(0.5), np.log10(30.0), 64)
"""Radii (Mpc/h) of the top-hat sigma(R) kept with the products, for a rescaling of nu."""
ESTIMATOR = "Mead & Verde (2021) eq. 23-24; b_auto with P_lin_box below k_bias and P_lin above"


def mesh_size(box, n_run, kmax=KMAX):
    """Return the smallest even mesh whose Nyquist frequency pi ng / L is at least 2 kmax, at most n_run and NG_MAX."""
    ng = int(np.ceil(2.0 * kmax * box / np.pi))
    ng += ng % 2
    return min(ng, int(n_run), NG_MAX)


class SphereModes:
    """The rfft modes ``0 < |q|`` with ``rint(|q|) <= nsh`` of an ng^3 mesh: complete shells of width k_f to k_Ny / 2.

    Shell i holds ``rint(|q|) = i + 1``, as :func:`prod_dmo_nbody.analysis.spectra.shells`, so that the shells and their
    mean k coincide with those of any mesh of the same box; a mode with q_z > 0 counts twice.
    """

    def __init__(self, box, ng, kmax=KMAX):
        self.box, self.ng = float(box), int(ng)
        self.kf = 2.0 * np.pi / box
        self.nsh = int(np.floor(min(kmax / self.kf, ng / 4.0) - 0.5))
        q = np.fft.fftfreq(ng, 1.0 / ng)
        qz = np.arange(ng // 2 + 1)
        qq = np.sqrt(q[:, None, None] ** 2 + q[None, :, None] ** 2 + qz[None, None, :] ** 2)
        self.sel = (qq > 0) & (np.rint(qq) <= self.nsh)
        ix, iy, iz = np.nonzero(self.sel)
        qabs = qq[self.sel]
        self.shell = np.rint(qabs).astype(np.int64) - 1
        self.weight = np.where(iz == 0, 1.0, 2.0)
        self.q = np.stack([q[ix], q[iy], qz[iz]], axis=1).astype(np.int64)
        self.n_modes = np.bincount(self.shell, weights=self.weight, minlength=self.nsh)
        self.k = self.kf * np.bincount(self.shell, weights=self.weight * qabs, minlength=self.nsh) / self.n_modes
        self.kabs = self.kf * qabs

    def extract(self, d):
        """Return the modes of the sphere from the rfft modes `d` of a mesh of side ng."""
        return d[self.sel]

    def from_mesh(self, d):
        """Return the modes of the sphere from the rfft modes `d` of a mesh of any side larger than 2 nsh."""
        n = d.shape[0]
        return d[self.q[:, 0] % n, self.q[:, 1] % n, self.q[:, 2]]

    def from_list(self, index, delta):
        """Return the modes of the sphere from a list of modes (integer wavevectors, values); 0 where absent."""
        return lookup(index, delta, self.q)

    def power(self, a, b=None, shells=None):
        """Return Re(a b^*) / V averaged over each shell (the first `shells` only, if given)."""
        b = a if b is None else b
        s = np.bincount(self.shell, weights=self.weight * (a.real * b.real + a.imag * b.imag), minlength=self.nsh)
        n = self.nsh if shells is None else shells
        return (s / self.n_modes / self.box**3)[:n]

    def average(self, f_of_k):
        """Return the mode-weighted average of ``f(|k|)`` over each shell."""
        return np.bincount(self.shell, weights=self.weight * f_of_k(self.kabs), minlength=self.nsh) / self.n_modes


def lookup(index, delta, q):
    """Return the values of the listed modes (integer wavevectors `index`, values `delta`) at the wavevectors `q`.

    A wavevector of `q` absent from the list gets 0; the second value returned is the number found.
    """
    index, q = np.asarray(index, np.int64).reshape(-1, 3), np.asarray(q, np.int64).reshape(-1, 3)
    n = 2 * max(int(np.abs(q).max(initial=0)), int(np.abs(index).max(initial=0))) + 3
    key = lambda v: ((v[:, 0] % n) * n + v[:, 1] % n) * n + v[:, 2]  # noqa: E731
    k_in = key(index)
    order = np.argsort(k_in)
    k_sorted = k_in[order]
    want = key(q)
    j = np.minimum(np.searchsorted(k_sorted, want), max(len(k_sorted) - 1, 0))
    hit = (k_sorted[j] == want) if len(k_sorted) else np.zeros(len(want), bool)
    out = np.zeros(len(q), complex)
    out[hit] = np.asarray(delta)[order[j[hit]]]
    return out, int(hit.sum())


def bias_auto(p_ii, shot, plin_box, n_modes, low):
    """Return b = sqrt(sum n (P_ii - V/N) / sum n P_lin_box) over the shells `low` and its Gaussian error."""
    num = (n_modes[low] * (p_ii[low] - shot)).sum()
    den = (n_modes[low] * plin_box[low]).sum()
    if num <= 0 or den <= 0:
        return np.nan, np.nan
    b2 = num / den
    var = (n_modes[low] * 2.0 * p_ii[low] ** 2).sum() / den**2
    return float(np.sqrt(b2)), float(0.5 * np.sqrt(var / b2))


def bias_cross(h, x, w, mask):
    """Return ``b = sum w Re(h x^*) / sum w |x|^2`` over the modes `mask`, and the error of that regression."""
    hx = h[mask].real * x[mask].real + h[mask].imag * x[mask].imag
    den = (w[mask] * np.abs(x[mask]) ** 2).sum()
    if den <= 0:
        return np.nan, np.nan
    b = (w[mask] * hx).sum() / den
    r2 = np.abs(h[mask] - b * x[mask]) ** 2
    return float(b), float(np.sqrt((w[mask] ** 2 * np.abs(x[mask]) ** 2 * r2 / 2.0).sum()) / den)


def beta_of(p_hh, shot, b, plin_den, n_modes):
    """Return beta_ij(k) and its Gaussian error, (P_ii P_jj + P_ij^2) / n per shell with b held fixed."""
    nb = len(b)
    p2 = p_hh - np.nan_to_num(shot)[:, None, None] * np.eye(nb)[:, :, None]
    den = b[:, None, None] * b[None, :, None] * plin_den[None, None, :]
    diag = np.einsum("iik->ik", p_hh)
    var = (diag[:, None, :] * diag[None, :, :] + p_hh**2) / n_modes[None, None, :]
    return p2 / den - 1.0, np.sqrt(var) / np.abs(den)


def merge(p_hh, n, groups):
    """Return the raw cross power spectra and counts of merged bins (`groups` lists the fine bins of each).

    The field of a merged bin is the count-weighted sum of its parts, so P_AB = sum N_i N_j P_ij / (N_A N_B),
    shot noise included.
    """
    n = np.asarray(n, float)
    w = np.zeros((len(groups), len(n)))
    for a, g in enumerate(groups):
        w[a, g] = n[g]
    na = w.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.einsum("ai,bj,ijk->abk", w, w, np.nan_to_num(p_hh)) / (na[:, None, None] * na[None, :, None]), na


def sigma_of_m(k, pk, omega_m, m):
    """Return the top-hat sigma of the Lagrangian radius of masses `m` (Msun/h), from P_lin (h/Mpc, (Mpc/h)^3)."""
    r = (3.0 * np.asarray(m, float) / (4.0 * np.pi * cosmology.rho_m(omega_m))) ** (1.0 / 3.0)
    return linear.sigma_r(k, pk, r)


def measure(sm, box, ng, pos, masses, m_min, sigma, matter, initial, plin, plin_box, n_low, mdef, a, omega_m,
            nu_edges=NU_EDGES, workers=None, comm=None):
    """Return the arrays of the ``bnl/<mdef>`` group of one mass definition.

    Parameters
    ----------
    sm : SphereModes
        The modes of the halo mesh.
    box, ng : float, int
        Side of the box (Mpc/h) and of the halo mesh.
    pos, masses : numpy.ndarray
        Distinct haloes: positions (Mpc/h) and masses at `mdef` (Msun/h).
    m_min : float
        Smallest halo mass kept, in Msun/h.
    sigma : callable
        sigma(M) at the output.
    matter : numpy.ndarray
        Final matter modes on the sphere.
    initial : numpy.ndarray or None
        Initial-field modes grown to the output, on the sphere (0 beyond the stored ones).
    plin, plin_box : numpy.ndarray
        P_lin at the output and the grown power of the box's initial field, per shell (plin_box may be None).
    n_low : int
        Shells covered by the initial-field modes.
    """
    nb = len(nu_edges) - 1
    keep = masses >= m_min
    m = masses[keep]
    nu = DELTA_C / sigma(m)
    r = cosmology.radius(m, mdef, a, omega_m)
    which = np.digitize(nu, nu_edges) - 1
    cnt = np.bincount(which[(which >= 0) & (which < nb)], minlength=nb).astype(np.int64)
    stats = {q: np.full(nb, np.nan) for q in ("nu_mean", "mass_mean", "r_mean")}
    vecs = np.zeros((nb, len(sm.q)), complex)
    for i in np.flatnonzero(cnt):
        s = which == i
        stats["nu_mean"][i], stats["mass_mean"][i], stats["r_mean"][i] = nu[s].mean(), m[s].mean(), r[s].mean()
    for i in parallel.mine(np.flatnonzero(cnt), comm):  # each rank its share of the bins, summed on every rank
        vecs[i] = sm.extract(Mesh(box, ng).add(np.asarray(pos[keep][which == i], np.float64)).modes(workers))
    parallel.allreduce_sum(vecs, comm)
    full = np.flatnonzero(cnt)
    p_hh = np.full((nb, nb, sm.nsh), np.nan)
    for a_, i in enumerate(full):
        for j in full[a_:]:
            p_hh[i, j] = p_hh[j, i] = sm.power(vecs[i], vecs[j])
    with np.errstate(divide="ignore"):
        shot = np.where(cnt > 0, box**3 / np.maximum(cnt, 1), np.nan)
    low = sm.k <= K_BIAS
    lowmask = sm.shell < int(low.sum())
    out = {"nu_edges": np.asarray(nu_edges, float), "n_halos": cnt, **stats, "shot_noise": shot, "p_hh": p_hh,
           "p_hm": np.full((nb, sm.nsh), np.nan), "p_hl": np.full((nb, n_low), np.nan)}
    for q in ("b_auto", "b_auto_err", "b_ic", "b_ic_err", "b_hm", "b_hm_err"):
        out[q] = np.full(nb, np.nan)
    for i in full:
        out["p_hm"][i] = sm.power(vecs[i], matter)
        if low.any():
            out["b_hm"][i], out["b_hm_err"][i] = bias_cross(vecs[i], matter, sm.weight, lowmask)
            if plin_box is not None:
                out["b_auto"][i], out["b_auto_err"][i] = bias_auto(p_hh[i, i], shot[i], plin_box, sm.n_modes, low)
        if initial is not None:
            out["p_hl"][i] = sm.power(vecs[i], initial, shells=n_low)
            if low.any():
                out["b_ic"][i], out["b_ic_err"][i] = bias_cross(vecs[i], initial, sm.weight, lowmask)
    den = np.where(low, plin_box, plin) if plin_box is not None else plin
    with np.errstate(invalid="ignore", divide="ignore"):
        beta, err = beta_of(p_hh, shot, out["b_auto"], den, sm.n_modes)
    out["beta"], out["beta_err"] = beta.astype(np.float32), err.astype(np.float32)
    return out


_UNITS = {"nu_edges": ("1", "edges of the bins in peak height nu = delta_c / sigma(M)"),
          "n_halos": ("1", "distinct haloes per bin above min_particles of the definition's mass"),
          "nu_mean": ("1", "mean nu of the haloes of a bin"),
          "mass_mean": ("Msun/h", "mean mass of the haloes of a bin"),
          "r_mean": ("Mpc/h", "mean comoving R_Delta of the haloes of a bin"),
          "shot_noise": ("(Mpc/h)^3", "V / N of each bin"),
          "p_hh": ("(Mpc/h)^3", "cross power spectra of the bins [i, j, shell], symmetric; shot noise in the autos"),
          "p_hm": ("(Mpc/h)^3", "cross of each bin with the final matter modes"),
          "p_hl": ("(Mpc/h)^3", "cross of each bin with the initial-field modes grown to the output"),
          "b_auto": ("1", "sqrt(sum n (P_ii - V/N) / sum n P_lin_box) at k <= k_bias"),
          "b_auto_err": ("1", "Gaussian error of b_auto"),
          "b_ic": ("1", "P_hL / P_LL at k <= k_bias, regression on the modes"),
          "b_ic_err": ("1", "error of b_ic from the residuals of the modes"),
          "b_hm": ("1", "P_hm / P_mm at k <= k_bias, regression on the modes"),
          "b_hm_err": ("1", "error of b_hm from the residuals of the modes"),
          "beta": ("1", "beta^NL [i, j, shell] with b_auto"),
          "beta_err": ("1", "Gaussian error of beta^NL, b held fixed")}


def group(mdef, res, sm, plin, plin_box, p_mm, p_ll, n_low, ng, min_particles=MIN_PARTICLES):
    """Return the product group ``bnl/<mdef>`` of :func:`measure`."""
    data = {k: Column(np.asarray(v), *_UNITS[k]) for k, v in res.items()}
    nan = np.full(sm.nsh, np.nan)
    data.update({
        "k": Column(sm.k, "h/Mpc", "mode-weighted mean |k| of each shell of width k_f"),
        "n_modes": Column(sm.n_modes, "1", "modes in each shell, full sphere"),
        "p_lin": Column(plin, "(Mpc/h)^3", "linear power spectrum at the output, shell average"),
        "p_lin_box": Column(nan if plin_box is None else plin_box, "(Mpc/h)^3",
                            "power of the box's initial field grown to the output"),
        "p_mm": Column(p_mm, "(Mpc/h)^3", "matter power of the final modes, shot noise included"),
        "p_ll": Column(p_ll, "(Mpc/h)^3", "power of the grown initial-field modes"),
    })
    return Group(f"bnl/{mdef}", data, {"mass_definition": mdef, "estimator": ESTIMATOR, "delta_c": DELTA_C,
                                       "k_bias": K_BIAS, "ng": int(ng), "min_particles": int(min_particles),
                                       "n_low": int(n_low)})


def sigma_group(k, pk, a, omega_m):
    """Return the group ``bnl/sigma``: the top-hat sigma(R) of P_lin at the output and the growth factor."""
    return Group("bnl/sigma", {
        "r": Column(R_SIGMA, "Mpc/h", "top-hat radius"),
        "sigma": Column(linear.sigma_r(k, pk, R_SIGMA), "1", "top-hat rms of P_lin at the output"),
    }, {"growth": float(cosmology.growth_factor(a, omega_m)), "delta_c": DELTA_C})


def products(*, box, n_run, a, omega_m, particle_mass, pos, masses, d_m, plin, initial=None, workers=None, comm=None):
    """Return the ``bnl/<mdef>`` groups of every mass definition and ``bnl/sigma`` of one output.

    Parameters
    ----------
    box, n_run, a, omega_m, particle_mass : float
        The run and the output.
    pos, masses : numpy.ndarray, dict
        Distinct haloes: positions (Mpc/h) and {mdef: masses (Msun/h)}.
    d_m : numpy.ndarray
        Matter modes of the unfolded mesh of the output.
    plin : tuple
        (k, P_lin) at z = 0, in h/Mpc and (Mpc/h)^3.
    initial : dict, optional
        The initial field: ``a`` of output 0, ``index`` and ``delta`` of its modes, ``k`` and ``pk`` of its matter
        power spectrum (shot noise included).
    workers : int, optional
        Threads of the FFTs.
    comm : mpi4py communicator, optional
        Ranks that share the meshes of the bins, each holding `d_m` and the haloes.
    """
    ng = mesh_size(box, n_run)
    sm = SphereModes(box, ng)
    k0, p0 = plin
    pk_a = p0 * cosmology.growth_factor(a, omega_m) ** 2
    plin_sh = sm.average(lambda k: np.exp(np.interp(np.log(np.maximum(k, k0[0])), np.log(k0), np.log(pk_a))))
    matter = sm.from_mesh(d_m)
    p_mm = sm.power(matter)
    init, plin_box, n_low = None, None, 0
    if initial is not None:
        g = cosmology.growth_factor(a, omega_m) / cosmology.growth_factor(initial["a"], omega_m)
        init, _ = sm.from_list(initial["index"], np.asarray(initial["delta"], complex) * g)
        kmax0 = 2.0 * np.pi / box * np.sqrt((np.asarray(initial["index"], float) ** 2).sum(axis=1)).max()
        n_low = min(int(np.floor(kmax0 / sm.kf - 0.5)), sm.nsh)
        plin_box = np.interp(sm.k, initial["k"], initial["pk"]) * g**2
    p_ll = sm.power(init, shells=n_low) if init is not None else np.zeros(0)
    sig = lambda m: sigma_of_m(k0, pk_a, omega_m, m)  # noqa: E731
    out = []
    for mdef, m in masses.items():
        res = measure(sm, box, ng, pos, m, MIN_PARTICLES * particle_mass, sig, matter, init, plin_sh, plin_box,
                      n_low, mdef, a, omega_m, workers=workers, comm=comm)
        out.append(group(mdef, res, sm, plin_sh, plin_box, p_mm, p_ll, n_low, ng))
    out.append(sigma_group(k0, pk_a, a, omega_m))
    return out
