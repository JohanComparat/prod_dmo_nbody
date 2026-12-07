"""Halo-matter and halo-halo power spectra per halo mass bin and per mass threshold, and the large-scale bias with its
k -> 0 limit.

The mass bins are those of :func:`adaptive_edges`, at least 200 haloes each.
The threshold samples, M >= M_min, take as M_min the lower edge of every bin (:func:`thresholds_of`), so that each
holds at least 200 haloes; they cost one more halo mesh each, and go to ``spectra/hm_thr/<mdef>``,
``spectra/hh_thr/<mdef>`` and ``bias_thr/<mdef>`` with the same estimators as the bins.
The distinct haloes of each mass bin are painted like the matter on each folded mesh of the output
(:class:`~prod_dmo_nbody.analysis.mesh.Mesh`), and their modes are crossed with the matter modes of the
same mesh, shell by shell up to ``kmax_fraction`` of its Nyquist frequency:
``P_hm = Re(delta_h delta_m^*) / V`` and ``P_hh = |delta_h|^2 / V``, the latter with its shot noise V / N.
:func:`join` joins the folds as :func:`~prod_dmo_nbody.analysis.spectra.combine` joins those of the matter.
The bias of a bin is b(k) = P_hm / P_mm, the estimator of the feasibility study, without the matter shot noise
subtracted (a field started from a lattice has far less noise than Poisson on large scales).
:func:`fit_b0` fits b(k) = b0 + b2 k^2 over the shells with 0 < k <= :data:`KFIT`, weighting each shell by its
Gaussian variance, var b = (P_hh - P_hm^2 / P_mm) / (n/2 P_mm) for the n/2 independent modes of the shell
(feasibility, ``scripts/66_bias_klimit.py``); b0 is the k -> 0 limit.
:func:`mean_bias` is the inverse-variance mean of b_k = P_hm / P_mm, or of sqrt((P_hh - V/N) / P_mm), over the
shells with 0 < k <= kmax, the variance from the Gaussian covariance of the shell's modes.
Every method of :data:`METHODS` is computed for every bin and stored under its name in ``bias/<mdef>``
(``b_<method>``, ``b_<method>_err``, ...), so that the choice between them is left to the user of the products:
a fit to k <= 0.08 h/Mpc needs 4 shells there, that is a box above 314 Mpc/h.
"""

import numpy as np

from prod_dmo_nbody import parallel
from prod_dmo_nbody.analysis import spectra
from prod_dmo_nbody.analysis.mesh import Mesh
from prod_dmo_nbody.io.store import Column, Group

N_PER_BIN = 200
"""Fewest haloes of a mass bin (feasibility ``N_BIN``)."""
DLOG = 0.05
"""Width of the mass slices the bins are made of, in dex (feasibility)."""
MIN_PARTICLES = 50
"""Smallest halo of the bins, in particles (feasibility ``MIN_PARTICLES``)."""


def adaptive_edges(masses, m_min, n_per_bin=N_PER_BIN, dlog=DLOG):
    """Return the edges (Msun/h, increasing) of mass bins holding at least `n_per_bin` haloes each.

    Slices of `dlog` dex run down from the most massive halo to `m_min`; consecutive slices are merged from the
    top until a bin holds `n_per_bin` haloes, and the slices below the last full bin, with or without haloes, join
    it (feasibility, ``wp1feas/products.py``, ``halo_samples``).
    With fewer than `n_per_bin` haloes in all there is one bin; without a halo above `m_min` the result is the
    single edge `m_min` (no bin).
    """
    lm = np.log10(np.asarray(masses, float)[np.asarray(masses) >= m_min])
    bottom = np.log10(m_min)
    if len(lm) == 0:
        return np.array([float(m_min)])
    top = lm.max()
    n_sl = max(1, int(np.floor((top - bottom) / dlog + 1e-9)))
    slice_edges = top + 1e-9 - dlog * np.arange(n_sl + 1)
    sl = np.floor((top + 1e-9 - lm) / dlog).astype(int)
    counts = np.bincount(sl[(sl >= 0) & (sl < n_sl)], minlength=n_sl)
    bin_of, b, acc = np.empty(n_sl, int), 0, 0
    for j in range(n_sl):
        bin_of[j] = b
        acc += counts[j]
        if acc >= n_per_bin:
            b, acc = b + 1, 0
    if b > 0:  # a remainder below the last full bin joins it, empty slices too
        bin_of[bin_of == b] = b - 1
    starts = [0] + [j for j in range(1, n_sl) if bin_of[j] != bin_of[j - 1]]
    return 10.0 ** np.array([slice_edges[n_sl], *slice_edges[starts][::-1]])
KFIT = 0.08
"""Largest k of the fit of b0 + b2 k^2, in h/Mpc (feasibility ``K_BIAS``)."""
MIN_SHELLS = 4
"""Fewest shells for a fit; a bin with fewer gets NaN."""
ESTIMATOR = ("CIC, interlaced, window-divided, folded meshes joined; b(k) = P_hm / P_mm; large-scale bias by every "
             "method of prod_dmo_nbody.analysis.bias.METHODS, stored as b_<method>")


def halo_spectra(d_m, box, ng, pos, masses, edges, kmax_fraction=spectra.KMAX_FRACTION, workers=None, fold=1,
                 comm=None, thresholds=None):
    """Return the shell power spectra of the matter modes `d_m` and of the haloes of each mass bin and of each mass
    threshold, on one folded mesh.

    Parameters
    ----------
    d_m : numpy.ndarray
        Matter modes of the ng^3 mesh of folding `fold` (:meth:`~prod_dmo_nbody.analysis.mesh.Mesh.modes`).
    box : float
        Side of the box, in Mpc/h.
    ng : int
        Cells per side of the mesh.
    pos : numpy.ndarray
        Positions of the haloes, shape (n, 3), in Mpc/h.
    masses : numpy.ndarray
        Masses of the haloes, in Msun/h, at the mass definition of the bins.
    edges : numpy.ndarray
        Mass bin edges, in Msun/h (:func:`adaptive_edges`).
    kmax_fraction : float
        Shells kept, as a fraction of the Nyquist frequency.
    workers : int, optional
        Threads of the FFTs.
    fold : int
        Folding factor of the meshes.
    comm : mpi4py communicator, optional
        Ranks that share the samples, each holding `d_m`; the power spectra are complete on rank 0 only.
    thresholds : numpy.ndarray, optional
        Lower mass limits, in Msun/h, of the threshold samples M >= M_min (:func:`thresholds_of`); none by default.

    Returns
    -------
    dict
        ``k``, ``n_modes`` and ``p_mm`` per shell; ``n_halos``, ``mean_mass`` and ``shot_noise`` per bin;
        ``p_hm`` and ``p_hh`` per bin and shell, NaN in a bin without haloes; with `thresholds`, the same five
        per threshold under the names ending in ``_thr``, and ``thresholds``.
    """
    sp = spectra.shells(d_m, box, ng, fold)
    keep = sp.k <= kmax_fraction * np.pi * ng * fold / box
    masses = np.asarray(masses, float)
    nb, nk = len(edges) - 1, int(keep.sum())
    thr = np.asarray([] if thresholds is None else thresholds, float)
    which = np.digitize(masses, edges) - 1
    selections = [which == b for b in range(nb)] + [masses >= t for t in thr]
    ns = len(selections)
    p_hm, p_hh = np.full((ns, nk), np.nan), np.full((ns, nk), np.nan)
    n_halos = np.array([int(sel.sum()) for sel in selections], np.int64)
    mean_mass = np.array([float(np.mean(masses[sel])) if n else np.nan
                          for sel, n in zip(selections, n_halos, strict=True)])
    full = np.flatnonzero(n_halos)
    if comm is not None:  # each rank its share of the samples; the rows are summed on rank 0
        p_hm[:], p_hh[:] = 0.0, 0.0
    for b in parallel.mine(full, comm):
        d_h = Mesh(box, ng, fold).add(np.asarray(pos[selections[b]], np.float64)).modes(workers)
        p_hm[b] = spectra.shells(d_h, box, ng, fold, d2=d_m).pk[keep]
        p_hh[b] = spectra.shells(d_h, box, ng, fold).pk[keep]
    if comm is not None:
        parallel.reduce_sum(p_hm, comm)
        parallel.reduce_sum(p_hh, comm)
        empty = n_halos == 0
        p_hm[empty], p_hh[empty] = np.nan, np.nan
    with np.errstate(divide="ignore"):
        shot = np.where(n_halos > 0, box**3 / np.maximum(n_halos, 1), np.nan)
    out = {"k": sp.k[keep], "n_modes": sp.n_modes[keep], "fold": sp.fold[keep], "p_mm": sp.pk[keep],
           "folding": int(fold)}
    for q, v in (("n_halos", n_halos), ("mean_mass", mean_mass), ("shot_noise", shot), ("p_hm", p_hm),
                 ("p_hh", p_hh)):
        out[q] = v[:nb]
        if thresholds is not None:
            out[q + "_thr"] = v[nb:]
    if thresholds is not None:
        out["thresholds"] = thr
    return out


def thresholds_of(edges):
    """Return the mass thresholds (Msun/h) of the threshold samples: the lower edge of every mass bin of `edges`,
    so that each threshold holds at least as many haloes as the bin above it."""
    return np.asarray(edges, float)[:-1]


def join(results, kmax=np.inf):
    """Join the :func:`halo_spectra` of increasing foldings: each fold adds its shells beyond those of the fold
    before, up to `kmax` (h/Mpc)."""
    parts, kprev = [], 0.0
    for r in sorted(results, key=lambda r: r["folding"]):
        sel = (r["k"] > kprev) & (r["k"] <= kmax)
        parts.append((r, sel))
        if sel.any():
            kprev = float(r["k"][sel].max())
    first = parts[0][0]
    per_sample = [q + s for s in ("", "_thr") if s == "" or "thresholds" in first for q in
                  ("n_halos", "mean_mass", "shot_noise")]
    out = {q: first[q] for q in per_sample}
    if "thresholds" in first:
        out["thresholds"] = first["thresholds"]
    for q in ("k", "n_modes", "fold", "p_mm"):
        out[q] = np.concatenate([r[q][sel] for r, sel in parts])
    for q in ("p_hm", "p_hh") + (("p_hm_thr", "p_hh_thr") if "thresholds" in first else ()):
        out[q] = np.concatenate([r[q][:, sel] for r, sel in parts], axis=1)
    out["folds"] = [r["folding"] for r, _ in parts]
    return out


def fit_b0(k, n_modes, p_mm, p_hm, p_hh, kfit=KFIT, min_shells=MIN_SHELLS):
    """Return (b0, b0_err, b2, b2_err, chi2/dof, n_k) of the weighted fit of b0 + b2 k^2 to P_hm / P_mm.

    The fit uses the shells with 0 < k <= `kfit` whose variance is positive and finite; with fewer than
    `min_shells` of them every number is NaN and n_k is their count.
    """
    s = (k > 0) & (k <= kfit)
    b = p_hm[s] / p_mm[s]
    with np.errstate(invalid="ignore", divide="ignore"):
        var = (p_hh[s] - p_hm[s] ** 2 / p_mm[s]) / (0.5 * n_modes[s] * p_mm[s])
    ok = np.isfinite(b) & np.isfinite(var) & (var > 0)
    kk, b, w = k[s][ok], b[ok], 1.0 / var[ok]
    if len(kk) < min_shells:
        return (np.nan,) * 5 + (len(kk),)
    a = np.vstack([np.ones_like(kk), kk**2]).T
    cov = np.linalg.inv(a.T @ (a * w[:, None]))
    p = cov @ (a.T @ (w * b))
    chi2 = float(np.sum(w * (b - a @ p) ** 2) / (len(kk) - 2))
    return float(p[0]), float(np.sqrt(cov[0, 0])), float(p[1]), float(np.sqrt(cov[1, 1])), chi2, len(kk)


METHODS = {
    "fit_hm": {"kind": "fit", "kmax": KFIT, "min_shells": MIN_SHELLS},
    "fit_hm_min3": {"kind": "fit", "kmax": KFIT, "min_shells": 3},
    "fit_hm_k012": {"kind": "fit", "kmax": 0.12, "min_shells": MIN_SHELLS},
    "mean_hm": {"kind": "mean", "kmax": 0.1, "spectrum": "hm"},
    "mean_hh": {"kind": "mean", "kmax": 0.1, "spectrum": "hh"},
}
"""The large-scale bias estimators of ``bias/<mdef>``: the fit of b0 + b2 k^2 to P_hm / P_mm (feasibility) at
:data:`KFIT` with :data:`MIN_SHELLS` shells, with 3 shells, and to 0.12 h/Mpc; the mean of P_hm / P_mm and of
sqrt((P_hh - V/N) / P_mm) to 0.1 h/Mpc (h/Mpc)."""


def mean_bias(k, n_modes, p_mm, p_hm, p_hh, shot_noise, kmax=0.1, spectrum="hm"):
    """Return (b, b_err, n_k): the inverse-variance mean of the bias of the shells with 0 < k <= `kmax` (h/Mpc).

    ``spectrum="hm"``: b_k = P_hm / P_mm; ``"hh"``: b_k = sqrt((P_hh - shot_noise) / P_mm).
    The variance of each shell is the Gaussian covariance of its N_k modes, var P_hh = P_hh^2,
    var P_mm = P_mm^2, var P_hm = (P_hm^2 + P_hh P_mm) / 2, cov(P_hh, P_mm) = P_hm^2, cov(P_hh, P_hm) = P_hh P_hm,
    cov(P_hm, P_mm) = P_hm P_mm, all over N_k, propagated to first order (P_hh with its shot noise).
    Without a usable shell, b and b_err are NaN and n_k is 0.
    """
    s = (k > 0) & (k <= kmax) & (n_modes > 0)
    A, X, B, n = p_hh[s], p_hm[s], p_mm[s], n_modes[s].astype(float)
    cov = np.array([[A**2, A * X, X**2], [A * X, (X**2 + A * B) / 2, X * B], [X**2, X * B, B**2]]) / n
    with np.errstate(invalid="ignore", divide="ignore"):
        if spectrum == "hm":
            bk = X / B
            g = np.array([0 * B, 1 / B, -X / B**2])
        elif spectrum == "hh":
            q = (A - shot_noise) / B
            bk = np.sqrt(np.where(q > 0, q, np.nan))
            g = np.array([1 / (2 * bk * B), 0 * B, -q / (2 * bk * B)])
        else:
            raise ValueError(f"unknown spectrum {spectrum!r}: 'hm' or 'hh'")
        var = np.einsum("ik,ijk,jk->k", g, cov, g)
    ok = np.isfinite(bk) & np.isfinite(var) & (var > 0)
    if not ok.any():
        return np.nan, np.nan, 0
    w = 1.0 / var[ok]
    return float(np.sum(w * bk[ok]) / w.sum()), float(1.0 / np.sqrt(w.sum())), int(ok.sum())


def bias_columns(res, nb, methods=METHODS):
    """Return the columns of every method of `methods` for the `nb` mass bins of `res` (:func:`groups`)."""
    cols = {}
    for name, m in methods.items():
        if m["kind"] == "fit":
            f = np.array([fit_b0(res["k"], res["n_modes"], res["p_mm"], res["p_hm"][b], res["p_hh"][b], m["kmax"],
                                 m["min_shells"]) for b in range(nb)]).reshape(nb, 6)
            what = (f"b0 of b0 + b2 k^2 fitted to P_hm / P_mm at k <= {m['kmax']} h/Mpc, "
                    f"{m['min_shells']} shells or more")
            cols.update({
                f"b_{name}": Column(f[:, 0], "1", what),
                f"b_{name}_err": Column(f[:, 1], "1", f"Gaussian error of b_{name}"),
                f"b2_{name}": Column(f[:, 2], "(Mpc/h)^2", f"k^2 coefficient of the fit {name}"),
                f"b2_{name}_err": Column(f[:, 3], "(Mpc/h)^2", f"Gaussian error of b2_{name}"),
                f"chi2_dof_{name}": Column(f[:, 4], "1", f"chi^2 per degree of freedom of the fit {name}"),
                f"n_k_{name}": Column(f[:, 5].astype(np.int64), "1", f"shells in the fit {name}")})
        else:
            f = np.array([mean_bias(res["k"], res["n_modes"], res["p_mm"], res["p_hm"][b], res["p_hh"][b],
                                    res["shot_noise"][b], m["kmax"], m["spectrum"]) for b in range(nb)]).reshape(nb, 3)
            what = ("P_hm / P_mm" if m["spectrum"] == "hm" else "sqrt((P_hh - V/N) / P_mm)")
            cols.update({
                f"b_{name}": Column(f[:, 0], "1", f"inverse-variance mean of {what} at k <= {m['kmax']} h/Mpc"),
                f"b_{name}_err": Column(f[:, 1], "1", f"Gaussian error of b_{name}"),
                f"n_k_{name}": Column(f[:, 2].astype(np.int64), "1", f"shells in the mean {name}")})
    return cols


def groups(mdef, res, edges, kfit=KFIT, kmax_fraction=spectra.KMAX_FRACTION, ng=None, kmax=np.inf):
    """Return the product groups ``spectra/hm/<mdef>``, ``spectra/hh/<mdef>`` and ``bias/<mdef>`` of
    :func:`halo_spectra` or :func:`join`; `kmax` is the largest k measured, in h/Mpc."""
    nb = len(edges) - 1
    methods = dict(METHODS, fit_hm=dict(METHODS["fit_hm"], kmax=kfit))
    common = {"k": Column(res["k"], "h/Mpc", "mode-weighted mean |k| of the shell"),
              "n_modes": Column(res["n_modes"], "1", "modes in the shell, full sphere"),
              "fold": Column(res["fold"], "1", "folding factor of the mesh the shell comes from"),
              "mass_edges": Column(np.asarray(edges, float), "Msun/h", f"bin edges in M_{mdef}"),
              "n_halos": Column(res["n_halos"], "1", "distinct haloes per bin"),
              "shot_noise": Column(res["shot_noise"], "(Mpc/h)^3", "V / N of the bin")}
    attrs = {"mass_definition": mdef, "estimator": ESTIMATOR, "ng": int(ng or 0),
             "folds": list(res.get("folds", [res.get("folding", 1)])), "kmax_fraction": float(kmax_fraction),
             "kmax": float(kmax)}
    hm = Group(f"spectra/hm/{mdef}", {**common, "pk": Column(res["p_hm"], "(Mpc/h)^3",
                                                             "halo-matter cross power spectrum")}, dict(attrs))
    hh = Group(f"spectra/hh/{mdef}", {**common, "pk": Column(res["p_hh"], "(Mpc/h)^3",
                                                             "halo auto power spectrum, shot noise not subtracted")},
               dict(attrs))
    bias = Group(f"bias/{mdef}", {
        "mass_edges": common["mass_edges"], "n_halos": common["n_halos"],
        "mean_mass": Column(res["mean_mass"], "Msun/h", f"mean M_{mdef} of the haloes of each bin"),
        **bias_columns(res, nb, methods),
    }, {"mass_definition": mdef, "estimator": ESTIMATOR, "kfit": float(kfit), "methods": ",".join(methods)})
    out = [hm, hh, bias]
    if "thresholds" in res:
        out += threshold_groups(mdef, res, methods, attrs, kfit)
    return out


def threshold_groups(mdef, res, methods, attrs, kfit):
    """Return the groups ``spectra/hm_thr/<mdef>``, ``spectra/hh_thr/<mdef>`` and ``bias_thr/<mdef>`` of the
    threshold samples of `res` (:func:`groups`)."""
    thr = {q: res[q + "_thr"] for q in ("n_halos", "mean_mass", "shot_noise", "p_hm", "p_hh")}
    view = {**{q: res[q] for q in ("k", "n_modes", "p_mm")}, **thr}
    common = {"k": Column(res["k"], "h/Mpc", "mode-weighted mean |k| of the shell"),
              "n_modes": Column(res["n_modes"], "1", "modes in the shell, full sphere"),
              "fold": Column(res["fold"], "1", "folding factor of the mesh the shell comes from"),
              "mass_min": Column(np.asarray(res["thresholds"], float), "Msun/h",
                                 f"threshold of the sample, M_{mdef} >= mass_min"),
              "n_halos": Column(thr["n_halos"], "1", "distinct haloes above the threshold"),
              "shot_noise": Column(thr["shot_noise"], "(Mpc/h)^3", "V / N of the sample")}
    hm = Group(f"spectra/hm_thr/{mdef}", {**common, "pk": Column(thr["p_hm"], "(Mpc/h)^3",
                                                                 "halo-matter cross power spectrum")}, dict(attrs))
    hh = Group(f"spectra/hh_thr/{mdef}",
               {**common,
                "pk": Column(thr["p_hh"], "(Mpc/h)^3", "halo auto power spectrum, shot noise not subtracted")},
               dict(attrs))
    bias = Group(f"bias_thr/{mdef}", {
        "mass_min": common["mass_min"], "n_halos": common["n_halos"],
        "mean_mass": Column(thr["mean_mass"], "Msun/h", f"mean M_{mdef} of the haloes above each threshold"),
        **bias_columns(view, len(res["thresholds"]), methods),
    }, {"mass_definition": mdef, "estimator": ESTIMATOR, "kfit": float(kfit), "methods": ",".join(methods)})
    return [hm, hh, bias]
