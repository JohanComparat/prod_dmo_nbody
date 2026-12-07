"""Tests of the design of the suite in cosmology on the offsets of CHK13.

The offsets of a run from c00 at fixed peak height are regressed either on the five parameters the suite varies
or on two variables of the linear theory at the bin: the effective slope of the linear power spectrum at the scale of
the halo and the exponent of linear growth at the output.  A model is judged on the cosmologies it has not
seen (:func:`leave_one_out`, :func:`held_out`), and a reduced set of cosmologies is drawn by a greedy
D-optimal rule (:func:`greedy`).
"""

import numpy as np

GROWTH_INDEX = 0.55
"""Exponent of d ln D / d ln a = Omega_m(z)^0.55 in flat Lambda-CDM (Linder 2005)."""


def omega_m_z(z, omega_m):
    """Return Omega_m(z) of a flat Lambda-CDM universe without radiation."""
    x = omega_m * (1.0 + np.asarray(z, float)) ** 3
    return x / (x + 1.0 - omega_m)


def growth_rate(z, omega_m):
    """Return d ln D / d ln a = Omega_m(z)^0.55 at redshift `z`."""
    return omega_m_z(z, omega_m) ** GROWTH_INDEX


def n_eff(dlnnu_dlnm):
    """Return the effective slope of the linear power spectrum at the Lagrangian radius, n = -3 - 2 d ln sigma / d ln R.

    `dlnnu_dlnm` is d ln nu / d ln M = -(1/3) d ln sigma / d ln R, so n = 6 d ln nu / d ln M - 3.
    """
    return 6.0 * np.asarray(dlnnu_dlnm, float) - 3.0


def fit(a, y, e):
    """Return the coefficients of y = a @ g by least squares weighted by 1 / e^2, without a constant."""
    a, y, w = np.asarray(a, float), np.asarray(y, float), 1.0 / np.asarray(e, float) ** 2
    return np.linalg.solve((a * w[:, None]).T @ a, (a * w[:, None]).T @ y)


def by_group(groups, r, e):
    """Return {group: weighted mean of the residuals `r` of its rows}, with weights 1 / e^2."""
    groups, r, w = np.asarray(groups), np.asarray(r, float), 1.0 / np.asarray(e, float) ** 2
    names = sorted(set(groups.tolist()))
    return {g: float(np.sum(w[groups == g] * r[groups == g]) / w[groups == g].sum()) for g in names}


def rms(values):
    """Return the root mean square of `values` (a dict or a sequence); NaN if empty."""
    v = np.array(list(values.values()) if isinstance(values, dict) else list(values), float)
    return float(np.sqrt(np.mean(v**2))) if v.size else float("nan")


def held_out(a, y, e, groups, train):
    """Fit on the rows whose group is in `train` and return {group: mean residual} of the other groups.

    Raises ValueError if the rows of `train` do not determine the coefficients.
    """
    a, y, e, groups = np.asarray(a, float), np.asarray(y, float), np.asarray(e, float), np.asarray(groups)
    s = np.isin(groups, list(train))
    if np.linalg.matrix_rank(a[s]) < a.shape[1]:
        raise ValueError(f"the {len(set(train))} groups kept do not determine {a.shape[1]} coefficients")
    g = fit(a[s], y[s], e[s])
    return by_group(groups[~s], (y - a @ g)[~s], e[~s])


def leave_one_out(a, y, e, groups):
    """Return {group: mean residual of the group when the model is fitted on every other group}."""
    names = sorted(set(np.asarray(groups).tolist()))
    out = {}
    for g in names:
        out.update(held_out(a, y, e, groups, [n for n in names if n != g]))
    return out


def greedy(features, k, ridge=1e-6):
    """Return the indices of `k` rows of `features` chosen one at a time to maximise det(X^T X + ridge I).

    The first row is the one of largest norm; the ridge keeps the determinant finite until the rows span the
    columns.  The order of the result is the order of selection.
    """
    x = np.asarray(features, float)
    if not 0 < k <= len(x):
        raise ValueError(f"greedy needs 0 < k <= {len(x)}, got {k}")
    chosen = [int(np.argmax((x**2).sum(axis=1)))]
    while len(chosen) < k:
        best, best_det = None, -np.inf
        for i in range(len(x)):
            if i in chosen:
                continue
            s = x[chosen + [i]]
            det = np.linalg.slogdet(s.T @ s + ridge * np.eye(x.shape[1]))[1]
            if det > best_det:
                best, best_det = i, det
        chosen.append(best)
    return chosen
