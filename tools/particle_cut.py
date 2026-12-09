"""Design the particle cut of the ratio boxes from the cancellation test C8 and write it as JSON.

    python tools/particle_cut.py <C8 data dir> <suite.yaml of C8> <suite/suite.yaml> <out.json> [jack, default 4]

From the cell counts of the six C8 runs (prod_dmo_nbody.cancellation.read_counts):

* the mass quantisation of the coarse boxes (prod_dmo_nbody.resolution.quantisation) and D_c in windows of
  coarse particles, as measured and with the coarse counts divided by their quantisation, over the outputs at
  z <= 1 (prod_dmo_nbody.cancellation.joint);
* the smooth deficit S(n, nu) of the coarse boxes, fitted above 18 particles (prod_dmo_nbody.resolution.fit);
* a model of what the quantisation correction leaves, D_c - 1 = Delta (n / 20)^-alpha, with alpha the slope of the
  smooth deficit and Delta = g_s Delta ln sigma_8 + g_m Delta Omega_m fitted to every cosmology of C8 at 20-50
  particles;
  every other parameter is assumed to act through sigma_8 alone;
* for every cosmology of the suite, Delta and the particles at the lower edge of a window (at Planck's particle
  mass) for |D_c - 1| + 1 sigma <= 1 per cent;
* the ratio geometries at candidate cuts: N at fixed box (the next 7-smooth integer), nodes, and GADGET-4
  core-hours scaled as N^3 from the predicted core-hours of the frozen suite, summed over the runs.
"""

import json
import math
import pickle
import sys
from pathlib import Path

import numpy as np

from prod_dmo_nbody import cancellation, linear, resolution
from prod_dmo_nbody.analysis.hmf import MASS_EDGES
from prod_dmo_nbody.io.atomic import write_json
from prod_dmo_nbody.suite import geometry, spec

WINDOWS = ((20, 50), (50, 100), (100, 200), (200, 400))
ZMAX = 1.0
TOL = 0.01
N_MIN_FIT = 18.0
"""Below about 18 particles the coarse counts fall with Rockstar's detection, not with the smooth deficit."""
ROCKSTAR_MASS = 0.99979
"""Rockstar's particle mass over prod_dmo_nbody.cosmology.particle_mass (the catalogue's masses are its multiples)."""
CANDIDATES = (20, 50, 100, 200, 400)
LEVELS = (20, 50, 100, 200, 400, 700)
"""Particle cuts a cosmology may be given in the tailored design (each used level adds the Planck boxes at it)."""
NODE_BYTES = 672e9


def corrected(cnt):
    """Return the counts with every coarse count divided by the quantisation of its bin, and the factors."""
    out = {k: cnt[k] for k in cnt if k != "outputs"}
    out["outputs"], qs = {}, {}
    for k, o in cnt["outputs"].items():
        cc = {}
        for c in cnt["runs"]:
            q = resolution.quantisation(MASS_EDGES, cnt["particle_mass"][c] * ROCKSTAR_MASS,
                                        resolution.local_slope(o["counts"][(c, 1)].sum(0), MASS_EDGES))
            q = np.where(np.isfinite(q) & (q > 0), q, 1.0)
            qs[(k, c)] = q
            cc[(c, 0)] = o["counts"][(c, 0)] / q
            cc[(c, 1)] = o["counts"][(c, 1)].astype(float)
        out["outputs"][k] = {"a": o["a"], "counts": cc}
    return out, qs


def smooth_rows(cnt, qs, cosmos, plin):
    """Return the smooth deficit per bin: cosmology, z, n, nu, S and its jackknife error."""
    centre = np.sqrt(MASS_EDGES[1:] * MASS_EDGES[:-1])
    rows = []
    for k, o in cnt["outputs"].items():
        a = o["a"]
        for c in cnt["runs"]:
            coarse, fine = o["counts"][(c, 0)].astype(float), o["counts"][(c, 1)].astype(float)
            cc, cf, ncell = coarse.sum(0), fine.sum(0), coarse.shape[0]
            with np.errstate(all="ignore"):
                fj = (cc - coarse) / (cf - fine)
                f = cc / cf
                err = np.sqrt((ncell - 1) / ncell * np.nansum((fj - fj.mean(0)) ** 2, 0))
            n = centre / (cnt["particle_mass"][c] * ROCKSTAR_MASS)
            nu = resolution.peak_height(centre, a, plin[c], cosmos[c]["omega_m"])
            for i in np.flatnonzero((n >= 10) & (n <= 500) & (cf >= 100)):
                rows.append({"cosmology": c, "z": 1 / a - 1, "n": float(n[i]), "nu": float(nu[i]),
                             "f": float(f[i]), "q": float(qs[(k, c)][i]), "S": float(f[i] / qs[(k, c)][i]),
                             "S_err": float(err[i] / qs[(k, c)][i])})
    return rows


def windows(cnt, cor):
    out = []
    for w in WINDOWS:
        t0, t1 = cancellation.table(cnt, w, (ZMAX,)), cancellation.table(cor, w, (ZMAX,))
        for c in t0["joint"]:
            a, b = t0["joint"][c][0], t1["joint"][c][0]
            out.append({"window": list(w), "cosmology": c, "z": a["z"], "D_raw": a["D"], "D_corrected": b["D"],
                        "raw": {k: a[k] for k in ("mean", "mean_err", "gls", "gls_err", "chi2", "dof")},
                        "corrected": {k: b[k] for k in ("mean", "mean_err", "gls", "gls_err", "chi2", "dof")},
                        "D_err": [r["D_err"] for r in t1["rows"] if r["cosmology"] == c and r["z"] <= ZMAX + 1e-6]})
    return out


def gradients(win, cosmos, ref="c00"):
    """Return (g_s, g_m), their covariance and the fit's chi2 and degrees of freedom.

    Weighted least squares of the corrected D_c - 1 at 20-50 particles over every cosmology of C8 but the reference
    (c10 and c02 fix the two gradients exactly; each corner adds a degree of freedom that tests the linear model).
    """
    d = {r["cosmology"]: r["corrected"] for r in win if r["window"] == [20, 50] and r["cosmology"] != ref}
    rows, y, e = [], [], []
    for c in sorted(d):
        rows.append([math.log(cosmos[c]["sigma8"] / cosmos[ref]["sigma8"]),
                     cosmos[c]["omega_m"] - cosmos[ref]["omega_m"]])
        y.append(d[c]["mean"] - 1)
        e.append(d[c]["mean_err"])
    a, y, w = np.array(rows), np.array(y), 1 / np.square(e)
    cov = np.linalg.inv(a.T @ (w[:, None] * a))
    g = cov @ a.T @ (w * y)
    chi2 = float(np.sum(w * (y - a @ g) ** 2))
    return g, cov, chi2, len(y) - 2


def main(argv):
    data, c8_path, suite_path, out = argv[1:5]
    jack = int(argv[5]) if len(argv) > 5 else 4
    c8, suite = spec.load(c8_path), spec.load(suite_path)
    cache = Path(out).with_suffix(".counts.pkl")
    if cache.exists():
        cnt = pickle.loads(cache.read_bytes())
    else:
        cnt = cancellation.read_counts(data, c8, jack=jack)
        cache.write_bytes(pickle.dumps(cnt))
    cosmos8 = {c["id"]: c for c in c8["cosmologies"]}
    plin = {c: linear.camb_power(cosmos8[c]) for c in cnt["runs"]}
    cor, qs = corrected(cnt)
    rows = smooth_rows(cnt, qs, cosmos8, plin)
    sel = [r for r in rows if r["n"] >= N_MIN_FIT]
    arr = {k: np.array([r[k] for r in sel]) for k in ("n", "nu", "S", "S_err")}
    fits = {"all": resolution.fit(arr["n"], arr["nu"], arr["S"], arr["S_err"], beta=False),
            "all_beta": resolution.fit(arr["n"], arr["nu"], arr["S"], arr["S_err"], beta=True)}
    for c in cnt["runs"]:
        m = np.array([r["cosmology"] == c for r in sel])
        fits[c] = resolution.fit(arr["n"][m], arr["nu"][m], arr["S"][m], arr["S_err"][m], beta=False)
    alpha, alpha_err = fits["all"]["theta"][1], math.sqrt(fits["all"]["cov"][1][1])
    win = windows(cnt, cor)
    cosmos = {c["id"]: c for c in suite["cosmologies"]}
    g, gcov, gchi2, gdof = gradients(win, cosmos)
    pred = []
    for cid, c in cosmos.items():
        if cid == "c00":
            continue
        x = np.array([math.log(c["sigma8"] / cosmos["c00"]["sigma8"]), c["omega_m"] - cosmos["c00"]["omega_m"]])
        delta, err = float(g @ x), float(math.sqrt(x @ gcov @ x))
        n_c = N_PIVOT * ((abs(delta) + err) / TOL) ** (1 / alpha)
        n_p = n_c * c["omega_m"] / cosmos["c00"]["omega_m"]  # Planck particles at the mass where c has n_c
        pred.append({"cosmology": cid, "stage": c["stage"], "sigma8": c["sigma8"], "omega_m": c["omega_m"],
                     "Delta_20": delta, "Delta_20_err": err, "n_cosmology": n_c, "n_planck": max(n_p, n_c)})
    need = max(p["n_planck"] for p in pred)
    worst = max(pred, key=lambda p: p["n_planck"])
    geoms = [gm for gm in geometry.geometries(d30=True) if gm.set == "ratio" and gm.min_particles == 20]
    runs = suite["runs"]
    cuts = sorted({*CANDIDATES, int(math.ceil(need))})
    costs = []
    for x in cuts:
        rows_g, tot = [], 0.0
        for gm in geoms:
            n_new = geometry.smooth7(gm.n * (x / 20.0) ** (1 / 3))
            ch = sum(r["predicted"]["core_hours"] for r in runs if f"_{gm.name}" in r["id"])
            new = ch * (n_new / gm.n) ** 3
            tot += new
            rows_g.append({"geometry": gm.name, "box": gm.box, "n": gm.n, "n_new": n_new,
                           "nodes_new": max(1, math.ceil(n_new**3 * geometry.BYTES_PER_PARTICLE / NODE_BYTES)),
                           "core_hours": ch, "core_hours_new": new})
        base = sum(r["core_hours"] for r in rows_g)
        costs.append({"cut": x, "geometries": rows_g, "ratio_core_hours": base, "ratio_core_hours_new": tot,
                      "suite_core_hours": suite["totals"]["all"]["core_hours"],
                      "suite_core_hours_new": suite["totals"]["all"]["core_hours"] - base + tot})
    # tailored: each cosmology at the smallest level that meets its own requirement, Planck at every level used
    def run_cost(cid, gm, x):
        ch = sum(r["predicted"]["core_hours"] for r in runs
                 if r["id"].startswith(f"{cid}_{gm.name}") and "_pkd" not in r["id"])
        return ch * (geometry.smooth7(gm.n * (x / 20.0) ** (1 / 3)) / gm.n) ** 3

    level = {p["cosmology"]: next((x for x in LEVELS if x >= p["n_planck"]), LEVELS[-1]) for p in pred}
    used = sorted(set(level.values()) | {20})
    tailored = {"levels": level, "planck_levels": used, "core_hours_cosmologies": 0.0, "core_hours_planck": 0.0}
    for gm in geoms:
        tailored["core_hours_cosmologies"] += sum(run_cost(c, gm, x) for c, x in level.items())
        tailored["core_hours_planck"] += sum(run_cost("c00", gm, x) for x in used)
    base = costs[0]["ratio_core_hours"]
    tailored["ratio_core_hours_new"] = tailored["core_hours_cosmologies"] + tailored["core_hours_planck"]
    tailored["suite_core_hours_new"] = suite["totals"]["all"]["core_hours"] - base + tailored["ratio_core_hours_new"]
    res = {"c8": c8_path, "suite": suite_path, "jack": jack, "zmax": ZMAX, "tolerance": TOL,
           "rockstar_mass_factor": ROCKSTAR_MASS, "n_min_fit": N_MIN_FIT, "smooth_rows": rows,
           "fits": fits, "alpha": alpha, "alpha_err": alpha_err, "windows": win,
           "gradients": {"g_sigma8": float(g[0]), "g_omega_m": float(g[1]), "cov": gcov.tolist(),
                         "chi2": gchi2, "dof": gdof, "cosmologies": sorted(cnt["runs"])},
           "predictions": pred, "tailored": tailored, "required_planck_particles": need,
           "worst": worst["cosmology"], "costs": costs,
           "quantisation_z0": {c: qs[(max(cnt["outputs"]), c)].tolist() for c in cnt["runs"]},
           "particle_mass": cnt["particle_mass"]}
    write_json(out, res)
    for r in win:
        print(f"{r['window']} {r['cosmology']}: raw {r['raw']['mean']:.4f} +- {r['raw']['mean_err']:.4f}, "
              f"corrected {r['corrected']['mean']:.4f} +- {r['corrected']['mean_err']:.4f}")
    print(f"alpha {alpha:.3f} +- {alpha_err:.3f}; g_sigma8 {g[0]:.4f}, g_omega_m {g[1]:.4f} "
          f"(chi2 {gchi2:.2f} for {gdof} dof)")
    for p in sorted(pred, key=lambda p: -p["n_planck"])[:6]:
        print(f"{p['cosmology']} sigma8 {p['sigma8']:.3f} Om {p['omega_m']:.2f}: Delta {p['Delta_20']:+.4f} "
              f"+- {p['Delta_20_err']:.4f}, needs {p['n_planck']:.0f} particles")
    for c in costs:
        print(f"cut {c['cut']}: ratio boxes {c['ratio_core_hours_new']:.3g} core-h, "
              f"suite {c['suite_core_hours_new']:.3g} (now {c['suite_core_hours']:.3g})")
    print(f"tailored: levels {sorted(tailored['levels'].items(), key=lambda t: t[1])}")
    print(f"tailored: ratio boxes {tailored['ratio_core_hours_new']:.3g} core-h, "
          f"suite {tailored['suite_core_hours_new']:.3g}")
    print(json.dumps({"required_planck_particles": need, "worst": worst["cosmology"]}))
    return 0


N_PIVOT = resolution.N_PIVOT

if __name__ == "__main__":
    sys.exit(main(sys.argv))
