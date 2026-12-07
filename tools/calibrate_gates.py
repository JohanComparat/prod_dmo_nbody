"""Measure, on the runs of the feasibility study, what the physics gates of prod_dmo_nbody.gates test.

For each run of the feasibility data directory (default ~/data/cog-prop-wp1-feasibility/kraken) with matter
power spectra (products/spectra_<NNN>.npz) and mass functions (products/measure_<NNN>.json), writes to
$PDN_DATA/validation/gates_calibration.json:
  * growth: at every output, the ratio of the matter power spectrum in each of the first three shells to that of
    output 0,
    divided by (D(a) / D(a_0))^2 (prod_dmo_nbody.cosmology.growth_factor), and the largest departure from 1; and the
    ratio the gate itself takes (the shells with k <= gates.GROWTH_KMAX, weighted by their modes) with its limit;
  * hmf: at outputs 10, 40, 60, 92 and 131 (z = 3.24, 1.28, 0.79, 0.33 and 0), the median ratio of dn/dln M at
    200m to Tinker08
    (gates.tinker08) over the bins of at least gates.HMF_MIN_HALOES haloes above gates.HMF_MIN_PARTICLES particles,
    the number of such bins, and the verdict of the gate.

Run from the repository root:
    python tools/calibrate_gates.py [feasibility kraken directory]
"""

import glob
import json
import sys
from pathlib import Path

import numpy as np

from prod_dmo_nbody import cosmology, gates, site
from prod_dmo_nbody.io.atomic import write_json
from prod_dmo_nbody.suite import spec

RUNS = ("c00_L2896_N0420", "c00_L1310_N0882", "c00_L2818_N0800")


def meta(d):
    m = d["meta"].item()
    return json.loads(m) if isinstance(m, str) else m


def growth(run_dir, plin, omega_m):
    files = sorted(glob.glob(str(run_dir / "products" / "spectra_*.npz")))
    d0 = np.load(files[0], allow_pickle=True)
    a0 = meta(d0)["a"]
    rows, worst, gate = [], np.zeros(3), []
    for f in files[1:]:
        d = np.load(f, allow_pickle=True)
        a = meta(d)["a"]
        g2 = (cosmology.growth_factor(a, omega_m) / cosmology.growth_factor(a0, omega_m)) ** 2
        r = d["P_mm"] / d0["P_mm"] / g2
        worst = np.maximum(worst, np.abs(r[:3] - 1.0))
        use = d["k"] <= gates.GROWTH_KMAX
        n = d["n_modes"][use]
        ratio = float(np.sum(n * r[use]) / np.sum(n))
        kmax = float(d["k"][use].max())
        d2 = kmax**3 * float(np.exp(np.interp(np.log(kmax), np.log(plin[0]), np.log(plin[1])))) * \
            float(cosmology.growth_factor(a, omega_m)) ** 2 / (2 * np.pi**2)
        gate.append({"a": a, "ratio": ratio, "limit": gates.GROWTH_TOL + d2,
                     "passed": abs(ratio - 1) <= gates.GROWTH_TOL + d2})
        rows.append({"a": a, "first_three_shells": (r[:3] - 1.0).tolist()})
    return {"k_first_three": d0["k"][:3].tolist(), "max_abs_departure_first_three": worst.tolist(),
            "max_abs_departure": float(worst.max()), "gate": gate,
            "gate_max_abs_departure": max(abs(g["ratio"] - 1) for g in gate),
            "gate_all_passed": all(g["passed"] for g in gate), "outputs": rows}


def hmf(run_dir, cosmo):
    out = []
    for k in (10, 40, 60, 92, 131):  # z = 3.24, 1.28, 0.79, 0.33 and 0 in the output list of the suite
        f = run_dir / "products" / f"measure_{k:03d}.json"
        if not f.exists():
            continue
        d = json.loads(f.read_text())
        h = d["hmf"]
        e, n, dn = np.array(h["log10M_edges"]), np.array(h["N"]), np.array(h["dn_dlog10M"]) / np.log(10)
        m = 10 ** (0.5 * (e[1:] + e[:-1]))
        ok = (n >= gates.HMF_MIN_HALOES) & (m >= gates.HMF_MIN_PARTICLES * d["particle_mass_Msun_h"])
        row = {"output": k, "z": d["z"], "bins": int(ok.sum()), "haloes": int(n[ok].sum())}
        if ok.any():
            row["median_ratio"] = float(np.median(dn[ok] / gates.tinker08(m[ok], d["z"], cosmo)))
            row["applies"] = bool(ok.sum() >= gates.HMF_MIN_BINS and d["z"] <= gates.HMF_ZMAX)
            row["passed"] = abs(row["median_ratio"] - 1) <= gates.HMF_TOL if row["applies"] else None
        out.append(row)
    return out


def main(argv):
    base = Path(argv[1]) if len(argv) > 1 else Path.home() / "data" / "cog-prop-wp1-feasibility" / "kraken"
    suite = spec.load()
    cosmo = next(c for c in suite["cosmologies"] if c["id"] == "c00")
    from prod_dmo_nbody import linear

    lin = linear.camb_power(cosmo)
    result = {"source": str(base), "growth_kmax": gates.GROWTH_KMAX, "growth_tol": gates.GROWTH_TOL,
              "hmf_tol": gates.HMF_TOL, "runs": {}}
    for run in RUNS:
        d = base / run
        if not (d / "products").is_dir():
            continue
        result["runs"][run] = {"growth": growth(d, (lin.k, lin.pk), cosmo["omega_m"]), "hmf": hmf(d, cosmo)}
    result["growth_max_abs_departure_first_three"] = max(r["growth"]["max_abs_departure"]
                                                         for r in result["runs"].values())
    medians = [h["median_ratio"] for r in result["runs"].values() for h in r["hmf"] if h.get("applies")]
    result["hmf_median_range_where_applied"] = [min(medians), max(medians)] if medians else None
    out = site.resolve(strict=False).require("PDN_DATA") / "validation" / "gates_calibration.json"
    write_json(out, result)
    print(f"wrote {out}: growth {result['growth_max_abs_departure_first_three']:.4f}, "
          f"hmf medians {result['hmf_median_range_where_applied']}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
