"""Write the suite of the cancellation test C8 of the feasibility study at 480 Mpc/h.

    python tools/make_c8_suite.py <out.yaml> [box] [n_coarse]

Does the resolution deficit at 20 particles cancel between cosmologies?  At Planck (c00) and at the four axial
points that move the mass function most (c01, c02: Omega_m at the lower and upper face; c09, c10: A_s), a coarse
box of n^3 particles and a fine one of (4 n)^3 in the same volume, with the same seed and fixed amplitudes, so that
the fine box has 1 280 particles where the coarse one has 20.  The test is
D_c(M) = [n_coarse / n_fine]_c / [n_coarse / n_fine]_Planck at 20-50 particles of the coarse box.
The cosmologies, seed, timestep and initial conditions are those of suite/suite.yaml; the outputs are the nine
of the feasibility study (scripts/69: a = 0.02, 1/6, 0.2, 0.25, 1/3, 0.5, 2/3, 0.80122, 1), the nearest of the
suite's; no light-cone and no catalogue is kept, the products only.
"""

import sys

import numpy as np

from prod_dmo_nbody.io.atomic import write_text
from prod_dmo_nbody.suite import spec

A_OUT = (0.02, 1 / 6, 0.2, 0.25, 1 / 3, 0.5, 2 / 3, 0.80122, 1.0)
COSMOLOGIES = ("c00", "c01", "c02", "c09", "c10")


def main(argv):
    out, box = argv[1], float(argv[2]) if len(argv) > 2 else 480.0
    n = int(argv[3]) if len(argv) > 3 else 187
    base = spec.load(spec.DEFAULT_PATH)
    a = np.array(base["outputs"]["a"])
    keep = sorted({int(np.argmin(np.abs(a - x))) for x in A_OUT})
    suites = [spec.test_suite(base, boxes=((box, n), (box, 4 * n)), cosmology=c) for c in COSMOLOGIES]
    runs = [r for x in suites for r in x["runs"]]
    s = suites[0]
    s["sources"] = {"c8": {"base": "suite/suite.yaml", "box": box, "n_coarse": n, "n_fine": 4 * n,
                           "cosmologies": list(COSMOLOGIES), "outputs": [float(a[i]) for i in keep]}}
    s["outputs"] = dict(s["outputs"], n=len(keep), a=[float(a[i]) for i in keep])
    s["policies"] = dict(base["policies"], lightcone=dict(base["policies"]["lightcone"], enabled="none"))
    s["cosmologies"] = [x["cosmologies"][0] for x in suites]
    s["runs"] = []
    for r in runs:
        s["runs"].append(dict(r, stage="planck" if r["cosmology"] == "c00" else "axial", catalogues="none",
                              lightcone=False, priority=len(s["runs"])))
    s["totals"] = spec.totals(s["runs"])
    write_text(out, spec.dumps(s))
    print(f"wrote {out}: {len(s['runs'])} runs, outputs {s['outputs']['a']}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
