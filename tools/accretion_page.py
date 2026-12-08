"""Write docs/validation/accretion.{json,md} and its figures: the accretion rates of laptop runs (CHK16).

    python tools/accretion_page.py <data dir>:<suite.yaml>:<run id> [<data dir>:<suite.yaml>:<run id> ...]

For each run, which kept its catalogues and merger trees, computes the accretion groups of every output from the
catalogues (prod_dmo_nbody.analysis.accretion.from_catalogues) and compares:

* the main progenitors with those of consistent-trees (the hlists);
* the rate over one output interval with consistent-trees' Acc_Rate_Inst;
* the median of Gamma_dyn with the model of Bera & Diemer (2026) in Colossus (bera26), at the cosmology of the run;
* for a run whose product files hold the groups, these groups with those of the catalogues, and their cost.

Every number the page quotes is written into the JSON.
"""

import json
import sys
import time
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from prod_dmo_nbody.analysis import accretion  # noqa: E402
from prod_dmo_nbody.io import rockstar, store  # noqa: E402
from prod_dmo_nbody.io.atomic import write_json, write_text  # noqa: E402
from prod_dmo_nbody.ledger import Ledger  # noqa: E402
from prod_dmo_nbody.suite import spec  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "validation"
Z_SHOW = (0.0, 0.5, 1.0, 2.0)
N_AVERAGE = 10
"""Outputs averaged for the rate over one interval: the one at the redshift shown and the nine before."""
MIN_HALOES = 60
"""Fewest haloes of a mass bin of Gamma_dyn shown (Bera & Diemer 2026, Sec. 2.3)."""
MIN_HALOES_RATE = 500
"""Fewest haloes, summed over the outputs averaged, of a mass bin of the rate over one interval."""
RANGES = ((20, 50), (50, 100), (100, 300), (300, 1000), (1000, np.inf))
"""Ranges of particles per halo of the tables."""
BLUE, ORANGE, AQUA, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#0b0b0b", "#8a8984"
EDGES = accretion.MASS_EDGES
CENTRES = np.sqrt(EDGES[:-1] * EDGES[1:])


class Run:
    """One run with kept catalogues: its cosmology, geometry, catalogues, hlists and accretion groups."""

    def __init__(self, data, suite_path, run_id):
        self.id, self.data = run_id, Path(data)
        suite = spec.load(suite_path)
        entry = spec.run(suite, run_id)
        self.cosmo = next(c for c in suite["cosmologies"] if c["id"] == entry["cosmology"])
        g = next(x for x in suite["geometries"] if x["name"] == entry["geometry"])
        self.box, self.n, self.mp = float(g["box"]), int(g["N"]), float(entry["particle_mass"])
        self.dir = self.data / "runs" / run_id
        self.catalogues = accretion.catalogue_outputs(self.dir / "catalogues")
        self.hlists = sorted((float(p.name[6:-8]), p) for p in (self.dir / "catalogues" / "hlists").glob(
            "hlist_*.list.gz"))
        t0 = time.time()
        self.a, self.groups, self.info = {}, {}, {}
        for k, a, groups, info in accretion.from_catalogues(
                self.dir / "catalogues", box=self.box, omega_m=self.cosmo["omega_m"], h=self.cosmo["h"],
                particle_mass=self.mp):
            self.a[k], self.groups[k], self.info[k] = a, {g.path: g for g in groups}, info
        self.wall_s = time.time() - t0
        self.label = f"{self.box:g} Mpc/h, ${self.n}^3$"

    def at(self, z):
        """Return the output closest to redshift `z`."""
        return min(self.a, key=lambda k: abs(1.0 / self.a[k] - 1.0 - z))

    def hlist(self, k):
        """Return the hlist of output `k`: the one whose scale factor is closest."""
        a, path = min(self.hlists, key=lambda x: abs(x[0] - self.a[k]))
        if abs(a - self.a[k]) > 2e-5:
            raise FileNotFoundError(f"{self.id}: no hlist at a = {self.a[k]:.5f}")
        return path


def col(group, name):
    return group.data[name].data


def particles(run, lo, hi, m):
    return (m >= lo * run.mp) & (m < hi * run.mp)


def links(run, k):
    """Return, per range of particles of M_200m, the share of the distinct haloes of output `k` with a progenitor
    and with a distinct one."""
    g = run.groups[k]["accretion/200m"]
    n, none, sub = col(g, "n_halos_final"), col(g, "n_no_progenitor"), col(g, "n_sub_progenitor")
    rows = []
    for lo, hi in RANGES:
        s = particles(run, lo, hi, CENTRES)
        tot = int(n[s].sum() + none[s].sum() + sub[s].sum())
        if tot:
            rows.append({"particles": [lo, None if np.isinf(hi) else hi], "haloes": tot,
                         "with_progenitor": 1.0 - none[s].sum() / tot,
                         "progenitor_distinct": float(n[s].sum() / max(n[s].sum() + sub[s].sum(), 1))})
    return rows


def against_trees(run, k):
    """Return how the main progenitors of the distinct haloes of output `k` compare with consistent-trees'."""
    now = rockstar.read(run.hlist(k), ("id", "upid", "phantom", "Orig_halo_ID", "Mvir"))
    before = rockstar.read(run.hlist(k - 1), ("desc_id", "mmp?", "phantom", "Orig_halo_ID"))
    main = before["mmp?"] == 1
    order = np.argsort(before["desc_id"][main])
    desc, orig, phantom = (before[c][main][order] for c in ("desc_id", "Orig_halo_ID", "phantom"))
    sel = (now["upid"] == -1) & (now["phantom"] == 0) & (now["Orig_halo_ID"] >= 0)
    pos = np.minimum(np.searchsorted(desc, now["id"][sel]), max(len(desc) - 1, 0))
    found = desc[pos] == now["id"][sel]
    trees = np.where(found & (phantom[pos] == 0), orig[pos], -1).astype(np.int64)
    trees_phantom = found & (phantom[pos] > 0)
    prev = rockstar.read(run.catalogues[k - 1], ("ID", "DescID", "Mvir"))
    ids = now["Orig_halo_ID"][sel].astype(np.int64)
    prog = accretion.main_progenitors(prev["DescID"], prev["Mvir"], ids)
    mine = np.where(prog >= 0, prev["ID"][np.maximum(prog, 0)], -1).astype(np.int64)
    rows = []
    for lo, hi in ((20, 100), (100, 1000), (1000, np.inf)):
        s = particles(run, lo, hi, now["Mvir"][sel])
        both = s & (mine >= 0) & (trees >= 0)
        if s.sum():
            rows.append({"particles": [lo, None if np.isinf(hi) else hi], "haloes": int(s.sum()),
                         "both": int(both.sum()), "agree": float((mine[both] == trees[both]).mean()),
                         "trees_phantom": float(trees_phantom[s].mean()),
                         "trees_only": float(((mine < 0) & (trees >= 0))[s].mean()),
                         "links_only": float(((mine >= 0) & (trees < 0) & ~trees_phantom)[s].mean())})
    return rows


def interval(run, k, mdef="vir"):
    """Return Gamma over one output interval per mass bin, averaged over the N_AVERAGE outputs up to `k`, in the
    three binnings, and consistent-trees' from Acc_Rate_Inst over the same outputs."""
    ks = [j for j in range(k - N_AVERAGE + 1, k + 1) if f"accretion/{mdef}" in run.groups.get(j, {})]
    nb = len(CENTRES)
    s = {key: np.zeros(nb) for key in ("n", "dlnm", "var", "dlna", "nf", "dlnmf", "dlnaf", "ni", "dlnmi", "dlnai",
                                       "nt", "rate", "mass", "dlnat")}
    for j in ks:
        g = run.groups[j][f"accretion/{mdef}"]
        dlna = g.attrs["dlna"]
        for n_key, m_key, tag in (("n_halos", "mean_dlnm", ""), ("n_halos_final", "mean_dlnm_final", "f"),
                                  ("n_halos_initial", "mean_dlnm_initial", "i")):
            n = col(g, n_key).astype(float)
            s["n" + tag] += n
            s["dlnm" + tag] += n * np.nan_to_num(col(g, m_key))
            s["dlna" + tag] += n * dlna
        n = col(g, "n_halos").astype(float)
        s["var"] += n * np.nan_to_num(col(g, "sigma_dlnm")) ** 2
        t = rockstar.read(run.hlist(j), ("upid", "phantom", "Mvir", "Acc_Rate_Inst"))
        sel = (t["upid"] == -1) & (t["phantom"] == 0)
        w = np.digitize(t["Mvir"][sel], EDGES) - 1
        ok = (w >= 0) & (w < nb)
        cnt = np.bincount(w[ok], minlength=nb)
        s["nt"] += cnt
        s["rate"] += np.bincount(w[ok], weights=t["Acc_Rate_Inst"][sel][ok], minlength=nb) * 1e9 * g.attrs["dt_gyr"]
        s["mass"] += np.bincount(w[ok], weights=t["Mvir"][sel][ok], minlength=nb)
        s["dlnat"] += cnt * dlna
    with np.errstate(invalid="ignore", divide="ignore"):
        out = {"outputs": [ks[0], ks[-1]], "mass": CENTRES.tolist(), "n": s["n"].tolist(),
               "gamma": (s["dlnm"] / s["dlna"]).tolist(), "gamma_err": (np.sqrt(s["var"]) / s["dlna"]).tolist(),
               "gamma_final": (s["dlnmf"] / s["dlnaf"]).tolist(), "n_final": s["nf"].tolist(),
               "gamma_initial": (s["dlnmi"] / s["dlnai"]).tolist(), "n_initial": s["ni"].tolist(),
               "gamma_trees": (s["rate"] / s["mass"] / (s["dlnat"] / s["nt"])).tolist(), "n_trees": s["nt"].tolist()}
    return out


def median_of(counts, edges=accretion.GAMMA_EDGES):
    """Return the median of each row of a histogram, linear inside its bin; NaN for an empty row."""
    c = np.cumsum(counts, axis=1)
    out = np.full(len(counts), np.nan)
    for b in np.flatnonzero(c[:, -1] > 0):
        half = 0.5 * c[b, -1]
        i = int(np.searchsorted(c[b], half))
        lo = c[b, i - 1] if i else 0
        out[b] = edges[i] + (half - lo) / (c[b, i] - lo) * (edges[i + 1] - edges[i])
    return out


def model(run):
    """Return Gamma_dyn(M_200m, z) of Bera & Diemer (2026) at the cosmology of the run, from Colossus."""
    from colossus.cosmology import cosmology as cc
    from colossus.halo import accretion_history

    c = run.cosmo
    cc.setCosmology(c["id"], params={"flat": True, "H0": 100.0 * c["h"], "Om0": c["omega_m"], "Ob0": c["omega_b"],
                                     "sigma8": c["sigma8"], "ns": c["n_s"]})
    return lambda m, z: accretion_history.massAccretionRate(np.asarray(m, float), z, model="bera26")


def dyn(run, k, gamma_model):
    """Return the median of Gamma_dyn per mass bin of output `k`, with and without the cut on the progenitor, and
    the model at the mean mass of each bin."""
    g = run.groups[k]["accretion_dyn/200m"]
    z = 1.0 / run.a[k] - 1.0
    n = col(g, "n_halos")
    s = n >= MIN_HALOES
    m = col(g, "mean_mass")[s]
    n_min = col(g, "counts_min").sum(axis=1)
    med_min = np.where(n_min >= MIN_HALOES, median_of(col(g, "counts_min")), np.nan)[s]
    return {"z": z, "output_previous": g.attrs["output_previous"], "lag_over_t_dyn": g.attrs["lag_over_t_dyn"],
            "mass": m.tolist(), "particles": (m / run.mp).tolist(), "n": n[s].tolist(),
            "median": col(g, "gamma50")[s].tolist(),
            "median_err": (1.2533 * col(g, "sigma_gamma")[s] / np.sqrt(n[s])).tolist(),
            "p16": col(g, "gamma16")[s].tolist(), "p84": col(g, "gamma84")[s].tolist(),
            "sigma": col(g, "sigma_gamma")[s].tolist(), "median_min": med_min.tolist(),
            "below_min": (col(g, "n_below_min")[s] / n[s]).tolist(), "model": gamma_model(m, z).tolist(),
            "haloes": int(n.sum()), "no_progenitor": int(col(g, "n_no_progenitor").sum()),
            "sub_progenitor": int(col(g, "n_sub_progenitor").sum())}


def summary(run, rows):
    """Return, per range of particles, the weighted mean of median / model - 1 over the bins and redshifts."""
    out = []
    for lo, hi in ((50, 100), (100, 300), (300, np.inf)):
        r, r_min, w = [], [], []
        for d in rows:
            p = np.array(d["particles"])
            s = (p >= lo) & (p < hi)
            mod = np.array(d["model"])[s]
            r += (np.array(d["median"])[s] / mod - 1.0).tolist()
            r_min += (np.array(d["median_min"])[s] / mod - 1.0).tolist()
            w += ((mod / np.array(d["median_err"])[s]) ** 2).tolist()
        if r:
            r, r_min, w = np.array(r), np.array(r_min), np.array(w)
            ok = np.isfinite(r_min)
            out.append({"particles": [lo, None if np.isinf(hi) else hi], "bins": len(r),
                        "mean": float(np.average(r, weights=w)), "err": float(1.0 / np.sqrt(w.sum())),
                        "rms": float(np.sqrt(np.mean(r**2))),
                        "mean_min": float(np.average(r_min[ok], weights=w[ok])) if ok.any() else None})
    return out


def scatter(run, k):
    """Return, per range of particles of M_200m at output `k`, the scatter of Gamma over one interval and over one
    crossing time."""
    g, d = run.groups[k]["accretion/200m"], run.groups[k]["accretion_dyn/200m"]
    rows = []
    for lo, hi in RANGES[1:]:
        s = particles(run, lo, hi, CENTRES)
        n, nd = col(g, "n_halos")[s].astype(float), col(d, "n_halos")[s].astype(float)
        if n.sum() > 1 and nd.sum() > 1:
            with np.errstate(invalid="ignore"):
                one = np.sqrt(np.nansum(n * col(g, "sigma_dlnm")[s] ** 2) / n.sum()) / g.attrs["dlna"]
                long = np.sqrt(np.nansum(nd * col(d, "sigma_gamma")[s] ** 2) / nd.sum())
            rows.append({"particles": [lo, None if np.isinf(hi) else hi], "interval": float(one),
                         "crossing_time": float(long)})
    return rows


def pipeline(run):
    """Return what the stage wrote for a run whose product files hold the groups: how many outputs equal those of
    the catalogues, the resets, the time and the sizes; None for a run without the groups."""
    recs = Ledger(run.data / "ledger").outputs(run.id, "done")
    if not any("accretion_state_bytes" in r["info"] for r in recs.values()):
        return None
    same = differ = 0
    size = []
    for k, groups in run.groups.items():
        path = run.dir / "products" / f"out_{k:03d}.h5"
        mine = {g.path: g for g in store.read(path)[1] if g.path.startswith("accretion")}
        ok = set(mine) == set(groups) and all(accretion.same_group(mine[p], g) for p, g in groups.items())
        same, differ = same + ok, differ + (not ok)
        with h5py.File(path, "r") as f:
            size.append(sum(d.size * d.dtype.itemsize for name in ("accretion", "accretion_dyn") if name in f
                            for d in _datasets(f[name])) / path.stat().st_size)
    wall = [r["info"]["accretion_wall_s"] for r in recs.values() if "accretion_wall_s" in r["info"]]
    total = [r["info"]["wall_s"] for k, r in recs.items() if "accretion_wall_s" in r["info"]]
    last = max(run.catalogues)
    n_last = len(rockstar.read(run.catalogues[last], ("ID",))["ID"])
    state = recs[last]["info"]["accretion_state_bytes"]
    return {"outputs_same": int(same), "outputs_differ": int(differ),
            "resets": sum("accretion_history_reset" in r["info"] for r in recs.values()),
            "wall_s_median": float(np.median(wall)), "wall_s_max": float(np.max(wall)),
            "share_of_analysis": float(np.sum(wall) / np.sum(total)),
            "state_bytes_last": int(state), "haloes_last": int(n_last), "state_bytes_per_halo": state / n_last,
            "share_of_product_bytes_max": float(np.max(size)),
            "code_version": str(h5py.File(run.dir / "products" / f"out_{last:03d}.h5", "r").attrs["code_version"])}


def _datasets(group):
    out = []
    group.visititems(lambda _, obj: out.append(obj) if isinstance(obj, h5py.Dataset) else None)
    return out


def measure(run):
    gamma_model = model(run)
    ks = {z: run.at(z) for z in Z_SHOW}
    rec = {"run": run.id, "box": run.box, "N": run.n, "particle_mass": run.mp, "cosmology": run.cosmo["id"],
           "outputs": len(run.catalogues), "from_catalogues_wall_s": run.wall_s,
           "first_dyn_output": min(k for k, g in run.groups.items() if "accretion_dyn/200m" in g),
           "largest_state_bytes": max(i["accretion_state_bytes"] for i in run.info.values()),
           "links": {f"{z:g}": links(run, k) for z, k in ks.items()},
           "against_trees": {f"{z:g}": against_trees(run, k) for z, k in ks.items()},
           "interval": {f"{z:g}": interval(run, k) for z, k in ks.items()},
           "dyn": {f"{z:g}": dyn(run, k, gamma_model) for z, k in ks.items()},
           "scatter": {f"{z:g}": scatter(run, k) for z, k in ks.items()},
           "pipeline": pipeline(run)}
    rec["first_dyn_z"] = 1.0 / run.a[rec["first_dyn_output"]] - 1.0
    rec["dyn_summary"] = summary(run, list(rec["dyn"].values()))
    return rec


def style(ax):
    ax.grid(True, color="0.9", lw=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def figure_dyn(runs, recs, out):
    fig, axes = plt.subplots(len(runs), len(Z_SHOW), figsize=(3.4 * len(Z_SHOW), 3.1 * len(runs)), sharex=True,
                             squeeze=False)
    for i, (run, rec) in enumerate(zip(runs, recs, strict=True)):
        for j, z in enumerate(Z_SHOW):
            ax, d = axes[i, j], rec["dyn"][f"{z:g}"]
            m = np.array(d["mass"])
            ax.plot(m, d["model"], color=INK, lw=2, label="Bera & Diemer (2026)")
            ax.errorbar(m, d["median"], d["median_err"], fmt="o", ms=5, lw=1, color=BLUE, mec="white", mew=0.8,
                        label="every distinct progenitor")
            ax.plot(m, d["median_min"], "s", ms=5, mfc="none", mec=ORANGE, mew=1.2,
                    label="progenitor above 50 particles")
            ax.axvline(100 * run.mp, color=MUTED, lw=0.8, ls=":")
            ax.set_xscale("log")
            ax.set_title(f"{run.label}, z = {d['z']:.2f}", fontsize=9)
            style(ax)
            if j == 0:
                ax.set_ylabel(r"median $\Gamma_{\rm dyn}$")
            if i == len(runs) - 1:
                ax.set_xlabel(r"$M_{\rm 200m}$ [$h^{-1}M_\odot$]")
    return save(fig, out, "gamma_dyn", axes[0, 0])


def figure_interval(runs, recs, out):
    fig, axes = plt.subplots(len(runs), len(Z_SHOW), figsize=(3.4 * len(Z_SHOW), 3.1 * len(runs)), sharex=True,
                             squeeze=False)
    for i, (run, rec) in enumerate(zip(runs, recs, strict=True)):
        for j, z in enumerate(Z_SHOW):
            ax, d = axes[i, j], rec["interval"][f"{z:g}"]
            m = np.array(d["mass"])
            for key, n_key, c, mk, lab in (
                    ("gamma_final", "n_final", ORANGE, "^", "bins of the mass at the output"),
                    ("gamma_initial", "n_initial", AQUA, "v", "bins of the mass before"),
                    ("gamma_trees", "n_trees", INK, "s", "consistent-trees (Acc_Rate_Inst)")):
                s = np.array(d[n_key]) >= MIN_HALOES_RATE
                ax.plot(m[s], np.array(d[key])[s], mk, ms=4, mfc="none", mec=c, mew=1.1, label=lab)
            s = np.array(d["n"]) >= MIN_HALOES_RATE
            ax.errorbar(m[s], np.array(d["gamma"])[s], np.array(d["gamma_err"])[s], fmt="o", ms=5, lw=1, color=BLUE,
                        mec="white", mew=0.8, label="bins of the midpoint mass (the product)")
            ax.axvline(100 * run.mp, color=MUTED, lw=0.8, ls=":")
            ax.axhline(0.0, color=MUTED, lw=0.8)
            ax.set_xscale("log")
            ax.set_xlim(20 * run.mp, None)
            ax.set_ylim(-0.5, 4.5)
            ax.set_title(f"{run.label}, z = {1.0 / run.a[d['outputs'][1]] - 1.0:.2f}", fontsize=9)
            style(ax)
            if j == 0:
                ax.set_ylabel(r"$\Delta\ln M_{\rm vir}/\Delta\ln a$, one interval")
            if i == len(runs) - 1:
                ax.set_xlabel(r"$M_{\rm vir}$ [$h^{-1}M_\odot$]")
    return save(fig, out, "interval", axes[0, 0])


def save(fig, out, name, legend_of):
    """Write the figure with the legend of the axes `legend_of` in one row above the panels."""
    handles, labels = legend_of.get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0, 1, 1.0 - 0.28 / fig.get_figheight()))
    fig.legend(handles, labels, loc="upper center", ncol=len(labels), fontsize=8, frameon=False)
    fig.savefig(out / f"{name}.png", dpi=110)
    plt.close(fig)
    return f"{out.name}/{name}.png"


def rng(p):
    return f"{p[0]}–{p[1]}" if p[1] else f"≥ {p[0]}"


def page(runs, recs, figs):
    r0 = recs[0]
    lines = ["# Accretion rates of the haloes (CHK16)", "",
             "This page tests the two accretion products of every output, `accretion/<mdef>` and "
             "`accretion_dyn/200m` ([Product files](../products.md)), on runs of this package on a laptop that kept "
             "their catalogues and merger trees.",
             "`tools/accretion_page.py` writes this page and its figures, and every number quoted is in "
             "`docs/validation/accretion.json`.", "",
             "| Run | Box [Mpc/h] | Particles | Particle mass [Msun/h] | Outputs with haloes | First output with "
             "$\\Gamma_{\\rm dyn}$ |", "|---|---|---|---|---|---|"]
    for r in recs:
        lines.append(f"| `{r['run']}` | {r['box']:g} | ${r['N']}^3$ | {r['particle_mass']:.3g} | {r['outputs']} | "
                     f"{r['first_dyn_output']} ($z = {r['first_dyn_z']:.2f}$) |")
    lines += ["", "## Links to the output before", "",
              "The main progenitor of a halo is the most massive halo of the output before whose descendant, in "
              "Rockstar's catalogue, is the halo.",
              f"The table gives, for the distinct haloes of `{r0['run']}`, the share with a progenitor and the share "
              "of these progenitors that are distinct, per range of particles of $M_{\\rm 200m}$.", "",
              "| $z$ | Particles | Haloes | With a progenitor | Progenitor distinct |", "|---|---|---|---|---|"]
    for z, rows in r0["links"].items():
        for row in rows:
            lines.append(f"| {float(z):g} | {rng(row['particles'])} | {row['haloes']} | "
                         f"{100 * row['with_progenitor']:.1f}% | {100 * row['progenitor_distinct']:.1f}% |")
    lines += ["", "## Main progenitors against consistent-trees", "",
              "consistent-trees builds the merger trees of the same catalogues and marks the most massive progenitor "
              "of every halo.",
              "The table compares it with the main progenitor of the links, for the distinct haloes of each output; "
              "a phantom is a halo that consistent-trees adds where Rockstar lost one.", "",
              "| Run | $z$ | Particles ($M_{\\rm vir}$) | Haloes | Same progenitor | Phantom in the trees | "
              "In the trees only | In the links only |", "|---|---|---|---|---|---|---|---|"]
    for r in recs:
        for z, rows in r["against_trees"].items():
            for row in rows:
                lines.append(f"| `{r['run']}` | {float(z):g} | {rng(row['particles'])} | {row['haloes']} | "
                             f"{100 * row['agree']:.2f}% | {100 * row['trees_phantom']:.2f}% | "
                             f"{100 * row['trees_only']:.2f}% | {100 * row['links_only']:.2f}% |")
    lines += ["", "## The rate over one crossing time", "", f"![gamma_dyn]({figs['dyn']})", "",
              "Median of $\\Gamma_{\\rm dyn} = \\Delta\\ln M_{\\rm 200m}/\\Delta\\ln a$ over one crossing time, per "
              f"bin of 0.1 dex with at least {MIN_HALOES} haloes, with the error $1.25\\,\\sigma/\\sqrt{{N}}$ of a "
              "median.",
              "The line is the model of Bera & Diemer (2026) in Colossus (`bera26`) at the cosmology of the run, "
              "evaluated at the mean mass of each bin.",
              "Filled circles are the product, with every distinct progenitor; open squares keep the haloes whose "
              "progenitor has at least 50 particles, the cut of Bera & Diemer.",
              "The dotted line marks 100 particles.", "",
              "| Run | Particles | Bins | Median / model − 1, every progenitor | rms | Median / model − 1, progenitor "
              "above 50 particles |", "|---|---|---|---|---|---|"]
    for r in recs:
        for row in r["dyn_summary"]:
            cut = "–" if row["mean_min"] is None else f"{100 * row['mean_min']:+.1f}%"
            lines.append(f"| `{r['run']}` | {rng(row['particles'])} | {row['bins']} | "
                         f"{100 * row['mean']:+.1f} ± {100 * row['err']:.1f}% | {100 * row['rms']:.1f}% | {cut} |")
    lines += ["", f"The means are weighted by the errors of the medians, over the bins of $z = "
              f"{', '.join(f'{z:g}' for z in Z_SHOW)}$."]
    d0 = r0["dyn"]["0"]
    lines += [f"At $z = 0$, {d0['haloes']} distinct haloes of `{r0['run']}` above 50 particles have a distinct "
              f"progenitor one crossing time before (output {d0['output_previous']}, "
              f"{d0['lag_over_t_dyn']:.3f} crossing times), {d0['no_progenitor']} have a main branch that ends "
              f"before, and {d0['sub_progenitor']} have a subhalo as progenitor.", "",
              "## The rate over one output interval", "", f"![interval]({figs['interval']})", "",
              "$\\Gamma = \\Delta\\ln M_{\\rm vir}/\\Delta\\ln a$ between consecutive outputs, per bin of 0.1 dex, "
              f"averaged over the {N_AVERAGE} outputs up to the redshift shown; bins with at least "
              f"{MIN_HALOES_RATE} haloes summed over these outputs.",
              "Filled circles are the product, in bins of the midpoint mass, with the error of the mean.",
              "Open triangles are the same haloes in bins of the mass at the output and of the mass before.",
              "Squares are consistent-trees: the mean of `Acc_Rate_Inst` over the mean $M_{\\rm vir}$ of the distinct "
              "haloes of its hlists, in bins of its mass.",
              "The dotted line marks 100 particles, and the mass axis starts at 20.", "",
              "| Run | $z$ | Particles | $\\Gamma$, midpoint mass | $\\Gamma$, mass at the output | $\\Gamma$, mass "
              "before | $\\Gamma$, consistent-trees |", "|---|---|---|---|---|---|---|"]
    for run, r in zip(runs, recs, strict=True):
        for z, d in r["interval"].items():
            m = np.array(d["mass"])
            for lo, hi in RANGES[1:]:
                s = particles(run, lo, hi, m)
                if np.array(d["n"])[s].sum() < MIN_HALOES_RATE:
                    continue
                cells = []
                for key, n_key in (("gamma", "n"), ("gamma_final", "n_final"), ("gamma_initial", "n_initial"),
                                   ("gamma_trees", "n_trees")):
                    w = np.array(d[n_key])[s]
                    cells.append(f"{np.nansum(w * np.nan_to_num(np.array(d[key])[s])) / w.sum():.2f}")
                lines.append(f"| `{r['run']}` | {float(z):g} | {rng([lo, None if np.isinf(hi) else hi])} | "
                             + " | ".join(cells) + " |")
    lines += ["", "## Scatter", "",
              "The scatter of $\\Gamma$ over one output interval is that of the masses; over one crossing time it is "
              "that of the accretion.", "",
              "| Run | $z$ | Particles ($M_{\\rm 200m}$) | Scatter of $\\Gamma$, one interval | Scatter of "
              "$\\Gamma_{\\rm dyn}$ |", "|---|---|---|---|---|"]
    for r in recs:
        for z in ("0", "1"):
            for row in r["scatter"][z]:
                lines.append(f"| `{r['run']}` | {z} | {rng(row['particles'])} | {row['interval']:.2f} | "
                             f"{row['crossing_time']:.2f} |")
    piped = [r for r in recs if r["pipeline"]]
    if piped:
        lines += ["", "## The groups written by the nbody stage", "",
                  "| Run | Outputs equal to the catalogues' | Outputs that differ | Histories started again | "
                  "Time per output [s], median (max) | Share of the analysis | State per halo [bytes] | Largest share "
                  "of a product file |", "|---|---|---|---|---|---|---|---|"]
        for r in piped:
            p = r["pipeline"]
            lines.append(f"| `{r['run']}` | {p['outputs_same']} | {p['outputs_differ']} | {p['resets']} | "
                         f"{p['wall_s_median']:.2f} ({p['wall_s_max']:.2f}) | {100 * p['share_of_analysis']:.2f}% | "
                         f"{p['state_bytes_per_halo']:.0f} | {100 * p['share_of_product_bytes_max']:.2f}% |")
        lines += ["", f"Code of the product files: {piped[0]['pipeline']['code_version']}."]
    for r in recs:
        if not r["pipeline"]:
            lines += ["", f"The product files of `{r['run']}` predate the accretion groups: its numbers come from its "
                      f"kept catalogues, read in {r['from_catalogues_wall_s']:.0f} s for {r['outputs']} outputs."]
    lines += ["", "## Result", ""]
    for r in piped:
        p = r["pipeline"]
        lines.append(f"The accretion groups that the nbody stage wrote for `{r['run']}` equal those of its kept "
                     f"catalogues at {p['outputs_same']} of {p['outputs_same'] + p['outputs_differ']} outputs, and "
                     f"{'no history' if not p['resets'] else str(p['resets']) + ' histories'} started again.")
    worst = min(row["agree"] for r in recs for rows in r["against_trees"].values() for row in rows)
    lines.append(f"The main progenitors are those of consistent-trees for {100 * worst:.2f}% of the distinct haloes "
                 "or more, in every range of particles and at every redshift shown.")
    for r in recs:
        txt = ", ".join(f"{100 * row['mean']:+.1f} ± {100 * row['err']:.1f}% "
                        + (f"at {rng(row['particles'])} particles" if row["particles"][1] else
                           f"above {row['particles'][0]}") for row in r["dyn_summary"])
        lines.append(f"In `{r['run']}` the median of $\\Gamma_{{\\rm dyn}}$ departs from the model of Bera & Diemer "
                     f"(2026) by {txt}.")
    lines += ["The cut of 50 particles on the progenitor lowers the median below 300 particles, so the percentiles of "
              "the product keep every distinct progenitor.",
              "Over one output interval the mean growth depends on the binning below 300 particles, and the product "
              "stores the three binnings.",
              "These runs are at c00, in boxes of 100 and 200 Mpc/h, and hold at most "
              f"{max(r['largest_state_bytes'] for r in recs) / 1e6:.1f} MB of state: the other cosmologies and the "
              "memory of the state in the largest boxes are not tested here.", ""]
    return "\n".join(lines)


def main(argv):
    runs = [Run(*a.split(":", 2)) for a in argv[1:]]
    out = OUT / "accretion"
    out.mkdir(parents=True, exist_ok=True)
    recs = [measure(r) for r in runs]
    figs = {"dyn": figure_dyn(runs, recs, out), "interval": figure_interval(runs, recs, out)}
    write_json(OUT / "accretion.json", {"z": list(Z_SHOW), "n_average": N_AVERAGE, "min_haloes": MIN_HALOES,
                                        "min_haloes_rate": MIN_HALOES_RATE, "runs": recs})
    write_text(OUT / "accretion.md", page(runs, recs, figs))
    print(json.dumps({r["run"]: r["dyn_summary"] for r in recs}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
