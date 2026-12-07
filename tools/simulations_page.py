"""Write docs/simulations.{json,md}: the simulations run on Kraken and the products each one holds.

    python tools/simulations_page.py [<data>]

<data> is the copy of the cluster's $PDN_DATA that jobs/fetch.sh brings to the laptop (default $PDN_DATA/kraken-cpu).
The page reads the ledger, the manifests and the product files there through prod_dmo_nbody.inventory, and every
number it quotes is written into the JSON.
"""
import sys
from collections import defaultdict
from pathlib import Path

import h5py

from prod_dmo_nbody import inventory, site
from prod_dmo_nbody.io.atomic import write_json, write_text
from prod_dmo_nbody.suite import spec

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs"
SETS = {"suite": "frozen suite", "c8": "cancellation test C8", "cm": "c(M) set", "test": "test suite"}
OTHER = {"L0480_N0188": "c8", "L0480_N0752": "c8", "L0240_N0752": "cm"}
"""The geometries of the sets outside the frozen suite (docs/suite.md); any other geometry is a test suite."""
GB = 1e9


def set_of(row, suite_ids):
    """Return the key of the set of runs a row belongs to."""
    if row["run"] in suite_ids:
        return "suite"
    return OTHER.get(row["geometry"], "test")


def redshifts(data, row):
    """Return the redshift range of the product files of a run without ledger, from the files themselves."""
    files = sorted((Path(data) / "runs" / row["run"] / "products").glob("out_*.h5"))
    z = []
    for p in (files[0], files[-1]) if files else ():
        with h5py.File(p) as f:
            z.append(float(f.attrs["z"]))
    return (round(min(z), 3), round(max(z), 3)) if z else (None, None)


def groups(path):
    """Return the groups of a product file: its top-level groups, each with the names inside it."""
    with h5py.File(path) as f:
        return {k: sorted(f[k]) for k in sorted(f) if isinstance(f[k], h5py.Group)}


def build(data):
    data = Path(data)
    suite_ids = {r["id"] for r in spec.load()["runs"]}
    rows = []
    for r in inventory.inventory(data):
        r["set"] = set_of(r, suite_ids)
        if r["z_min"] is None and r["product_files"]:
            r["z_min"], r["z_max"] = redshifts(data, r)
        rows.append(r)
    rows = [r for r in rows if r["set"] != "test"]
    by = defaultdict(list)
    for r in rows:
        by[(r["set"], r["geometry"], r["code"])].append(r)
    sets = []
    order = list(SETS)
    for (key, geometry, code), rs in sorted(by.items(), key=lambda kv: (order.index(kv[0][0]), kv[0][1], kv[0][2])):
        kept = {d: sum(r["kept"][d]["bytes"] for r in rs if r["kept"]) for d in inventory.KEPT}
        sets.append({"set": key, "geometry": geometry, "code": code, "box": rs[0]["box"], "n": rs[0]["n"],
                     "runs": len(rs), "runs_done": sum(r["state"] == "done" for r in rs),
                     "cosmologies": sorted({r["cosmology"] for r in rs}),
                     "outputs_done": sum(max(r["outputs_done"], r["product_files"]) for r in rs),
                     "product_files": sum(r["product_files"] for r in rs),
                     "z_min": min((r["z_min"] for r in rs if r["z_min"] is not None), default=None),
                     "kept_bytes": kept})
    example = next((r for r in rows if r["state"] == "done" and r["set"] == "suite" and r["code"] == "GADGET-4"), None)
    grp = {}
    if example:
        files = sorted((data / "runs" / example["run"] / "products").glob("out_*.h5"))
        grp = {"file": f"{example['run']}/products/{files[-1].name}", "groups": groups(files[-1])}
    releases = sorted(p.name for p in (data / "releases").iterdir()) if (data / "releases").is_dir() else []
    times = [r["last_record"] for r in rows if r["last_record"]]
    return {"host": data.name, "time": max(times) if times else None, "sets": sets, "runs": rows,
            "product_groups": grp, "releases": releases}


def gb(x):
    return f"{x / GB:.2f}" if x else "–"


def num(n):
    """Return an integer as text, with a space between the thousands."""
    return f"{n:,}".replace(",", " ")


def word(r):
    """Return the state of a run in one word; a run with product files and neither ledger nor manifest is under way."""
    return "under way" if r["state"] == "pending" and r["product_files"] else r["state"]


def cosmologies(ids):
    """Return a list of cosmologies as text: one range when they are consecutive, else their number and bounds."""
    if len(ids) == 1:
        return ids[0]
    n = [int(c[1:]) for c in ids]
    if n == list(range(n[0], n[-1] + 1)):
        return f"{ids[0]}–{ids[-1]} ({len(ids)})"
    return f"{len(ids)} of {ids[0]}–{ids[-1]}"


def notes(r):
    out = []
    if r["gaps"]:
        out.append("no product at output" + ("s " if len(r["gaps"]) > 1 else " ") + ", ".join(map(str, r["gaps"])))
    if r["unlinked"] and r["kept"] and r["kept"]["catalogues"]["files"]:
        out.append("merger trees from output " + str(max(r["unlinked"])))
    if r["kept"] and r["kept"]["products"]["files"] > r["product_files"]:
        n = r["kept"]["products"]["files"] - r["product_files"]
        out.append(f"{n} product file" + ("s" if n > 1 else "") + " on Kraken only")
    if r["mnu_ev"] is not None and r["code"] == "PKDGRAV3":
        out.append(f"Σmν = {r['mnu_ev']:g} eV")
    return "; ".join(out) or "–"


def page(res):
    a = [].append
    lines = a.__self__
    host = res["host"]
    a("# Simulations run and products available")
    a("")
    a(f"This page lists the simulations run on Kraken and what each one holds, as fetched to the laptop from `{host}`"
      f" with the last ledger record at {res['time'].replace('T', ' ')}.")
    a("`tools/simulations_page.py` writes it from the ledger, the manifests and the product files, and every number"
      " quoted is in `docs/simulations.json`.")
    a("[Status of the runs on Kraken](status.md) gives the runs under way and the queue, and"
      " [Explorations](explorations/index.md) the runs made on a laptop.")
    a("")
    a("## Sets of runs")
    a("")
    n_runs, n_done = sum(s["runs"] for s in res["sets"]), sum(s["runs_done"] for s in res["sets"])
    n_files = sum(s["product_files"] for s in res["sets"])
    a(f"The data directory holds {n_runs} runs, of which {n_done} are done, and {num(n_files)} product files.")
    a("A run is done once its finalise stage is done.")
    a("The sizes are those of the files kept on Kraken, from the manifest that finalise writes.")
    a("")
    a("| Set | Box (Mpc/h) | Particles | Code | Cosmologies | Runs done | Product files | Lowest $z$ | Products (GB)"
      " | Catalogues (GB) | Light-cone (GB) |")
    a("|---|---|---|---|---|---|---|---|---|---|---|")
    for s in res["sets"]:
        k = s["kept_bytes"]
        z = "–" if s["z_min"] is None else f"{s['z_min']:g}"
        a(f"| {SETS[s['set']]} | {num(s['box'])} | ${s['n']}^3$ | {s['code']} | {cosmologies(s['cosmologies'])}"
          f" | {s['runs_done']} of {s['runs']} | {num(s['product_files'])} | {z} | {gb(k['products'])}"
          f" | {gb(k['catalogues'])} | {gb(k['lightcone'])} |")
    a("")
    a("[The suite](suite.md) defines the sets.")
    a("")
    a("## Products of an output")
    a("")
    g = res["product_groups"]
    if g:
        a(f"Each product file holds the groups below, read from `{g['file']}`.")
        a("[Product files](products.md) gives the datasets of each group with their units.")
        a("")
        a("| Group | Content |")
        a("|---|---|")
        for k, v in g["groups"].items():
            a(f"| `{k}` | " + ", ".join(f"`{x}`" for x in v) + " |")
        a("")
        a("The copies on the laptop come without the Fourier modes (`spectra/modes`, `halostats/modes`), which stay"
          " in the files on Kraken.")
    a("")
    a("## Where the files are")
    a("")
    a("| Files | On Kraken | On the laptop, after `jobs/fetch.sh` |")
    a("|---|---|---|")
    a(f"| product files | `$PDN_DATA/runs/<run>/products/out_<NNN>.h5` | `$PDN_DATA/{host}/runs/<run>/products/` |")
    a("| halo catalogues and merger trees | `$PDN_DATA/runs/<run>/catalogues/`"
      f" | `$PDN_DATA/{host}/runs/<run>/catalogues/` |")
    a("| light-cone shells | `$PDN_DATA/runs/<run>/lightcone/` | with `jobs/fetch.sh --lightcone <run>` |")
    a(f"| ledger | `$PDN_DATA/ledger/<run>/` | `$PDN_DATA/{host}/ledger/<run>/` |")
    a("")
    if res["releases"]:
        a("The releases built are " + ", ".join(f"`{r}`" for r in res["releases"])
          + " ([Using the outputs](using_outputs.md)).")
    else:
        a("No release is built yet, so the products are read file by file ([Product files](products.md),"
          " *Reading a file*).")
    for key, title in SETS.items():
        rs = [r for r in res["runs"] if r["set"] == key]
        if not rs:
            continue
        a("")
        a(f"## Runs of the {title}")
        a("")
        a("| Run | State | Outputs done | Product files on the laptop | $z$ of the products | Catalogues | Light-cone"
          " shells | Kept on Kraken (GB) | Notes |")
        a("|---|---|---|---|---|---|---|---|---|")
        for r in rs:
            k = r["kept"]
            z = "–" if r["z_min"] is None else f"{r['z_max']:g} to {r['z_min']:g}"
            outputs = r["outputs_done"] if r["outputs"] else "–"
            cat = k["catalogues"]["files"] if k else r["catalogues"]
            total = gb(sum(v["bytes"] for v in k.values())) if k else "–"
            shells = "–" if r["shells"] is None else r["shells"]
            a(f"| `{r['run']}` | {word(r)} | {outputs} | {r['product_files']} | {z} | {cat or '–'} | {shells}"
              f" | {total} | {notes(r)} |")
    a("")
    a("The PKDGRAV3 runs are run from `kraken-gpu`, whose ledger is apart.")
    a("Their state is read from the manifest: done with one, under way without.")
    a("The number of catalogue files is that of the manifest for a run that is done, and that of the files fetched"
      " for a run under way.")
    return "\n".join(lines)


def main(argv):
    data = Path(argv[1]) if len(argv) > 1 else site.resolve().require("PDN_DATA") / "kraken-cpu"
    res = build(data)
    write_json(OUT / "simulations.json", res)
    write_text(OUT / "simulations.md", page(res) + "\n")
    print(f"wrote {OUT / 'simulations.md'}: {len(res['runs'])} runs")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
