"""Write the tables of the documentation from the code, before the build reads the sources.

Every number a page shows about the suite or the sites comes from here, so that no page carries a
hand-typed copy:
  _generated/suite_geometries.md   the 17 box geometries
  _generated/suite_cosmologies.md  the 27 cosmologies
  _generated/suite_stages.md       runs and predicted cost per stage
  _generated/sites.md              the PDN_* variables and their default on each site
  _generated/products_schema.md    the groups and datasets of a product file
  _generated/suite_lightcone.md    the depth of the mass shells of each geometry
  _generated/suite_folds.md        the mesh, the largest k and the folds of the power spectra of each geometry
  _generated/cli.md                the commands of prod-dmo-nbody and their options
"""

import argparse
from pathlib import Path

from prod_dmo_nbody import cli, site
from prod_dmo_nbody.analysis import output
from prod_dmo_nbody.config import gadget
from prod_dmo_nbody.io import schema
from prod_dmo_nbody.suite import spec
from prod_dmo_nbody.suite.geometry import Geometry


def _table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(lines) + "\n"


def _sci(x, digits=2):
    if x == 0:
        return "0"
    m, e = f"{x:.{digits - 1}e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def _windows(masses):
    """Return the windows a geometry serves: per quantity, the first and last centre of log10 M200m."""
    return "; ".join(f"{m['quantity']} {m['log10M'][0]:.2f}–{m['log10M'][1]:.2f}" for m in masses)


def suite_tables(s):
    """Return the three suite tables as Markdown, keyed by file stem."""
    planck = s["cosmologies"][0]["omega_m"]
    ch = {}
    for r in s["runs"]:
        if r["cosmology"] == "c00" and r["code"] == "gadget4":
            ch[r["geometry"]] = r["predicted"]["core_hours"]
    geo_rows = []
    for g in s["geometries"]:
        geom = Geometry(g["name"], g["set"], g["box"], g["N"], g["eps"], g["pmgrid"], g["min_particles"],
                        tuple(g["masses"]), g["nodes"])
        nruns = sum(1 for r in s["runs"] if r["geometry"] == g["name"])
        geo_rows.append([g["name"], g["set"], f"{g['box']:.1f}", f"${g['N']}^3$", _sci(geom.particle_mass(planck)),
                         f"{g['eps']:.1f}", _sci(geom.mass_min(planck)), _windows(g["masses"]),
                         g["nodes"], nruns, _sci(ch[g["name"]])])
    geo = _table(["Geometry", "Set", "$L$ [Mpc/h]", "$N$", "$m_p$ [Msun/h]", "$\\epsilon$ [kpc/h]",
                  "$M_{\\min}$ [Msun/h]", "windows served, $\\log_{10}M_{200{\\rm m}}$", "Nodes", "Runs",
                  "Core-h per run (Planck)"],
                 geo_rows)
    cos = _table(["ID", "Stage", "$\\Omega_{\\rm m}$", "$\\Omega_{\\rm b}$", "$h$", "$n_{\\rm s}$",
                  "$10^9A_{\\rm s}$", "$\\sigma_8$"],
                 [[c["id"], c["stage"], f"{c['omega_m']:.4f}", f"{c['omega_b']:.4f}", f"{c['h']:.4f}",
                   f"{c['n_s']:.4f}", f"{c['A_s_1e9']:.3f}", f"{c['sigma8']:.3f}"] for c in s["cosmologies"]])
    t = s["totals"]
    stages = _table(["Stage", "Runs", "Core-h", "H100-h"],
                    [[k, t[k]["runs"], _sci(t[k]["core_hours"]), f"{t[k]['h100_hours']:.0f}"]
                     for k in (*spec.STAGES, "all")])
    return {"suite_geometries": geo, "suite_cosmologies": cos, "suite_stages": stages}


def sites_table():
    """Return the table of PDN_* variables as Markdown."""
    rows = []
    for v in site.VARIABLES:
        cells = [f"`{v.name}`", v.help]
        for s in site.SITES:
            d = v.defaults.get(s)
            req = s in v.required
            cells.append((f"`{d}`" if d else "—") + (" (required)" if req and not d else ""))
        rows.append(cells)
    return _table(["Variable", "Meaning", *site.SITES], rows)


def products_table():
    """Return the table of product groups and datasets as Markdown."""
    rows = []
    for g in schema.SCHEMAS:
        for name, f in g.fields.items():
            rows.append([f"`{g.pattern}`", f"`{name}`", f"`{f.units}`", ", ".join(f.dims),
                         "yes" if f.allow_nan else "no"])
    return _table(["Group", "Dataset", "Units", "Dimensions", "NaN allowed"], rows)


def lightcone_table(s):
    """Return the depth of the mass shells of each geometry, at Planck, as Markdown."""
    lc = s["policies"]["lightcone"]
    om = s["cosmologies"][0]["omega_m"]
    rows = []
    for g in s["geometries"]:
        z = gadget.lightcone_zmax(g["box"], om, lc["thickness"], lc["z_max"])
        rows.append([g["name"], f"{g['box']:.1f}", f"{z:.2f}"])
    return _table(["Geometry", "$L$ [Mpc/h]", "$z_{\\max}$ of the shells"], rows)


def folds_table(s):
    """Return the mesh, the reach and the folds of the matter and halo power spectra of each geometry, as Markdown."""
    rows = []
    for g in s["geometries"]:
        box, n = g["box"], g["N"]
        ng = output.mesh_size(n)
        km, kh = output.kmax_matter(box, n), output.kmax_halo(box, n)
        rows.append([g["name"], ng, f"{output.k_nyquist_particles(box, n):.3g}", f"{km:.3g}",
                     ", ".join(map(str, output.folds_for(box, ng, km))), f"{kh:.3g}",
                     ", ".join(map(str, output.folds_for(box, ng, kh)))])
    return _table(["Geometry", "Mesh", r"$k_{\rm Nyq}$ of the particles", r"$P_{\rm mm}$ to", "Folds",
                   "Halo power spectra to", "Folds"], rows)


def cli_reference(parser=None):
    """Return the commands of ``prod-dmo-nbody`` as Markdown: one section per command, one row per argument."""
    parser = cli.parser() if parser is None else parser
    sub = next(a for a in parser._actions if isinstance(a, argparse._SubParsersAction))
    helps = {c.dest: c.help for c in sub._choices_actions}
    out = []
    for name, p in sub.choices.items():
        rows = []
        for a in p._actions:
            if isinstance(a, argparse._HelpAction) or a.help == argparse.SUPPRESS:
                continue
            if a.option_strings:
                flag = ", ".join(a.option_strings)
                arg = f"`{flag}`" if a.nargs == 0 else f"`{flag} <{a.dest}>`"
            else:
                arg = f"`<{a.dest}>`"
            text = a.help or ""
            if a.choices:
                text = (text + "; " if text else "") + "one of " + ", ".join(f"`{c}`" for c in a.choices)
            rows.append([arg, text.replace("|", "\\|") or "—"])
        out.append(f"## `prod-dmo-nbody {name}`\n\n{helps[name][0].upper()}{helps[name][1:]}.\n")
        if rows:
            out.append(_table(["Argument", "Meaning"], rows))
    return "\n".join(out)


def write_all(outdir):
    """Write every generated table into `outdir`."""
    outdir = Path(outdir)
    outdir.mkdir(exist_ok=True)
    s = spec.load()
    tables = suite_tables(s)
    tables["sites"] = sites_table()
    tables["products_schema"] = products_table()
    tables["suite_lightcone"] = lightcone_table(s)
    tables["suite_folds"] = folds_table(s)
    tables["cli"] = cli_reference()
    for stem, text in tables.items():
        (outdir / f"{stem}.md").write_text(text)


def _on_init(app):
    write_all(Path(app.srcdir) / "_generated")


def setup(app):
    app.connect("builder-inited", _on_init)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
