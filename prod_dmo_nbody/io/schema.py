"""Schemas of the product files: the groups of each output's HDF5 file, their datasets, units and attributes.

Every product file holds the root attributes :data:`ROOT_ATTRS` and a set of groups.
A group path matches one :class:`GroupSchema` of :data:`SCHEMAS`; a ``{mdef}`` in the pattern stands
for one of :data:`MASS_DEFINITIONS`, and the group then carries a ``mass_definition`` attribute equal
to it.
Each dataset has a unit, named dimensions and a dtype kind; datasets of one group that share a
dimension name have the same length along it, and a dimension ``<name>_edge`` is one longer than
``<name>``.
:func:`validate` returns every problem of a group; the store refuses to write a group with any.
"""

import re
from dataclasses import dataclass, field

import numpy as np

FORMAT = "prod_dmo_nbody.products/1"
MASS_DEFINITIONS = ("vir", "200m", "200c", "500c")
ROOT_ATTRS = ("format", "run_id", "output", "a", "z", "code_version", "suite_sha256")
"""Attributes of the root group of every product file."""


class SchemaError(ValueError):
    """A group or a file does not follow its schema."""


@dataclass(frozen=True)
class Field:
    """One dataset of a group: unit, dimension names, dtype kind (f, i, u, c) and whether NaN is allowed."""

    units: str
    dims: tuple
    kind: str = "f"
    allow_nan: bool = False


@dataclass(frozen=True)
class GroupSchema:
    """The datasets and attributes of the groups whose path matches `pattern`."""

    pattern: str
    fields: dict
    attrs: tuple = ()
    description: str = ""
    regex: re.Pattern = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        rx = "^" + re.escape(self.pattern).replace(r"\{mdef\}", "(?P<mdef>" + "|".join(MASS_DEFINITIONS) + ")") + "$"
        object.__setattr__(self, "regex", re.compile(rx))


_SPECTRUM = {
    "k": Field("h/Mpc", ("k",)),
    "pk": Field("(Mpc/h)^3", ("k",)),
    "n_modes": Field("1", ("k",)),
    "fold": Field("1", ("k",), "i"),
}
_SPECTRUM_ATTRS = ("estimator", "ng", "folds", "kmax_fraction", "shot_noise")
_HALO_SPECTRUM = {
    "k": Field("h/Mpc", ("k",)),
    "n_modes": Field("1", ("k",)),
    "fold": Field("1", ("k",), "i"),
    "mass_edges": Field("Msun/h", ("mass_edge",)),
    "n_halos": Field("1", ("mass",), "i"),
    "shot_noise": Field("(Mpc/h)^3", ("mass",), allow_nan=True),
    "pk": Field("(Mpc/h)^3", ("mass", "k"), allow_nan=True),
}

SCHEMAS = (
    GroupSchema("spectra/mm", _SPECTRUM, _SPECTRUM_ATTRS,
                "matter auto-spectrum, shot noise not subtracted (attribute shot_noise = V / N_particles)"),
    GroupSchema("spectra/hm/{mdef}", _HALO_SPECTRUM, ("mass_definition", "estimator", "ng", "folds", "kmax_fraction"),
                "halo-matter cross-spectrum per halo mass bin; NaN in a bin without haloes"),
    GroupSchema("spectra/hh/{mdef}", _HALO_SPECTRUM, ("mass_definition", "estimator", "ng", "folds", "kmax_fraction"),
                "halo auto-spectrum per halo mass bin, shot noise not subtracted; NaN in a bin without haloes"),
    GroupSchema("spectra/modes", {
        "index": Field("1", ("mode", "xyz"), "i"),
        "delta": Field("(Mpc/h)^3", ("mode",), "c"),
    }, ("kmax", "ng"),
        "matter density modes with 0 < |k| <= kmax: integer wavevector and delta_k, P = |delta_k|^2 / L^3"),
    GroupSchema("bias/{mdef}", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "n_halos": Field("1", ("mass",), "i"),
        "mean_mass": Field("Msun/h", ("mass",), allow_nan=True),
        "b0": Field("1", ("mass",), allow_nan=True),
        "b0_err": Field("1", ("mass",), allow_nan=True),
        "b2": Field("(Mpc/h)^2", ("mass",), allow_nan=True),
        "b2_err": Field("(Mpc/h)^2", ("mass",), allow_nan=True),
        "chi2_dof": Field("1", ("mass",), allow_nan=True),
        "n_k": Field("1", ("mass",), "i"),
    }, ("mass_definition", "estimator", "kfit"),
        "large-scale bias of the distinct haloes per mass bin: b0 + b2 k^2 fitted to P_hm / P_mm; NaN without a fit"),
    GroupSchema("conc/{mdef}", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "n_halos": Field("1", ("mass",), "i"),
        **{k: Field(u, ("mass",), allow_nan=True) for k, u in (
            ("mean_mass", "Msun/h"), ("mean_lnc", "1"), ("err_mean_lnc", "1"), ("sigma_lnc", "1"), ("c16", "1"),
            ("c50", "1"), ("c84", "1"))},
    }, ("mass_definition", "estimator", "particle_mass", "min_haloes"),
        "concentration c = R_Delta / r_s of the distinct haloes per mass bin; NaN in a bin with too few haloes"),
    GroupSchema("hmf/{mdef}", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "counts": Field("1", ("mass",), "i"),
        "mean_mass": Field("Msun/h", ("mass",), allow_nan=True),
        "dndlnm": Field("(Mpc/h)^-3", ("mass",)),
        "dndlnm_err": Field("(Mpc/h)^-3", ("mass",)),
    }, ("mass_definition", "volume", "particle_mass", "haloes"),
        "halo mass function dn/dln M of the distinct haloes, with its Poisson error; mean_mass is NaN in an empty bin"),
)


def find(path):
    """Return the schema of a group path and its mass definition (None if the pattern has none)."""
    for s in SCHEMAS:
        m = s.regex.match(path)
        if m:
            return s, m.groupdict().get("mdef")
    raise SchemaError(f"group {path!r} has no schema")


def validate(path, data, attrs):
    """Return the list of problems of the group at `path`, with datasets `data` and attributes `attrs`.

    Parameters
    ----------
    path : str
        Group path, for example ``"hmf/200m"``.
    data : dict
        Dataset name to ``(array, units)``.
    attrs : dict
        Group attributes.
    """
    schema, mdef = find(path)
    problems = []
    for name in sorted(set(schema.fields) - set(data)):
        problems.append(f"{path}: missing dataset {name!r}")
    for name in sorted(set(data) - set(schema.fields)):
        problems.append(f"{path}: dataset {name!r} is not in the schema")
    for name in sorted(set(schema.attrs) - set(attrs)):
        problems.append(f"{path}: missing attribute {name!r}")
    if mdef is not None and attrs.get("mass_definition", mdef) != mdef:
        problems.append(f"{path}: attribute mass_definition = {attrs['mass_definition']!r}, expected {mdef!r}")
    sizes = {}
    for name, f in schema.fields.items():
        if name not in data:
            continue
        arr, units = data[name]
        arr = np.asarray(arr)
        if units != f.units:
            problems.append(f"{path}/{name}: units {units!r}, expected {f.units!r}")
        if arr.ndim != len(f.dims):
            problems.append(f"{path}/{name}: {arr.ndim} dimensions, expected {len(f.dims)} {f.dims}")
            continue
        if arr.dtype.kind != f.kind and not (f.kind == "i" and arr.dtype.kind == "u"):
            problems.append(f"{path}/{name}: dtype {arr.dtype}, expected kind {f.kind!r}")
        if arr.dtype.kind in "fc":
            bad = ~np.isfinite(arr) if not f.allow_nan else np.isinf(arr)
            if bad.any():
                problems.append(f"{path}/{name}: {int(bad.sum())} non-finite values")
        for dim, n in zip(f.dims, arr.shape, strict=True):
            sizes.setdefault(dim, {})[name] = n
    for dim, by in sizes.items():
        if len(set(by.values())) > 1:
            problems.append(f"{path}: dimension {dim!r} has lengths {by}")
        base = dim.removesuffix("_edge")
        if dim.endswith("_edge") and base in sizes:
            n_edge, n_base = next(iter(by.values())), next(iter(sizes[base].values()))
            if n_edge != n_base + 1:
                problems.append(f"{path}: {dim!r} has {n_edge} entries, expected {n_base} + 1")
    return problems


def validate_root(attrs):
    """Return the list of problems of the root attributes of a product file."""
    problems = [f"root: missing attribute {k!r}" for k in ROOT_ATTRS if k not in attrs]
    if "format" in attrs and attrs["format"] != FORMAT:
        problems.append(f"root: format {attrs['format']!r}, expected {FORMAT!r}")
    return problems
