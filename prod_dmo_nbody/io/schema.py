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
_SPECTRUM_ATTRS = ("estimator", "ng", "folds", "kmax_fraction", "shot_noise", "kmax", "k_nyquist_particles")
_HALO_SPECTRUM = {
    "k": Field("h/Mpc", ("k",)),
    "n_modes": Field("1", ("k",)),
    "fold": Field("1", ("k",), "i"),
    "mass_edges": Field("Msun/h", ("mass_edge",)),
    "n_halos": Field("1", ("mass",), "i"),
    "shot_noise": Field("(Mpc/h)^3", ("mass",), allow_nan=True),
    "pk": Field("(Mpc/h)^3", ("mass", "k"), allow_nan=True),
}

_HALO_SPECTRUM_THR = {
    "k": Field("h/Mpc", ("k",)),
    "n_modes": Field("1", ("k",)),
    "fold": Field("1", ("k",), "i"),
    "mass_min": Field("Msun/h", ("threshold",)),
    "n_halos": Field("1", ("threshold",), "i"),
    "shot_noise": Field("(Mpc/h)^3", ("threshold",), allow_nan=True),
    "pk": Field("(Mpc/h)^3", ("threshold", "k"), allow_nan=True),
}

BIAS_METHODS = {"fit_hm": "fit", "fit_hm_min3": "fit", "fit_hm_k012": "fit", "mean_hm": "mean", "mean_hh": "mean"}
"""The methods of ``bias/<mdef>`` and their kind, those of :data:`prod_dmo_nbody.analysis.bias.METHODS` (a test
keeps the two equal; this module does not import the analysis)."""


def _bias_method_fields(dim="mass"):
    out = {}
    for name, kind in BIAS_METHODS.items():
        out[f"b_{name}"] = Field("1", (dim,), allow_nan=True)
        out[f"b_{name}_err"] = Field("1", (dim,), allow_nan=True)
        out[f"n_k_{name}"] = Field("1", (dim,), "i")
        if kind == "fit":
            out[f"b2_{name}"] = Field("(Mpc/h)^2", (dim,), allow_nan=True)
            out[f"b2_{name}_err"] = Field("(Mpc/h)^2", (dim,), allow_nan=True)
            out[f"chi2_dof_{name}"] = Field("1", (dim,), allow_nan=True)
    return out


SCHEMAS = (
    GroupSchema("spectra/mm", _SPECTRUM, _SPECTRUM_ATTRS,
                "matter auto power spectrum, shot noise not subtracted (attribute shot_noise = V / N_particles)"),
    GroupSchema("spectra/hm/{mdef}", _HALO_SPECTRUM, ("mass_definition", "estimator", "ng", "folds", "kmax_fraction",
                                                      "kmax"),
                "halo-matter cross power spectrum per halo mass bin; NaN in a bin without haloes"),
    GroupSchema("spectra/hh/{mdef}", _HALO_SPECTRUM, ("mass_definition", "estimator", "ng", "folds", "kmax_fraction",
                                                      "kmax"),
                "halo auto power spectrum per halo mass bin, shot noise not subtracted; NaN in a bin without haloes"),
    GroupSchema("spectra/hm_thr/{mdef}", _HALO_SPECTRUM_THR, ("mass_definition", "estimator", "ng", "folds",
                                                              "kmax_fraction", "kmax"),
                "halo-matter cross power spectrum of the distinct haloes above each mass threshold"),
    GroupSchema("spectra/hh_thr/{mdef}", _HALO_SPECTRUM_THR, ("mass_definition", "estimator", "ng", "folds",
                                                              "kmax_fraction", "kmax"),
                "halo auto power spectrum of the distinct haloes above each mass threshold, shot noise not subtracted"),
    GroupSchema("bias_thr/{mdef}", {
        "mass_min": Field("Msun/h", ("threshold",)),
        "n_halos": Field("1", ("threshold",), "i"),
        "mean_mass": Field("Msun/h", ("threshold",), allow_nan=True),
        **_bias_method_fields("threshold"),
    }, ("mass_definition", "estimator", "kfit", "methods"),
        "large-scale bias of the distinct haloes above each mass threshold by every method of analysis.bias.METHODS"),
    GroupSchema("spectra/modes", {
        "index": Field("1", ("mode", "xyz"), "i"),
        "delta": Field("(Mpc/h)^3", ("mode",), "c"),
    }, ("kmax", "ng"),
        "matter density modes with 0 < |k| <= kmax: integer wavevector and delta_k, P = |delta_k|^2 / L^3"),
    GroupSchema("bias/{mdef}", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "n_halos": Field("1", ("mass",), "i"),
        "mean_mass": Field("Msun/h", ("mass",), allow_nan=True),
        **_bias_method_fields(),
    }, ("mass_definition", "estimator", "kfit", "methods"),
        "large-scale bias of the distinct haloes per mass bin by every method of analysis.bias.METHODS "
        "(b_<method>, b_<method>_err, ...); NaN where a method has too few shells"),
    GroupSchema("conc/{mdef}", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "n_halos": Field("1", ("mass",), "i"),
        **{k: Field(u, ("mass",), allow_nan=True) for k, u in (
            ("mean_mass", "Msun/h"), ("mean_lnc", "1"), ("err_mean_lnc", "1"), ("sigma_lnc", "1"), ("c16", "1"),
            ("c50", "1"), ("c84", "1"))},
    }, ("mass_definition", "estimator", "particle_mass", "min_haloes"),
        "concentration c = R_Delta / r_s of the distinct haloes per mass bin; NaN in a bin with too few haloes"),
    GroupSchema("bnl/{mdef}", {
        "nu_edges": Field("1", ("nu_edge",)),
        "n_halos": Field("1", ("nu",), "i"),
        **{k: Field(u, ("nu",), allow_nan=True) for k, u in (
            ("nu_mean", "1"), ("mass_mean", "Msun/h"), ("r_mean", "Mpc/h"), ("shot_noise", "(Mpc/h)^3"),
            ("b_auto", "1"), ("b_auto_err", "1"), ("b_ic", "1"), ("b_ic_err", "1"), ("b_hm", "1"), ("b_hm_err", "1"))},
        "p_hh": Field("(Mpc/h)^3", ("nu", "nu", "k"), allow_nan=True),
        "beta": Field("1", ("nu", "nu", "k"), allow_nan=True),
        "beta_err": Field("1", ("nu", "nu", "k"), allow_nan=True),
        "p_hm": Field("(Mpc/h)^3", ("nu", "k"), allow_nan=True),
        "p_hl": Field("(Mpc/h)^3", ("nu", "k_low"), allow_nan=True),
        "k": Field("h/Mpc", ("k",)),
        "n_modes": Field("1", ("k",)),
        "p_lin": Field("(Mpc/h)^3", ("k",)),
        "p_lin_box": Field("(Mpc/h)^3", ("k",), allow_nan=True),
        "p_mm": Field("(Mpc/h)^3", ("k",)),
        "p_ll": Field("(Mpc/h)^3", ("k_low",)),
    }, ("mass_definition", "estimator", "delta_c", "k_bias", "ng", "min_particles", "n_low"),
        "beyond-linear halo bias of Mead & Verde (2021) in bins of peak height, with the halo cross power spectra and "
        "three large-scale bias estimators; NaN in an empty bin"),
    GroupSchema("bnl/sigma", {
        "r": Field("Mpc/h", ("r",)),
        "sigma": Field("1", ("r",)),
    }, ("growth", "delta_c"), "top-hat sigma(R) of P_lin at the output, for a rescaling of nu"),
    GroupSchema("halotable/table", {
        **{k: Field(u, ("halo",)) for k, u in (
            ("M200m", "Msun/h"), ("M200c", "Msun/h"), ("M500c", "Msun/h"), ("Mvir", "Msun/h"), ("Mvir_all", "Msun/h"),
            ("Rvir", "Mpc/h"), ("Xoff", "Mpc/h"), ("Voff", "km/s"), ("spin", "1"),
            ("spin_bullock", "1"), ("T_U", "1"), ("b_to_a", "1"), ("c_to_a", "1"), ("Vmax", "km/s"), ("Vrms", "km/s"),
            ("weight", "1"))},
        "rs": Field("Mpc/h", ("halo",), allow_nan=True),
        "id": Field("1", ("halo",), "i"),
    }, ("min_particles", "n_per_bin", "seed", "n_hosts"),
        "distinct haloes above 100 particles of M200m, at most 2 000 per 0.1 dex drawn at random, with their weights; "
        "rs is NaN where Rockstar's NFW fit failed"),
    GroupSchema("halotable/mc/{mdef}", {
        "counts": Field("1", ("log10m", "log10c"), "i"),
        "log10m_edges": Field("log10(Msun/h)", ("log10m_edge",)),
        "log10c_edges": Field("1", ("log10c_edge",)),
    }, ("mass_definition", "min_particles"), "N(log10 M, log10 c) of the distinct haloes above 50 particles"),
    GroupSchema("halotable/mxs/{mdef}", {
        "counts": Field("1", ("log10m", "log10xoff", "log10spin"), "i"),
        "log10m_edges": Field("log10(Msun/h)", ("log10m_edge",)),
        "log10xoff_edges": Field("1", ("log10xoff_edge",)),
        "log10spin_edges": Field("1", ("log10spin_edge",)),
    }, ("mass_definition", "min_particles"),
        "N(log10 M, log10 X_off/R_vir, log10 lambda) of the distinct haloes above 50 particles"),
    GroupSchema("halostats/bias2", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "n_halos": Field("1", ("mass",), "i"),
        "mean_mass": Field("Msun/h", ("mass",), allow_nan=True),
        "r_smooth": Field("Mpc/h", ("radius",)),
        **{k: Field("1", ("radius", "mass"), allow_nan=True) for k in ("b1", "b2", "bs2")},
        "cov": Field("1", ("radius", "mass", "coef", "coef"), allow_nan=True),
    }, ("mass_definition", "estimator", "k_fit", "n_ref_modes", "ng", "min_haloes"),
        "quadratic and tidal bias of the distinct haloes per bin of M200m; NaN in a bin below min_haloes"),
    GroupSchema("halostats/modes", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "n_halos": Field("1", ("mass",), "i"),
        "index": Field("1", ("mode", "xyz"), "i"),
        "delta": Field("(Mpc/h)^3", ("mass", "mode"), "c", allow_nan=True),
    }, ("mass_definition", "k_fit", "ng", "min_haloes"),
        "density modes of the distinct haloes of each bin of M200m at 0 < |k| <= k_fit, q_z > 0"),
    GroupSchema("halostats/secondary", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "n_halos": Field("1", ("mass",), "i"),
        "b": Field("1", ("property", "mass", "sample"), allow_nan=True),
        "b_err": Field("1", ("property", "mass", "sample"), allow_nan=True),
        "property_median": Field("1", ("property", "mass", "quartile"), allow_nan=True),
    }, ("mass_definition", "k_bias", "min_haloes", "properties", "samples"),
        "bias of the lower and upper quartiles of halo properties at fixed M200m; NaN in a bin below min_haloes"),
    GroupSchema("subhalos", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "n_hosts": Field("1", ("mass",), "i"),
        "counts": Field("1", ("mass", "mu", "r"), "i"),
        "mu_edges": Field("1", ("mu_edge",)),
        "r_edges": Field("1", ("r_edge",)),
        "mu_complete": Field("1", ("mass",)),
    }, ("mass_definition", "min_particles"),
        "subhaloes per bin of host M200m in mu = M_vir,sub / M200m,host and r / R200m,host"),
    GroupSchema("alignments", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "r_smooth": Field("Mpc/h", ("radius",)),
        "n_shape": Field("1", ("mass",), "i"),
        "b_k": Field("1", ("radius", "mass"), allow_nan=True),
        "b_k_err": Field("1", ("radius", "mass"), allow_nan=True),
        "cos2": Field("1", ("radius", "mass", "eigen"), allow_nan=True),
        "b_to_a_median": Field("1", ("mass",), allow_nan=True),
        "c_to_a_median": Field("1", ("mass",), allow_nan=True),
    }, ("mass_definition", "min_particles", "min_haloes"),
        "alignment of the major axes of the distinct haloes with the tidal field of the initial conditions"),
    GroupSchema("profiles/{mdef}", {
        "r_edges": Field("1", ("r_edge",)),
        "id": Field("1", ("halo",), "i"),
        "mass": Field("Msun/h", ("halo",)),
        "radius": Field("Mpc/h", ("halo",)),
        "pos": Field("Mpc/h", ("halo", "xyz")),
        "vel": Field("km/s", ("halo", "xyz")),
        "rs": Field("Mpc/h", ("halo",), allow_nan=True),
        "Mvir": Field("Msun/h", ("halo",)),
        "counts": Field("1", ("halo", "r"), "i"),
        "n_inner": Field("1", ("halo",), "i"),
        "sum_vr": Field("km/s", ("halo", "r")),
        "sum_vr2": Field("(km/s)^2", ("halo", "r")),
        "sum_vt2": Field("(km/s)^2", ("halo", "r")),
    }, ("mass_definition", "min_particles", "n_per_bin", "seed", "n_hosts_above_min", "particle_mass",
        "n_particles_near"),
        "particle counts and velocity sums in shells of r / R_Delta of distinct haloes above 1 000 particles, "
        "at most 1 000 per 0.1 dex drawn at random"),
    GroupSchema("accretion/{mdef}", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        **{k: Field("1", ("mass",), "i") for k in (
            "n_halos", "n_halos_final", "n_halos_initial", "n_no_progenitor", "n_sub_progenitor")},
        **{k: Field(u, ("mass",), allow_nan=True) for k, u in (
            ("mean_mass", "Msun/h"), ("mean_dlnm", "1"), ("err_mean_dlnm", "1"), ("sigma_dlnm", "1"),
            ("mean_dm", "Msun/h"), ("err_mean_dm", "Msun/h"), ("sigma_dm", "Msun/h"), ("mean_dlnm_final", "1"),
            ("mean_dlnm_initial", "1"))},
    }, ("mass_definition", "estimator", "a_previous", "dlna", "dt_gyr", "particle_mass", "min_haloes"),
        "growth of the distinct haloes since the output before, along the main branch, per bin of the midpoint "
        "mass: mean, error and scatter of ln(M / M_progenitor) and of M - M_progenitor; the mean rate is "
        "mean_dm / dt_gyr; NaN in an empty bin"),
    GroupSchema("accretion_dyn/{mdef}", {
        "mass_edges": Field("Msun/h", ("mass_edge",)),
        "gamma_edges": Field("1", ("gamma_edge",)),
        "counts": Field("1", ("mass", "gamma"), "i"),
        "counts_min": Field("1", ("mass", "gamma"), "i"),
        **{k: Field("1", ("mass",), "i") for k in (
            "n_halos", "n_no_progenitor", "n_sub_progenitor", "n_below_min")},
        **{k: Field(u, ("mass",), allow_nan=True) for k, u in (
            ("mean_mass", "Msun/h"), ("gamma16", "1"), ("gamma50", "1"), ("gamma84", "1"), ("mean_gamma", "1"),
            ("sigma_gamma", "1"))},
    }, ("mass_definition", "estimator", "output_previous", "a_previous", "dlna", "t_dyn_gyr", "lag_over_t_dyn",
        "min_particles", "min_haloes", "particle_mass", "n_clipped"),
        "accretion rate Gamma_dyn = Delta ln M / Delta ln a over one crossing time of the distinct haloes above 50 "
        "particles, along the main branch: its histogram against mass (counts_min: progenitors above 50 particles "
        "only) and its percentiles per mass bin; NaN in a bin with too few haloes"),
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
