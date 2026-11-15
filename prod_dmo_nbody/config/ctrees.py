"""consistent-trees configuration for the kept Rockstar catalogues of a run.

A port of Rockstar's ``scripts/gen_merger_cfg.pl`` (rockstar-galaxies 18ac0a8), which reads Rockstar's own
configuration and output directory; the pipeline has gzipped the catalogues into ``catalogues/`` by then, so
this module takes the cosmology, box and particle mass from the run, and the scale factors from the catalogues.
The rules are the script's:

* a catalogue smaller than :data:`MIN_BYTES` is left out of the scale file (too few haloes);
* ``BOX_DIVISIONS`` is the cube root of the catalogues' size over 2 GB, at least 1;
* ``MIN_TIMESTEPS_TRACKED`` is one per 34 snapshots and ``MIN_TIMESTEPS_SUB_TRACKED`` twice that, at least 1;
* ``MAX_PHANTOM`` equals the former and ``MAX_PHANTOM_SMALL`` half of it, at least 1;
* ``MASS_RES_OK`` is 1 000 particle masses.

The extra columns are those of the out lists written with the mass definitions of
:func:`prod_dmo_nbody.config.rockstar.rockstar_cfg` (vir, 200b, 200c, 500c and Rockstar's default 2500c).
"""

MIN_BYTES = 20000
"""Smallest catalogue, in bytes, that consistent-trees is given (``gen_merger_cfg.pl``)."""
MASS_DEFINITIONS = ("vir", "200b", "200c", "500c", "2500c")


def scales(catalogues):
    """Return the lines ``<k> <a>`` of the scale file for `catalogues` = [(k, a, bytes)], small ones left out."""
    return [f"{k} {a:.6f}\n" for k, a, size in sorted(catalogues) if size >= MIN_BYTES]


def merger_tree_cfg(*, omega_m, h, box, particle_mass, inbase, outbase, n_scales, total_bytes):
    """Return the text of consistent-trees' ``merger_tree.cfg``.

    Parameters
    ----------
    omega_m, h : float
        Cosmology (flat).
    box : float
        Box side, in Mpc/h.
    particle_mass : float
        Particle mass, in Msun/h.
    inbase : str
        Directory of the plain ``out_<k>.list``.
    outbase : str
        Directory under which ``outputs/``, ``trees/`` and ``hlists/`` go; ``outputs/scales.txt`` must exist.
    n_scales : int
        Lines of the scale file.
    total_bytes : int
        Size of the catalogues in the scale file.
    """
    box_divisions = max(int((total_bytes / 2e9) ** (1.0 / 3.0)), 1)
    steps = n_scales // 34
    sub_steps = max(2 * steps, 1)
    steps = max(steps, 1)
    phantom_small = max(steps // 2, 1)
    m = MASS_DEFINITIONS
    return f"""Om={omega_m} #Omega_Matter
Ol={round(1.0 - omega_m, 10)} #Omega_Lambda
h0={h} #h0

SCALEFILE = "{outbase}/outputs/scales.txt"
INBASE = "{inbase}"
OUTBASE = "{outbase}/outputs"
TREE_OUTBASE = "{outbase}/trees"
HLIST_OUTBASE = "{outbase}/hlists"

BOX_DIVISIONS={box_divisions}
BOX_WIDTH={box}

MIN_TIMESTEPS_TRACKED = {steps}
MIN_TIMESTEPS_SUB_TRACKED = {sub_steps}
MIN_TIMESTEPS_SUB_MMP_TRACKED = {sub_steps}
MAX_PHANTOM_FRACTION = 0.25

MAJOR_MERGER=0.3
MIN_MMP_MASS_RATIO=0.3
MIN_MMP_VMAX_RATIO=0.7

PADDING_TIMESTEPS=0

LAST_DITCH_SEARCH_LIMIT=1.0
LAST_DITCH_VMAX_RATIO_1=1.4
LAST_DITCH_VMAX_RATIO_2=2.5
MAX_PHANTOM={steps}
MAX_PHANTOM_SMALL={phantom_small}
SMALL_PARTICLE_LIMIT=49
TIDAL_FORCE_LIMIT=0.4
RECURSION_LIMIT=5
METRIC_LIMIT=7
METRIC_BREAK_LIMIT=3.2
MASS_RES_OK={particle_mass * 1000:g}

EXTRA_PARAMS = 26
EXTRA_PARAM_LABELS = "Rs_Klypin M{m[0]}_all M{m[1]} M{m[2]} M{m[3]} M{m[4]} Xoff Voff Spin_Bullock b_to_a c_to_a A[x] A[y] A[z] b_to_a({m[3]}) c_to_a({m[3]}) A[x]({m[3]}) A[y]({m[3]}) A[z]({m[3]}) T/|U| M_pe_Behroozi M_pe_Diemer Type SM Gas BH_Mass"
EXTRA_PARAM_INTERPOLATIONS = "cllllllllllllllllllllllll"
"""  # noqa: E501
