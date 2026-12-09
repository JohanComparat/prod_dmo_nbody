import pytest

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.suite import geometry

# The 17 rows of Table tab:suite-boxes of paper I (23_appendix_halo_suite.tex): set, L, N, m_p, eps, M_min, nodes.
PAPER = [
    ("reference", 252, 3402, 3.5e+07, 1.9, 1.7e+10, 15),
    ("reference", 574, 5760, 8.5e+07, 2.5, 1.7e+10, 72),
    ("reference", 765, 5376, 2.5e+08, 3.6, 4.9e+10, 58),
    ("reference", 1000, 4800, 7.8e+08, 5.2, 1.6e+11, 42),
    ("reference", 1309, 4320, 2.4e+09, 7.6, 4.8e+11, 30),
    ("reference", 1679, 3584, 8.8e+09, 11.7, 1.8e+12, 18),
    ("reference", 2713, 1875, 2.6e+11, 36.2, 1.3e+14, 3),
    ("reference", 4917, 2560, 6.1e+11, 48.0, 3.0e+14, 7),
    ("ratio", 252, 1701, 2.8e+08, 3.7, 5.6e+11, 2),
    ("ratio", 369, 1701, 8.8e+08, 5.4, 1.8e+10, 2),
    ("ratio", 492, 1568, 2.6e+09, 7.8, 5.3e+10, 2),
    ("ratio", 644, 1372, 8.9e+09, 11.7, 1.8e+11, 1),
    ("ratio", 842, 1225, 2.8e+10, 17.2, 5.6e+11, 1),
    ("ratio", 1060, 1008, 1.0e+11, 26.3, 2.0e+12, 1),
    ("ratio", 1334, 315, 6.5e+12, 105.9, 1.3e+14, 1),
    ("ratio", 2034, 405, 1.1e+13, 125.6, 2.2e+14, 1),
    ("ratio", 3103, 512, 1.9e+13, 151.5, 3.8e+14, 1),
]


def test_the_geometries_of_d30_match_the_paper_table():
    gs = geometry.geometries(d30=True)
    assert len(gs) == len(PAPER)
    for g, (kind, box, n, mp, eps, mmin, nodes) in zip(gs, PAPER, strict=True):
        assert (g.set, round(g.box), g.n, g.nodes) == (kind, box, n, nodes)
        assert g.particle_mass() == pytest.approx(mp, rel=0.05)
        assert g.eps == pytest.approx(eps, abs=0.05)
        assert g.mass_min() == pytest.approx(mmin, rel=0.05)


def test_name_softening_and_pmgrid_follow_their_rules():
    for g in geometry.geometries():
        assert g.name == f"L{round(g.box):04d}_N{g.n:04d}"
        assert g.eps == pytest.approx(1e3 * g.box / g.n * geometry.SOFTENING_FRACTION, rel=1e-9)
        assert g.pmgrid == 2 * g.n


def test_d44_replaces_seven_ratio_boxes_and_keeps_l1334_n0315():
    names = [g.name for g in geometry.geometries() if g.set == "ratio"]
    assert names == ["L0171_N1701", "L0228_N1568", "L0252_N1701", "L0298_N1372", "L0390_N1225", "L1060_N1008",
                     "L1334_N0315", "L1334_N0686", "L2034_N0875", "L3103_N1120"]
    assert [g.name for g in geometry.geometries() if g.set == "reference"] == [
        g.name for g in geometry.geometries(d30=True) if g.set == "reference"]


def test_the_windows_of_a_replaced_box_hold_200_particles_at_their_lower_edge_at_planck():
    new = {f"L{round(b):04d}_N{n:04d}" for b, n in geometry.D44.values()}
    for g in geometry.geometries():
        if g.name in new:
            w = next(w for w in g.masses if w["quantity"] == "dn/dM")
            lower = 10 ** (w["log10M"][0] - 0.25) / g.particle_mass()
            assert 200 <= lower < 230, (g.name, lower)
            assert w["min_particles"] == geometry.RATIO_CUT == 200


def test_the_cost_law_gives_the_frozen_cost_of_a_ratio_run_to_one_per_cent():
    core = geometry.feasibility()["core_hours"]["c00_L1060_N1008"]
    assert geometry.law_core_hours(1060.0, 1008) == pytest.approx(core, rel=0.01)


def test_every_run_fits_the_memory_of_its_kraken_nodes():
    node_bytes = 672e9
    for g in geometry.geometries():
        assert g.memory_bytes() / g.nodes < node_bytes, g.name


def test_ratio_particle_mass_scales_with_omega_m():
    g = next(g for g in geometry.geometries() if g.set == "ratio")
    assert g.particle_mass(0.24) / g.particle_mass(cosmology.OMEGA_M) == pytest.approx(0.24 / cosmology.OMEGA_M)


def test_smooth7_returns_the_next_seven_smooth_integer():
    assert [geometry.smooth7(n) for n in (1, 11, 13, 1000, 1763.2, 2593)] == [1, 12, 14, 1000, 1764, 2625]
