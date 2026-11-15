import pytest

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.suite import geometry

# The ten rows of Table tab:suite-boxes of paper I (23_appendix_halo_suite.tex): set, L, N, m_p, eps, M_min, nodes.
PAPER = [
    ("absolute", 261, 5145, 1.1e7, 1.3, 5.6e9, 51),
    ("absolute", 483, 4410, 1.1e8, 2.7, 5.6e10, 32),
    ("absolute", 825, 3500, 1.1e9, 5.9, 5.6e11, 16),
    ("absolute", 1317, 2592, 1.1e10, 12.7, 5.6e12, 7),
    ("absolute", 2830, 1200, 1.1e12, 59.0, 5.6e14, 1),
    ("ratio", 262, 1764, 2.8e8, 3.7, 5.6e9, 3),
    ("ratio", 484, 1512, 2.8e9, 8.0, 5.6e10, 2),
    ("ratio", 828, 1200, 2.8e10, 17.2, 5.6e11, 1),
    ("ratio", 1310, 882, 2.8e11, 37.1, 5.6e12, 1),
    ("ratio", 2896, 420, 2.8e13, 172.4, 5.6e14, 1),
]


def test_geometries_match_the_paper_table():
    gs = geometry.geometries()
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


def test_every_run_fits_the_memory_of_its_kraken_nodes():
    node_bytes = 672e9
    for g in geometry.geometries():
        assert g.memory_bytes() / g.nodes < node_bytes, g.name


def test_ratio_particle_mass_scales_with_omega_m():
    g = next(g for g in geometry.geometries() if g.set == "ratio")
    assert g.particle_mass(0.24) / g.particle_mass(cosmology.OMEGA_M) == pytest.approx(0.24 / cosmology.OMEGA_M)


def test_smooth7_returns_the_next_seven_smooth_integer():
    assert [geometry.smooth7(n) for n in (1, 11, 13, 1000, 1763.2, 2593)] == [1, 12, 14, 1000, 1764, 2625]
