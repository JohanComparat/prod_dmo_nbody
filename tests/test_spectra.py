import numpy as np
import pytest

from prod_dmo_nbody.analysis import mesh, spectra
from prod_dmo_nbody.io import schema

L = 100.0


def test_shells_count_every_mode_of_the_full_sphere():
    ng = 16
    d = np.ones((ng, ng, ng // 2 + 1), complex)
    sp = spectra.shells(d, L, ng)
    q = np.arange(-ng, ng + 1)
    qq = np.sqrt(q[:, None, None] ** 2 + q[None, :, None] ** 2 + q[None, None, :] ** 2)
    # the shells inside the cube |q_i| < ng/2; the last one reaches the Nyquist planes, which the mesh holds once
    expect = [np.sum((qq >= i + 0.5) & (qq < i + 1.5)) for i in range(ng // 2 - 1)]
    assert sp.n_modes[:-1].tolist() == expect
    assert sp.n_modes[0] == 6 + 12  # |q|^2 = 1 and 2
    assert sp.pk == pytest.approx(np.full(ng // 2, 1 / L**3))
    assert sp.k[0] == pytest.approx(2 * np.pi / L * (6 + 12 * np.sqrt(2)) / 18)
    assert (sp.fold == 1).all()


def test_combine_joins_folds_without_overlap():
    rng = np.random.default_rng(2)
    pos = rng.uniform(0, L, (20000, 3))
    ng = 16
    sps = [spectra.shells(mesh.Mesh(L, ng, f).add(pos).modes(), L, ng, f) for f in (16, 1, 4)]
    sp = spectra.combine(sps, L, ng)
    assert np.all(np.diff(sp.k) > 0)
    assert sorted(set(sp.fold.tolist())) == [1, 4, 16]
    for f in (1, 4, 16):
        assert sp.k[sp.fold == f].max() <= 0.5 * np.pi * ng * f / L
    assert sp.k[sp.fold == 1].min() == pytest.approx(2 * np.pi / L * (6 + 12 * np.sqrt(2)) / 18, rel=1e-12)


def test_low_modes_keep_the_half_sphere_below_kmax():
    ng = 32
    d = np.arange(ng * ng * (ng // 2 + 1), dtype=complex).reshape(ng, ng, ng // 2 + 1)
    kf = 2 * np.pi / L
    idx, val = spectra.low_modes(d, L, ng, 2.5 * kf)
    q2 = (idx**2).sum(axis=1)
    assert q2.min() == 1 and q2.max() == 6 and (idx[:, 2] >= 0).all()
    q = np.arange(-2, 3)
    expect = sum(1 for a in q for b in q for c in range(3) if 0 < a * a + b * b + c * c <= 6.25)
    assert len(idx) == expect
    i = np.flatnonzero((idx == [-1, 2, 0]).all(axis=1))[0]
    assert val[i] == d[ng - 1, 2, 0] and val.dtype == np.complex64
    with pytest.raises(ValueError, match="beyond the Nyquist frequency"):
        spectra.low_modes(d, L, ng, 16 * kf)


def test_product_groups_follow_their_schemas():
    rng = np.random.default_rng(4)
    pos = rng.uniform(0, L, (5000, 3))
    m = mesh.Mesh(L, 16).add(pos)
    d = m.modes()
    sp = spectra.combine([spectra.shells(d, L, 16)], L, 16)
    g = spectra.matter_group(sp, L, 16, len(pos))
    assert g.problems() == [] and g.attrs["shot_noise"] == pytest.approx(L**3 / 5000)
    gm = spectra.modes_group(*spectra.low_modes(d, L, 16, 0.2), 0.2, 16)
    assert gm.problems() == [] and schema.find(gm.path)[0].pattern == "spectra/modes"
