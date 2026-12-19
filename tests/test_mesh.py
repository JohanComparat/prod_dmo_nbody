import numpy as np
import pytest
import scipy.fft as sfft

from prod_dmo_nbody.analysis import mesh, spectra

L = 100.0


def clustered(n=60000, seed=3):
    """Points in Gaussian blobs: a field with power well above shot noise at low k."""
    rng = np.random.default_rng(seed)
    centres = rng.uniform(0, L, (300, 3))
    pos = centres[rng.integers(0, 300, n)] + rng.normal(0, 2.0, (n, 3))
    return np.mod(pos, L)


def test_paint_conserves_counts_and_weights():
    rng = np.random.default_rng(0)
    pos = rng.uniform(-L, 2 * L, (5000, 3))  # wrapped periodically
    w = rng.uniform(0.5, 2.0, 5000)
    for ng in (8, 9):
        assert mesh.paint(np.zeros((ng, ng, ng)), pos, L).sum() == pytest.approx(5000)
        assert mesh.paint(np.zeros((ng, ng, ng)), pos, L, 0.5, w).sum() == pytest.approx(w.sum())
    one = mesh.paint(np.zeros((4, 4, 4)), np.array([[12.5, 12.5, 12.5]]), L)
    assert one[0, 0, 0] == pytest.approx(0.125) and one[1, 1, 1] == pytest.approx(0.125)
    assert mesh.paint(np.zeros((4, 4, 4)), np.zeros((0, 3)), L).sum() == 0.0


@pytest.mark.parametrize("fold", [1, 4, 16])
def test_poisson_points_give_the_shot_noise_at_every_fold(fold):
    rng = np.random.default_rng(1)
    n = 200000
    pos = rng.uniform(0, L, (n, 3))
    sp = spectra.shells(mesh.Mesh(L, 32, fold).add(pos).modes(), L, 32, fold)
    low = sp.k <= 0.5 * np.pi * 32 * fold / L
    n_modes = np.sum(sp.n_modes[low])
    ratio = np.sum(sp.pk[low] * sp.n_modes[low]) / n_modes / (L**3 / n)
    # |delta|^2 is exponential over N_modes / 2 independent modes
    assert abs(ratio - 1.0) < 4.0 * np.sqrt(2.0 / n_modes)


def test_folded_mesh_equals_the_unfolded_one_where_they_overlap():
    """With the same cell size, the fold-4 mesh is the sum of 64 sub-cubes: mode q is mode 4q of the full mesh."""
    pos = clustered()
    full = mesh.Mesh(L, 64, 1).add(pos).modes()
    folded = mesh.Mesh(L, 16, 4).add(pos).modes()
    q = np.arange(-7, 8)
    for qx in q:
        for qy in q:
            for qz in range(8):
                np.testing.assert_allclose(folded[qx % 16, qy % 16, qz], full[(4 * qx) % 64, (4 * qy) % 64, 4 * qz],
                                           rtol=1e-9, atol=1e-9 * abs(full).max())


def test_interlacing_phase_aligns_the_shifted_mesh():
    """After the phase e^{-i pi q / ng}, the shifted mesh's modes equal the unshifted ones at low k; not with -i."""
    pos = clustered()
    ng = 32
    d0 = sfft.rfftn(mesh.paint(np.zeros((ng,) * 3), pos, L, 0.0))
    d1 = sfft.rfftn(mesh.paint(np.zeros((ng,) * 3), pos, L, 0.5))
    px, py, pz = mesh._factors(ng)[:3]
    phase = px[:, None, None] * py[None, :, None] * pz[None, None, :]
    sel = (slice(1, 4), slice(1, 4), slice(1, 4))
    good = np.abs(d1 * phase - d0)[sel].max() / np.abs(d0[sel]).max()
    bad = np.abs(d1 / phase - d0)[sel].max() / np.abs(d0[sel]).max()
    assert good < 0.02 < 0.2 < bad


def test_gaussian_field_modes_recover_its_power_spectrum():
    rng = np.random.default_rng(5)
    ng = 64
    kf = 2 * np.pi / L
    q = sfft.fftfreq(ng, 1 / ng)
    k = kf * np.sqrt(q[:, None, None] ** 2 + q[None, :, None] ** 2 + sfft.rfftfreq(ng, 1 / ng)[None, None, :] ** 2)
    pk = lambda x: 1e3 * (x / 0.1) ** -1.5  # noqa: E731
    white = sfft.rfftn(rng.normal(size=(ng,) * 3))  # <|w|^2> = ng^3
    with np.errstate(divide="ignore"):
        amp = np.where(k > 0, np.sqrt(pk(k) * L**3 / ng**3), 0.0)
    delta = white * amp  # P = |delta|^2 / L^3
    sp = spectra.shells(delta, L, ng)
    sel = sp.n_modes > 1000
    assert np.mean(sp.pk[sel] / pk(sp.k[sel])) == pytest.approx(1.0, abs=0.02)


def test_spectra_do_not_depend_on_how_the_particles_are_split():
    """Chunk and rank invariance: 1, 2, 7 or 16 pieces, painted in one mesh or in one mesh per rank and summed."""
    pos = clustered(40000)
    ref = {f: mesh.Mesh(L, 32, f).add(pos) for f in (1, 4)}
    ref_sp = spectra.combine([spectra.shells(m.modes(), L, 32, f) for f, m in ref.items()], L, 32)
    for pieces in (2, 7, 16):
        parts = np.array_split(pos, pieces)
        for f in (1, 4):
            chunked = mesh.Mesh(L, 32, f)
            for p in parts:
                chunked.add(p)
            ranks = [mesh.Mesh(L, 32, f).add(p) for p in parts]
            summed = ranks[0]
            for r in ranks[1:]:
                summed.rho += r.rho
                summed.weight += r.weight
            for m in (chunked, summed):
                np.testing.assert_allclose(m.rho, ref[f].rho, rtol=1e-12, atol=1e-12)
                d = ref[f].modes()
                np.testing.assert_allclose(m.modes(), d, rtol=1e-10, atol=1e-12 * abs(d).max())
        meshes = {f: mesh.Mesh(L, 32, f) for f in (1, 4)}
        for p in parts:
            for m in meshes.values():
                m.add(p)
        sp = spectra.combine([spectra.shells(m.modes(), L, 32, f) for f, m in meshes.items()], L, 32)
        np.testing.assert_allclose(sp.pk, ref_sp.pk, rtol=1e-10)


def test_empty_mesh_is_refused():
    with pytest.raises(ValueError, match="the mesh is empty"):
        mesh.Mesh(L, 8).modes()


def test_reduce_without_mpi_keeps_the_mesh():
    m = mesh.Mesh(L, 8).add(np.full((3, 3), 10.0))
    assert m.reduce().weight == 3.0 and m.rho.sum() == pytest.approx(6.0)


def _paint_serial(rho, pos, box, shift=0.0):
    """:func:`mesh.paint` before R28: the slabs in numpy and the serial counting sort."""
    ng = rho.shape[0]
    pos = np.ascontiguousarray(pos)
    inv_cell = ng / box
    ix = (np.floor(pos[:, 0] * inv_cell - shift).astype(np.int64) % ng).astype(np.int32)
    order, starts = mesh._slab_order(ix, ng)
    mesh._paint(pos, np.empty(0), order, starts, ng, inv_cell, shift, rho)
    return rho


@pytest.mark.parametrize("ng, block", [(16, 37), (17, 1000), (32, 1 << 20)])
def test_the_parallel_slab_sort_paints_the_serial_mesh_bit_for_bit(monkeypatch, ng, block):
    """The blocks of the counting sort keep the particles of each slab in their order (R28), so every cell sums the
    same numbers in the same order."""
    rng = np.random.default_rng(ng)
    pos = rng.normal(50.0, 30.0, (20_000, 3))  # clustered, some beyond the faces of the box
    pos[:50, 0] = rng.choice([0.0, 100.0, -1e-12, 50.0], 50)
    monkeypatch.setattr(mesh, "SORT_BLOCK", block)
    for box, shift in ((100.0, 0.0), (100.0, 0.5), (25.0, 0.5)):  # unfolded, interlaced, folded by 4
        got = mesh.paint(np.zeros((ng,) * 3), pos, box, shift)
        assert np.array_equal(got, _paint_serial(np.zeros((ng,) * 3), pos, box, shift))
    order, starts = mesh._slab_order_blocks(pos, ng / 100.0, 0.0, ng, block)
    ix = (np.floor(pos[:, 0] * ng / 100.0).astype(np.int64) % ng).astype(np.int32)
    ref = mesh._slab_order(ix, ng)
    assert np.array_equal(order, ref[0]) and np.array_equal(starts, ref[1])
