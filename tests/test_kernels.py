"""The numba kernels run as plain Python give the compiled results (and let coverage see their lines)."""

import sys

import numpy as np
import pytest

from prod_dmo_nbody import parallel
from prod_dmo_nbody.analysis import mesh, spectra


@pytest.mark.parametrize("ng", [4, 5])
def test_paint_python_equals_compiled(monkeypatch, ng):
    rng = np.random.default_rng(ng)
    pos = rng.uniform(0, 10.0, (300, 3))
    w = rng.uniform(0.5, 1.5, 300)
    ref = mesh.paint(np.zeros((ng,) * 3), pos, 10.0, 0.5, w)
    monkeypatch.setattr(mesh, "_slab_order", mesh._slab_order.py_func)
    monkeypatch.setattr(mesh, "_paint_slab", mesh._paint_slab.py_func)
    monkeypatch.setattr(mesh, "_paint", mesh._paint.py_func)
    got = mesh.paint(np.zeros((ng,) * 3), pos, 10.0, 0.5, w)
    np.testing.assert_allclose(got, ref, rtol=1e-13, atol=1e-13)
    assert mesh.paint(np.zeros((ng,) * 3), pos, 10.0).sum() == pytest.approx(300)


def test_combine_and_shells_python_equal_compiled(monkeypatch):
    rng = np.random.default_rng(1)
    pos = rng.uniform(0, 10.0, (500, 3))
    m = mesh.Mesh(10.0, 6).add(pos)
    ref = m.modes()
    ref_sp = spectra.shells(ref, 10.0, 6)
    monkeypatch.setattr(mesh, "_combine", mesh._combine.py_func)
    monkeypatch.setattr(spectra, "_shell_sums", spectra._shell_sums.py_func)
    got = m.modes()
    np.testing.assert_allclose(got, ref, rtol=1e-12, atol=1e-12 * abs(ref).max())
    sp = spectra.shells(got, 10.0, 6)
    np.testing.assert_allclose(sp.pk, ref_sp.pk, rtol=1e-12)
    assert sp.n_modes.tolist() == ref_sp.n_modes.tolist()


def test_world_is_none_in_one_process(monkeypatch):
    assert parallel.world() is None
    monkeypatch.setitem(sys.modules, "mpi4py", None)
    assert parallel.world() is None
