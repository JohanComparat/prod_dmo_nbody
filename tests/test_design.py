import os
import re
from pathlib import Path

import numpy as np
import pytest

from prod_dmo_nbody.suite import design, geometry

PAPER = Path(os.environ.get("PDN_PAPER_REPO", Path.home() / "software" / "ggah_mod_technical_paper"))
APPENDIX = PAPER / "sections" / "23_appendix_halo_suite.tex"


def test_design_has_planck_ten_axial_sixteen_corners():
    pts = design.design()
    assert [p["id"] for p in pts] == [f"c{i:02d}" for i in range(27)]
    stages = [p["stage"] for p in pts]
    assert stages.count("fiducial") == 1 and stages.count("axial") == 10 and stages.count("corners") == 16


def test_axial_points_move_one_parameter_to_a_face():
    pts = design.design()
    for p in pts[1:11]:
        moved = [n for n in design.NAMES if p[n] != design.PLANCK[n]]
        assert len(moved) == 1
        assert p[moved[0]] in design.BOX[moved[0]]


def test_corners_are_the_half_fraction_e_equals_abcd():
    corners = design.design()[11:]
    signs = np.array([[1 if p[n] == design.BOX[n][1] else -1 for n in design.NAMES] for p in corners])
    assert np.all(signs[:, 4] == np.prod(signs[:, :4], axis=1))
    assert len({tuple(s) for s in signs}) == 16


def test_fixed_parameters_and_ln10as():
    for p in design.design():
        assert (p["w0"], p["wa"], p["m_nu_eV"], p["omega_k"]) == (-1.0, 0.0, 0.0, 0.0)
        assert p["ln10A_s"] == pytest.approx(np.log(10 * p["A_s_1e9"]))
    assert design.design()[0]["ln10A_s"] == pytest.approx(design.LN10AS_PLANCK)


@pytest.mark.paper
@pytest.mark.skipif(not APPENDIX.exists(), reason=f"paper not found at {APPENDIX} (set PDN_PAPER_REPO)")
def test_design_matches_the_paper_table():
    rows = re.findall(r"^(c\d\d) & (\w+) & ([\d.]+) & ([\d.]+) & ([\d.]+) & ([\d.]+) & ([\d.]+) & ([\d.]+) &",
                      APPENDIX.read_text(), re.M)
    assert len(rows) == 27
    sigma8 = geometry.feasibility()["sigma8"]
    for p, row in zip(design.design(), rows, strict=True):
        assert row[0] == p["id"] and row[1] == p["stage"]
        om, ob, h, ns, as9, s8 = map(float, row[2:])
        assert (p["omega_m"], p["omega_b"], p["h"], p["n_s"]) == pytest.approx((om, ob, h, ns), abs=1e-4)
        assert p["A_s_1e9"] == pytest.approx(as9, abs=1e-3)
        assert sigma8[p["id"]] == pytest.approx(s8, abs=1e-3)


@pytest.mark.slow
def test_sigma8_from_camb_agrees_with_the_frozen_values():
    camb = pytest.importorskip("camb")
    frozen = geometry.feasibility()["sigma8"]
    for p in design.design():
        if p["id"] not in ("c00", "c01", "c12", "c21"):  # Planck and the extremes of sigma_8
            continue
        h = p["h"]
        pars = camb.set_params(H0=100 * h, ombh2=p["omega_b"] * h * h, omch2=(p["omega_m"] - p["omega_b"]) * h * h,
                               mnu=0, num_massive_neutrinos=0, As=p["A_s_1e9"] * 1e-9, ns=p["n_s"],
                               WantTransfer=True, kmax=20, redshifts=[0.0])
        assert camb.get_results(pars).get_sigma8_0() == pytest.approx(frozen[p["id"]], rel=1e-3)
