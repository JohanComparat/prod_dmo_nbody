import pytest

from prod_dmo_nbody.suite import runid


def test_gadget_and_pkdgrav_ids_round_trip():
    assert runid.make("c00", "L0262_N1764") == "c00_L0262_N1764"
    rid = runid.make("c00", "L0262_N1764", "pkdgrav3", 0.06)
    assert rid == "c00_L0262_N1764_pkd006"
    assert runid.parse(rid) == runid.RunId("c00", "L0262_N1764", "pkdgrav3", 0.06)
    assert runid.parse("c13_L2896_N0420").code == "gadget4"


@pytest.mark.parametrize("bad", ["c0_L0262_N1764", "c00_L262_N1764", "c00_L0262_N1764_pkd06", "x"])
def test_malformed_ids_are_refused(bad):
    with pytest.raises(ValueError, match="malformed run id"):
        runid.parse(bad)


def test_massive_neutrinos_need_pkdgrav3_and_codes_are_checked():
    with pytest.raises(ValueError, match="massless-neutrino"):
        runid.make("c00", "L0262_N1764", "gadget4", 0.06)
    with pytest.raises(ValueError, match="unknown N-body code"):
        runid.make("c00", "L0262_N1764", "abacus")
