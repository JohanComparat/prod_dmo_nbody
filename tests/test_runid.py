import pytest

from prod_dmo_nbody.suite import runid


def test_gadget_and_pkdgrav_ids_round_trip():
    assert runid.make("c00", "L0262_N1764") == "c00_L0262_N1764"
    rid = runid.make("c00", "L0262_N1764", "pkdgrav3", 0.06)
    assert rid == "c00_L0262_N1764_pkd006"
    assert runid.parse(rid) == runid.RunId("c00", "L0262_N1764", "pkdgrav3", 0.06)
    assert runid.parse("c13_L2896_N0420").code == "gadget4"
    assert runid.parse("c13_L2896_N0420").ics_from is None


def test_a_twin_starts_from_its_pkdgrav_run():
    rid = runid.make("c00", "L1334_N0315", twin=True)
    assert rid == "c00_L1334_N0315_twin000"
    assert runid.parse(rid) == runid.RunId("c00", "L1334_N0315", "gadget4", 0.0, True)
    assert runid.parse(rid).ics_from == "c00_L1334_N0315_pkd000"
    with pytest.raises(ValueError, match="a twin is a GADGET-4 run started from the initial conditions of a "
                                         "PKDGRAV3 run"):
        runid.make("c00", "L1334_N0315", "pkdgrav3", twin=True)


@pytest.mark.parametrize("bad", ["c0_L0262_N1764", "c00_L262_N1764", "c00_L0262_N1764_pkd06",
                                 "c00_L0262_N1764_twin006", "x"])
def test_malformed_ids_are_refused(bad):
    with pytest.raises(ValueError, match="malformed run id"):
        runid.parse(bad)


def test_massive_neutrinos_need_pkdgrav3_and_codes_are_checked():
    with pytest.raises(ValueError, match="massless-neutrino"):
        runid.make("c00", "L0262_N1764", "gadget4", 0.06)
    with pytest.raises(ValueError, match="unknown N-body code"):
        runid.make("c00", "L0262_N1764", "abacus")
