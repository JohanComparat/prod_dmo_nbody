import h5py
import numpy as np
import pytest

from prod_dmo_nbody.analysis import hmf
from prod_dmo_nbody.io import atomic, schema, store

ROOT = {"run_id": "c00_L1334_N0315", "output": 131, "a": 1.0, "z": 0.0, "code_version": "0.1.0", "suite_sha256": "x"}


def hmf_group(mdef="200m"):
    edges = np.array([1e12, 1e13, 1e14])
    return hmf.group(mdef, np.array([10, 0]), np.array([3e13, 0.0]), edges, 1e9, 1e10)


def test_atomic_write_leaves_the_old_file_on_an_error(tmp_path):
    p = tmp_path / "a.txt"
    atomic.write_text(p, "old")
    with pytest.raises(RuntimeError), atomic.atomic_path(p) as tmp:
        tmp.write_text("half")
        raise RuntimeError("killed")
    assert p.read_text() == "old"
    assert [x.name for x in tmp_path.iterdir()] == ["a.txt"]
    atomic.write_json(tmp_path / "sub" / "b.json", {"x": 1})
    assert (tmp_path / "sub" / "b.json").read_text() == '{\n "x": 1\n}\n'


def test_store_round_trip(tmp_path):
    p = store.write(tmp_path / "out_131.h5", ROOT, [hmf_group("200m"), hmf_group("vir")])
    attrs, groups = store.read(p)
    assert attrs["format"] == schema.FORMAT and attrs["output"] == 131
    g = {x.path: x for x in groups}["hmf/200m"]
    assert g.attrs["mass_definition"] == "200m" and g.data["counts"].units == "1"
    assert g.data["dndlnm"].data[0] == pytest.approx(10 / (1e9 * np.log(10)))
    assert np.isnan(g.data["mean_mass"].data[1])
    assert store.check(p) == []
    with h5py.File(p) as f:
        assert f["hmf/vir/dndlnm"].attrs["units"] == "(Mpc/h)^-3"


def test_store_refuses_every_schema_problem(tmp_path):
    g = hmf_group()
    g.data["dndlnm"] = store.Column(np.array([np.nan, 1.0]), "(Mpc/h)^-3")
    g.data["counts"] = store.Column(np.array([1.0, 2.0]), "1")
    g.data["mass_edges"] = store.Column(np.array([1e12, 1e13]), "Msun/h")
    g.data["dndlnm_err"] = store.Column(np.zeros(2), "Mpc^-3")
    del g.data["mean_mass"]
    g.attrs["mass_definition"] = "vir"
    with pytest.raises(schema.SchemaError) as err:
        store.write(tmp_path / "x.h5", {k: v for k, v in ROOT.items() if k != "z"}, [g, g])
    msg = str(err.value)
    for part in ["root: missing attribute 'z'", "hmf/200m: written twice", "missing dataset 'mean_mass'",
                 "mass_definition = 'vir', expected '200m'", "dndlnm: 1 non-finite values",
                 "counts: dtype float64, expected kind 'i'", "units 'Mpc^-3', expected '(Mpc/h)^-3'",
                 "'mass_edge' has 2 entries, expected 2 + 1"]:
        assert part in msg
    assert not (tmp_path / "x.h5").exists()


def test_schema_refuses_unknown_groups_shapes_and_formats():
    with pytest.raises(schema.SchemaError, match="group 'hmf/180m' has no schema"):
        schema.find("hmf/180m")
    data = {"index": (np.zeros(3, np.int32), "1"), "delta": (np.zeros(3, complex), "(Mpc/h)^3"),
            "extra": (np.zeros(3), "1")}
    probs = schema.validate("spectra/modes", data, {"kmax": 0.1, "ng": 8})
    assert probs == ["spectra/modes: dataset 'extra' is not in the schema",
                     "spectra/modes/index: 1 dimensions, expected 2 ('mode', 'xyz')"]
    assert schema.validate_root({**ROOT, "format": "other/1"}) == [
        "root: format 'other/1', expected 'prod_dmo_nbody.products/1'"]
    assert schema.find("spectra/hh/500c")[1] == "500c"


def test_check_reports_a_tampered_file(tmp_path):
    p = store.write(tmp_path / "o.h5", ROOT, [hmf_group()])
    with h5py.File(p, "r+") as f:
        f["hmf/200m/dndlnm"].attrs["units"] = "Mpc^-3"
        f.create_group("hmf/180m").create_dataset("x", data=[1.0])
        f["hmf/180m/x"].attrs["units"] = "1"
        f["hmf/180m/x"].attrs["description"] = ""
    assert store.check(p) == ["group 'hmf/180m' has no schema",
                              "hmf/200m/dndlnm: units 'Mpc^-3', expected '(Mpc/h)^-3'"]
