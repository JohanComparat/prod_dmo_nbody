import pytest
import yaml

from prod_dmo_nbody.suite import geometry, spec


@pytest.fixture(scope="module")
def frozen():
    return spec.load()


def test_committed_suite_agrees_with_the_code():
    assert spec.check() == []


def test_272_runs_by_stage_with_the_budget_less_the_dropped_runs_plus_d44(frozen):
    t = frozen["totals"]
    assert [t[s]["runs"] for s in spec.STAGES] == [18, 64, 160, 30]
    assert t["all"]["runs"] == len(frozen["runs"]) == 272
    assert t["all"]["core_hours"] == pytest.approx(4.86e7, rel=5e-3)
    assert t["all"]["h100_hours"] == pytest.approx(5485, abs=1)
    feas = geometry.feasibility()
    dropped = sum(h for r, h in feas["core_hours"].items()
                  if r[:3] in spec.DROPPED and r[4:] not in spec.DROPPED_KEEP)
    assert dropped == pytest.approx(2.77e6, rel=5e-3)
    d30 = feas["totals"]["core_hours_total"] - dropped  # 4.46e7, the suite of D39
    assert t["all"]["core_hours"] - d30 == pytest.approx(3.95e6, rel=5e-3)  # D44


def test_run_ids_are_unique_and_priorities_follow_stage_then_cost(frozen):
    runs = frozen["runs"]
    assert len({r["id"] for r in runs}) == 272
    assert [r["priority"] for r in runs] == list(range(272))
    keys = [(spec.STAGES.index(r["stage"]), r["predicted"]["core_hours"]) for r in runs]
    assert keys == sorted(keys)
    assert runs[0]["id"] == "c00_L1334_N0315"  # the pilot


def test_every_ratio_geometry_runs_at_every_cosmology_but_the_dropped_ones(frozen):
    ratio = [g["name"] for g in frozen["geometries"] if g["set"] == "ratio"]
    gadget = [r for r in frozen["runs"] if r["code"] == "gadget4"]
    assert spec.DROPPED == ("c03", "c04", "c07", "c08") and spec.DROPPED_KEEP == ("L1334_N0315",)
    assert frozen["policies"]["cosmologies"] == {"dropped": list(spec.DROPPED),
                                                 "dropped_keep": list(spec.DROPPED_KEEP)}
    assert len(frozen["cosmologies"]) == 27
    for g in ratio:
        kept = [f"c{i:02d}" for i in range(27) if g in spec.DROPPED_KEEP or f"c{i:02d}" not in spec.DROPPED]
        assert sorted(r["cosmology"] for r in gadget if r["geometry"] == g) == kept
    assert sorted(r["geometry"] for r in gadget if r["cosmology"] == "c03") == ["L1334_N0315"]
    reference = [r for r in gadget if r["geometry"] not in ratio]
    assert len(reference) == 8 and {r["cosmology"] for r in reference} == {"c00"}


def test_neutrino_runs_are_the_planck_ratio_boxes_at_three_masses(frozen):
    nu = [r for r in frozen["runs"] if r["stage"] == "neutrinos"]
    assert sorted({r["m_nu_eV"] for r in nu}) == [0.0, 0.06, 0.3]
    assert all(r["code"] == "pkdgrav3" and r["cosmology"] == "c00" and r["nodes"] == 1 for r in nu)


def test_policies_lightcones_everywhere_full_catalogues_for_planck_gadget(frozen):
    assert all(r["lightcone"] for r in frozen["runs"])
    full = [r["id"] for r in frozen["runs"] if r["catalogues"] == "full"]
    assert len(full) == 18
    assert all(r.startswith("c00_") and "_pkd" not in r for r in full)


def test_every_run_starts_from_fixed_amplitudes(frozen):
    assert frozen["policies"]["initial_conditions"] == {"fixed_amplitudes": True, "mirrored_phases": False}


def test_outputs_block(frozen):
    o = frozen["outputs"]
    assert o["n"] == len(o["a"]) == 132 and o["max_size_timestep"] == 0.006 and o["a_begin"] == 0.02


def test_write_then_check_in_a_temporary_file(tmp_path):
    path = tmp_path / "suite.yaml"
    digest = spec.write(path)
    assert digest == spec.sha256(path)
    assert spec.check(path) == []
    assert not list(tmp_path.glob("*.tmp"))
    data = yaml.safe_load(path.read_text())
    data["seed"] = 1
    path.write_text(yaml.safe_dump(data))
    assert spec.check(path) == ["seed"]


def test_load_refuses_another_format(tmp_path):
    path = tmp_path / "other.yaml"
    path.write_text("format: something-else\n")
    with pytest.raises(ValueError, match="not a suite specification"):
        spec.load(path)


def test_run_lookup(frozen):
    assert spec.run(frozen, "c00_L0574_N5760")["nodes"] == 72
    with pytest.raises(KeyError, match="not in the suite"):
        spec.run(frozen, "c99_L0574_N5760")
