"""Accretion rates: the crossing time, the main progenitors, the state between outputs and the two groups."""

import numpy as np
import pytest

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.analysis import accretion as acc
from prod_dmo_nbody.io import rockstar
from prod_dmo_nbody.suite import spec

OM, H = cosmology.OMEGA_M, cosmology.H
GAMMA0 = 2.05
M_P = 1e8


def test_crossing_time():
    # 2 R / V with V^2 = G M / R and M / R^3 = (4 pi / 3) 200 rho_m: G in Mpc (km/s)^2 / Msun, rho_m in Msun / Mpc^3
    g, rho = 4.30091e-9, OM * cosmology.RHO_CRIT * H**2
    t = 2.0 / np.sqrt(g * 4.0 * np.pi / 3.0 * 200.0 * rho) * cosmology.GYR_KM_S_MPC
    assert acc.crossing_time(1.0, OM, H) == pytest.approx(t, rel=1e-4)
    assert acc.crossing_time(1.0, OM, H) == pytest.approx(5.194, abs=1e-3)
    assert acc.crossing_time(0.25, OM, H) == pytest.approx(acc.crossing_time(1.0, OM, H) / 8.0)


def test_main_progenitors():
    #          halo of the output before:  0    1    2    3    4
    desc = np.array([10, 11, 10, -1, 10])
    mvir = np.array([1e12, 5e11, 3e12, 9e13, 3e12])
    prog = acc.main_progenitors(desc, mvir, np.array([11, 10, 12]))
    assert prog.tolist() == [1, 2, -1]  # 10 has three progenitors: the most massive, the first of two equal ones
    assert acc.main_progenitors(np.zeros(0), np.zeros(0), np.array([1, 2])).tolist() == [-1, -1]
    assert acc.main_progenitors(desc, mvir, np.zeros(0)).tolist() == []


def test_lag_column():
    a = np.array([0.9, 0.8, 0.66, 0.5])  # the output one crossing time (5.19 Gyr) before a = 1 is at a = 0.66
    assert acc.lag_column(1.0, a, OM, H) == 2
    assert acc.lag_column(1.0, a[:2], OM, H) is None and acc.lag_column(1.0, np.zeros(0), OM, H) is None


class Chain:
    """Haloes that grow as M = M0 a^GAMMA0 over the outputs of the suite, their identifiers shuffled at each output.

    Halo 0 is a subhalo at output `SUB`; halo 1 has no progenitor before output `BORN`.
    """

    SUB, BORN = 60, 50

    def __init__(self, n=400, seed=1):
        self.a = np.array(spec.load(spec.DEFAULT_PATH)["outputs"]["a"])
        self.rng = np.random.default_rng(seed)
        self.m0 = 10.0 ** self.rng.uniform(12.5, 15.0, n)
        self.n = n
        self.ids = {}

    def state(self, k):
        present = np.arange(self.n) if k >= self.BORN else np.delete(np.arange(self.n), 1)
        ids = np.full(self.n, -1, np.int64)
        ids[present] = 1000 * k + self.rng.permutation(len(present))
        self.ids[k] = ids
        m = self.m0[present] * self.a[k] ** GAMMA0
        mass = np.stack([m, 1.1 * m, 0.8 * m, 0.6 * m], axis=1)
        host = np.ones(len(present), bool)
        if k == self.SUB:
            host[0] = False
        return acc.State(k, float(self.a[k]), ids[present], host, mass)

    def desc(self, k):
        """Return the descendants in output k + 1 of the haloes of output k, in the order of its state."""
        here = self.ids[k] >= 0
        return self.ids[k + 1][here]


def test_a_chain_of_outputs_gives_its_growth_rate():
    ch = Chain()
    prev = ch.state(1)
    first_dyn, widths = None, []
    for k in range(2, len(ch.a)):
        cur = ch.state(k)
        groups, info = acc.groups(cur, prev, ch.desc(k - 1), omega_m=OM, h=H, particle_mass=M_P)
        by = {g.path: g for g in groups}
        assert all(g.problems() == [] for g in groups)
        dlna = np.log(ch.a[k] / ch.a[k - 1])
        for mdef in ("vir", "200m", "200c", "500c"):
            g = by[f"accretion/{mdef}"]
            n = g.data["n_halos"].data
            # halo 1 has no progenitor at BORN; halo 0 is a subhalo at SUB and has one as progenitor after it
            lost = (k == ch.BORN) + (k == ch.SUB) + (k == ch.SUB + 1)
            assert n.sum() == len(cur.id) - lost and g.attrs["dlna"] == pytest.approx(dlna)
            np.testing.assert_allclose(g.data["mean_dlnm"].data[n > 0], GAMMA0 * dlna, rtol=1e-9)
            np.testing.assert_allclose(g.data["mean_dlnm_final"].data[g.data["n_halos_final"].data > 0],
                                       GAMMA0 * dlna, rtol=1e-9)
            assert np.nanmax(g.data["sigma_dlnm"].data) < 1e-9
            assert g.data["n_no_progenitor"].data.sum() == (k == ch.BORN)
            assert g.data["n_sub_progenitor"].data.sum() == (k == ch.SUB + 1)
            dt = cosmology.cosmic_time(ch.a[k], OM, H) - cosmology.cosmic_time(ch.a[k - 1], OM, H)
            assert g.attrs["dt_gyr"] == pytest.approx(dt) and 0.045 < dt < 0.115  # outputs 50 to 110 Myr apart
        assert info["accretion_linked"] == len(cur.id) - (k == ch.BORN) - (k == ch.SUB)
        widths.append(cur.history.shape[1])
        if "accretion_dyn/200m" in by:
            first_dyn = first_dyn or k
            d = by["accretion_dyn/200m"]
            j = d.attrs["output_previous"]
            assert info["accretion_dyn_output"] == j and abs(d.attrs["lag_over_t_dyn"] - 1.0) < acc.LAG_TOLERANCE
            n = d.data["n_halos"].data
            np.testing.assert_allclose(d.data["mean_gamma"].data[n >= 5], GAMMA0, rtol=1e-5)
            np.testing.assert_allclose(d.data["gamma50"].data[n >= 5], GAMMA0, rtol=1e-5)
            assert d.data["counts"].data.sum() == n.sum() == d.data["counts_min"].data.sum()
            assert d.data["counts"].data[:, 70].sum() == n.sum()  # the bin of Gamma_dyn from 2.0 to 2.1 holds 2.05
            assert d.data["n_sub_progenitor"].data.sum() == (j == ch.SUB)
            assert d.data["n_no_progenitor"].data.sum() == (j < ch.BORN <= k)
            assert n.sum() == len(cur.id) - (k == ch.SUB) - (j == ch.SUB) - (j < ch.BORN <= k)
        prev = cur
    # the first output with an output within 0.25 crossing times of one before (z = 4, 0.79 t_dyn after z = 5), and
    # the longest history kept, that of the last output
    assert first_dyn == 5 and 1.0 / ch.a[first_dyn] - 1.0 == pytest.approx(4.0, abs=0.01)
    assert max(widths) == 66 == widths[-1]


def test_the_midpoint_mass_cancels_the_noise_of_the_masses():
    rng = np.random.default_rng(5)
    n, dlnm, sigma = 400_000, 0.02, 0.1
    true = 10.0 ** (11.5 - np.log10(rng.uniform(0.0, 1.0, n)) / 0.9)  # dn/dln M proportional to M^-0.9
    before = true * np.exp(-0.5 * dlnm + rng.normal(0.0, sigma, n))
    now = true * np.exp(0.5 * dlnm + rng.normal(0.0, sigma, n))
    st = acc.interval_statistics(now, before, np.ones(n, bool))
    bins = slice(35, 40)  # 10^12.5 to 10^13 Msun/h, ten times the smallest mass drawn
    assert st["n_halos"][bins].min() > 2000
    pull = (st["mean_dlnm"][bins] - dlnm) / st["err_mean_dlnm"][bins]
    assert np.abs(pull).max() < 3.0
    np.testing.assert_allclose(st["sigma_dlnm"][bins], np.sqrt(2.0) * sigma, rtol=0.03)
    # the selection on a noisy mass moves the mean by 0.9 sigma^2 = 0.009, up in the final mass, down in the initial
    np.testing.assert_allclose(st["mean_dlnm_final"][bins] - dlnm, 0.009, atol=0.003)
    np.testing.assert_allclose(st["mean_dlnm_initial"][bins] - dlnm, -0.009, atol=0.003)


def test_dyn_statistics_counts_and_cuts():
    m_min = 50 * M_P
    m = np.full(12, 4e10)
    prog = np.array([2e10] * 6 + [1e9, -2e10, np.nan, 2e10, 2e10, 1e-3])
    m[9] = 1e9  # below the smallest mass: left out
    st = acc.dyn_statistics(m, prog, np.log(2.0), m_min)
    b = int(np.digitize(4e10, acc.MASS_EDGES)) - 1
    assert st["n_halos"][b] == 9 == st["n_halos"].sum() and st["n_below_min"][b] == 2
    assert st["n_sub_progenitor"][b] == 1 and st["n_no_progenitor"][b] == 1
    assert st["gamma50"][b] == pytest.approx(1.0) and st["counts"][b].sum() == 9 and st["counts_min"][b].sum() == 7
    assert st["n_clipped"] == 1 and st["counts"][b, -1] == 1  # ln(4e13) / ln 2 = 45 goes to the last bin
    few = acc.dyn_statistics(m[:3], prog[:3], np.log(2.0), m_min)
    assert few["n_halos"][b] == 3 and np.isnan(few["gamma50"][b]) and np.isnan(few["mean_gamma"][b])


def catalogue(ids, desc, mvir, rng, sub=()):
    """Return a catalogue in Rockstar's columns: haloes far apart, those of `sub` inside the first one."""
    n = len(ids)
    cat = {c: np.zeros(n) for c in rockstar.COLUMNS}
    mvir = np.array(mvir, float)
    mvir[list(sub)] = 0.5 * mvir[0]
    cat.update({"ID": np.asarray(ids, float), "DescID": np.asarray(desc, float), "Mvir": mvir, "M200b": 1.1 * mvir,
                "M200c": 0.8 * mvir, "M500c": 0.6 * mvir, "Rvir": np.full(n, 300.0),
                "X": 5.0 * (np.arange(n) % 20) + 1.0, "Y": 5.0 * (np.arange(n) // 20) + 1.0, "Z": np.full(n, 1.0)})
    for i in sub:
        cat["X"][i], cat["Y"][i] = cat["X"][0] + 0.1, cat["Y"][0]
    return cat


def write_chain(directory, outputs, n=60, seed=2):
    """Write the catalogues of a chain of `outputs` (scale factors) growing as a^GAMMA0; return their paths."""
    rng = np.random.default_rng(seed)
    m0 = 10.0 ** rng.uniform(12.5, 14.0, n)
    ids = {k: 1000 * k + rng.permutation(n) for k in range(1, len(outputs) + 1)}
    paths = {}
    for k, a in enumerate(outputs, start=1):
        desc = ids[k + 1] if k < len(outputs) else np.full(n, -1)
        cat = catalogue(ids[k], desc, m0 * a**GAMMA0, rng)
        order = rng.permutation(n)
        paths[k] = rockstar.write_out_list(directory / f"out_{k}.list", a, {c: v[order] for c, v in cat.items()})
    return paths


def same_groups(one, two):
    assert [g.path for g in one] == [g.path for g in two]
    for g1, g2 in zip(one, two, strict=True):
        assert g1.attrs == g2.attrs and list(g1.data) == list(g2.data)
        for name in g1.data:
            np.testing.assert_array_equal(g1.data[name].data, g2.data[name].data)


def test_the_stage_and_the_kept_catalogues_give_the_same_groups(tmp_path):
    box = 100.0
    a = np.linspace(0.3, 1.0, 12)  # 0.064 apart: one crossing time before a = 1 is a = 0.66, closest to 0.682
    paths = write_chain(tmp_path, a)
    kept = {k: (ak, groups, info) for k, ak, groups, info in acc.from_catalogues(
        tmp_path, box=box, omega_m=OM, h=H, particle_mass=M_P)}
    assert list(kept) == list(range(1, 13)) and kept[1][1] == []
    states = tmp_path / "states"
    for k in range(1, 13):
        cat = rockstar.read(paths[k])
        pos = np.stack([cat["X"], cat["Y"], cat["Z"]], axis=1)
        up = rockstar.ultimate_hosts(pos, 1e-3 * cat["Rvir"], cat["Mvir"], box)
        task = acc.Task(k, paths[k - 1] if k >= 2 else None, states, H)
        groups, info = acc.run(task, cat, up, rockstar.scale_factor(paths[k]), box=box, omega_m=OM,
                               particle_mass=M_P)
        same_groups(groups, kept[k][1])
        assert "accretion_history_reset" not in info and info["accretion_state_bytes"] > 0
        assert acc.state_path(states, k).name == f"mainbranch_{k:03d}.h5" and acc.state_path(states, k).exists()
    last = {g.path: g for g in kept[12][1]}
    assert list(last) == [f"accretion/{m}" for m in ("vir", "200m", "200c", "500c")] + ["accretion_dyn/200m"]
    d = last["accretion_dyn/200m"]
    assert d.attrs["output_previous"] == 7 and d.attrs["a_previous"] == pytest.approx(a[6], abs=1e-6)
    n = d.data["n_halos"].data
    assert n.sum() == 60
    np.testing.assert_allclose(d.data["gamma50"].data[n >= 5], GAMMA0, rtol=1e-4)  # six digits in the catalogues
    g = last["accretion/200m"]
    np.testing.assert_allclose(g.data["mean_dlnm"].data[g.data["n_halos"].data > 0], GAMMA0 * g.attrs["dlna"],
                               rtol=2e-3)


def test_state_file_and_the_reasons_to_start_the_history_again(tmp_path):
    box, rng = 100.0, np.random.default_rng(3)
    ids, mvir = np.arange(40, 50), 10.0 ** rng.uniform(12, 13, 10)
    path = rockstar.write_out_list(tmp_path / "out_4.list", 0.5, catalogue(ids, ids + 100, mvir, rng, sub=(3,)))
    st, desc = acc.catalogue_state(path, 4, box)
    assert st.output == 4 and st.a == 0.5 and st.host.tolist() == [True] * 3 + [False] + [True] * 6
    assert desc.tolist() == (ids + 100).tolist() and st.history.shape == (10, 0)
    np.testing.assert_allclose(st.mass[:, acc.I200M], 1.1 * st.mass[:, 0], rtol=1e-5)
    # without a state file
    got, d, reason = acc.previous_state(path, tmp_path, 5, box)
    assert reason == "no state of output 4" and got.history.shape == (10, 0)
    # with it, in another order than the catalogue, and with a history
    order = rng.permutation(10)
    kept = acc.State(4, 0.5, st.id[order], st.host[order], st.mass[order], np.array([3, 2]), np.array([0.45, 0.4]),
                     rng.uniform(1e12, 1e13, (10, 2)).astype(np.float32))
    assert kept.write(acc.state_path(tmp_path, 4)) == tmp_path / "mainbranch_004.h5"
    got, d, reason = acc.previous_state(path, tmp_path, 5, box)
    assert reason is None and got.outputs.tolist() == [3, 2] and got.nbytes == kept.nbytes
    np.testing.assert_array_equal(got.history, kept.history)
    assert d.tolist() == (got.id + 100).tolist()
    # a state of other haloes
    acc.State(4, 0.5, st.id + 1, st.host, st.mass).write(acc.state_path(tmp_path, 4))
    got, d, reason = acc.previous_state(path, tmp_path, 5, box)
    assert reason == "the haloes of out_4.list are not those of its state" and got.id.tolist() == ids.tolist()
    # a catalogue without descendants: Rockstar ran unlinked
    rockstar.write_out_list(path, 0.5, catalogue(ids, np.full(10, -1), mvir, rng))
    assert acc.previous_state(path, tmp_path, 5, box) == (None, None, None)
    (tmp_path / "mainbranch_004.h5").unlink()
    assert acc.previous_state(path, tmp_path, 5, box) == (None, None, None)
    # a file of another format
    import h5py

    with h5py.File(tmp_path / "other.h5", "w") as f:
        f.attrs["format"] = "something/1"
    with pytest.raises(ValueError, match=r"format 'something/1', expected 'prod_dmo_nbody.mainbranch/1'"):
        acc.State.read(tmp_path / "other.h5")


def test_a_missing_catalogue_starts_the_history_again(tmp_path):
    paths = write_chain(tmp_path, np.linspace(0.3, 1.0, 12))
    paths[7].unlink()
    out = {k: [g.path for g in groups] for k, _, groups, _ in acc.from_catalogues(
        tmp_path, box=100.0, omega_m=OM, h=H, particle_mass=M_P)}
    assert 7 not in out and out[8] == [] and len(out[6]) == 5 and len(out[9]) == 4
    # the history starts again at output 8 (a = 0.745), which is 0.75 crossing times before the last output
    assert all("accretion_dyn/200m" not in out[k] for k in (9, 10, 11)) and "accretion_dyn/200m" in out[12]
    assert acc.catalogue_outputs(tmp_path) == {k: p for k, p in paths.items() if k != 7}
