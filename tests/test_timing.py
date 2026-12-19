"""The phase clock of the analysis (:class:`prod_dmo_nbody.timing.PhaseClock`) and the parts kept across jobs."""

import time

import pytest

from prod_dmo_nbody import timing
from prod_dmo_nbody.stages.nbody import earlier_parts


class FakeComm:
    """A communicator of two ranks: :meth:`allgather` returns this rank's object and the other's next one."""

    def __init__(self, *theirs):
        self.theirs = list(theirs)

    def allgather(self, mine):
        return [mine, self.theirs.pop(0)]


def test_a_phase_entered_twice_sums_its_seconds_and_keeps_the_last_peak():
    clock = timing.PhaseClock()
    for _ in range(2):
        with clock("paint"):
            time.sleep(0.01)
    with clock("fft"):
        pass
    assert list(clock.seconds) == ["paint", "fft"]
    assert clock.seconds["paint"] >= 0.02 and clock.seconds["fft"] < clock.seconds["paint"]
    assert clock.rss_gib["fft"] >= clock.rss_gib["paint"] > 0  # ru_maxrss never falls
    assert clock.cpu_s["paint"] < clock.seconds["paint"]  # asleep: little CPU


def test_the_cpu_time_of_a_phase_counts_its_threads():
    import numpy as np

    clock = timing.PhaseClock()
    with clock("work"):
        np.linalg.eigvalsh(np.random.default_rng(1).standard_normal((300, 300)) + np.eye(300))
    assert clock.cpu_s["work"] > 0


def test_a_phase_that_raises_is_timed_and_the_error_passes():
    clock = timing.PhaseClock()
    with pytest.raises(ValueError), clock("read"):
        raise ValueError("bad file")
    assert "read" in clock.seconds


def test_the_info_takes_each_phase_at_its_largest_over_the_ranks():
    clock = timing.PhaseClock()
    clock.seconds, clock.rss_gib = {"read": 1.0, "paint": 5.0}, {"read": 2.0, "paint": 3.0}
    other = timing.PhaseClock()
    clock.cpu_s = {"read": 1.0, "paint": 40.0}
    other.seconds, other.rss_gib = {"read": 4.0, "bnl": 2.5}, {"read": 7.0, "bnl": 7.5}
    other.cpu_s = {"read": 3.0, "bnl": 10.0}
    info = clock.as_info(FakeComm(other.seconds, other.cpu_s, other.rss_gib))
    assert info["phases_s"] == {"read": 4.0, "paint": 5.0, "bnl": 2.5}
    assert info["phases_rss_gib"] == {"read": 7.0, "paint": 3.0, "bnl": 7.5}
    assert info["phases_cpu_s"] == {"read": 4.0, "paint": 40.0, "bnl": 10.0}  # the CPU time adds over the ranks
    assert clock.as_info()["phases_s"] == {"read": 1.0, "paint": 5.0}


def test_no_clock_times_nothing():
    with timing.phase(None, "read"):
        pass


def test_the_parts_of_earlier_jobs_are_carried_with_their_job_and_hash():
    assert earlier_parts(None) == []
    rec = {"provenance": {"job_id": "17", "git_hash": "abc"},
           "info": {"earlier_parts": [{"part": 1, "job_id": "16", "git_hash": "abb"}], "parts": [{"part": 2}]}}
    assert earlier_parts(rec) == [{"part": 1, "job_id": "16", "git_hash": "abb"},
                                  {"part": 2, "job_id": "17", "git_hash": "abc"}]
