import pathlib

import pytest
import sinter

from qecdec.memory import (binom_sigma, detectors_deterministic, estimate_crossing,
                           ler_table, memory_circuit, memory_tasks)


@pytest.mark.parametrize("d", [3, 5, 7])
def test_noiseless_detectors_deterministic(d):
    assert detectors_deterministic(memory_circuit(d, 0.01))


def test_noisy_dem_builds():
    memory_circuit(5, 0.01).detector_error_model(decompose_errors=True)


@pytest.fixture(scope="module")
def table():
    stats = sinter.collect(
        num_workers=16,
        tasks=memory_tasks([3, 5, 7], [0.003, 0.005, 0.007, 0.009, 0.011, 0.015]),
        decoders=["pymatching"],
        max_shots=400_000,
        max_errors=300,
    )
    return ler_table(stats)


def _z(table, d1, d2, p):
    """(LER_d2 - LER_d1)/sigma at p."""
    r1 = next(r for r in table[d1] if r[0] == p)
    r2 = next(r for r in table[d2] if r[0] == p)
    return (r2[1] - r1[1]) / (binom_sigma(r1[2], r1[3]) ** 2 + binom_sigma(r2[2], r2[3]) ** 2) ** 0.5


@pytest.mark.slow
def test_below_threshold_decreases_with_d(table):
    assert _z(table, 3, 5, 0.003) < -3
    assert _z(table, 5, 7, 0.003) < -3


@pytest.mark.slow
def test_above_threshold_increases_with_d(table):
    assert _z(table, 3, 5, 0.015) > 3
    assert _z(table, 5, 7, 0.015) > 3


@pytest.mark.slow
def test_crossing_in_expected_range(table):
    for a, b in [(3, 5), (5, 7)]:
        pc = estimate_crossing(table, a, b)
        assert pc is not None and 0.005 <= pc <= 0.011, (a, b, pc)
