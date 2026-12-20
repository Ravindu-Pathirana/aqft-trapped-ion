"""Tests for Task B, the Draper QFT adder (task 2.4)."""

import pytest
from qiskit_aer import AerSimulator

from src.circuits import rotation_count
from src.tasks import task_b, task_b_circuit, task_b_ideal_success, task_b_inputs


@pytest.mark.parametrize("a", range(8))
def test_exact_adder_is_correct_for_every_pair_n3(a):
    for b in range(8):
        assert task_b_ideal_success(3, None, a, b) == pytest.approx(1.0), (a, b)


@pytest.mark.parametrize("n, a, b", [(4, 9, 11), (5, 30, 7), (6, 45, 60)])
def test_noiseless_sampling_returns_the_sum(n, a, b):
    qc, expected = task_b(n, n, a, b)
    counts = AerSimulator().run(qc, shots=200, seed_simulator=2026).result().get_counts()
    assert counts == {expected: 200}
    assert expected == format((a + b) % 2**n, f"0{n}b")


@pytest.mark.parametrize("n, d", [(4, 2), (5, 3), (6, 2), (6, 6)])
def test_rotation_count(n, d):
    # two transforms of degree d plus n(n+1)/2 untruncated addition rotations
    qc = task_b_circuit(n, d, 1, 1)
    assert qc.count_ops()["cp"] == 2 * rotation_count(n, d) + n * (n + 1) // 2


def test_truncation_lowers_success_somewhere():
    probs = [task_b_ideal_success(5, 2, a, b) for a, b in task_b_inputs(5, k=10)]
    assert min(probs) < 0.99


def test_inputs_are_reproducible_distinct_and_in_range():
    pairs = task_b_inputs(4, k=5)
    assert pairs == task_b_inputs(4, k=5)
    assert len(set(pairs)) == 5
    assert all(0 <= a < 16 and 0 <= b < 16 for a, b in pairs)


@pytest.mark.parametrize("a, b", [(-1, 0), (0, 8), (1.5, 0)])
def test_rejects_operands_out_of_range(a, b):
    with pytest.raises(ValueError):
        task_b_circuit(3, None, a, b)