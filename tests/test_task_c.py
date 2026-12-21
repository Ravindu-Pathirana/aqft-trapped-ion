"""Tests for Task C, phase estimation (task 2.5)."""

import numpy as np
import pytest
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator

from src.circuits import rotation_count
from src.metrics import probs, tvd
from src.noise import h2_like_noise
from src.tasks import task_c, task_c_circuit, task_c_distribution, task_c_inputs


def textbook_distribution(n, phi):
    """Phase estimation by direct summation: |sum_j exp(2 pi i j (phi - y/N)) / N|^2."""
    N = 2**n
    j = np.arange(N)
    amps = [np.exp(2j * np.pi * j * (phi - y / N)).sum() / N for y in range(N)]
    return np.abs(amps) ** 2


def as_array(dist):
    return np.array([dist[k] for k in sorted(dist)])


@pytest.mark.parametrize("x", range(16))
def test_phase_with_exact_n_bit_value_is_always_found(x):
    dist = task_c_distribution(4, None, x / 16)
    assert dist[format(x, "04b")] == pytest.approx(1.0)


@pytest.mark.parametrize("n", [1, 3, 6, 8])
def test_ideal_distribution_matches_textbook_formula(n):
    for phi in task_c_inputs(n):
        got = as_array(task_c_distribution(n, None, phi))
        assert np.allclose(got, textbook_distribution(n, phi), atol=1e-10)


@pytest.mark.parametrize("n, d", [(3, 2), (5, 3), (6, 6)])
def test_distribution_without_eigenstate_qubit_matches_full_circuit(n, d):
    for phi in task_c_inputs(n):
        full = Statevector(task_c_circuit(n, d, phi)).probabilities(range(n))
        assert np.allclose(as_array(task_c_distribution(n, d, phi)), full, atol=1e-10)


def test_measured_counts_follow_the_ideal_distribution():
    qc, ideal = task_c(5, None, 0.3141)
    counts = AerSimulator().run(qc, shots=100_000, seed_simulator=2026).result().get_counts()
    assert tvd(ideal, probs(counts)) < 0.01


@pytest.mark.parametrize("n, d", [(4, 2), (5, 3), (6, 6)])
def test_rotation_count(n, d):
    # one transform of degree d plus n untruncated controlled powers of U
    assert task_c_circuit(n, d, 0.3).count_ops()["cp"] == rotation_count(n, d) + n


def test_mean_tvd_falls_as_d_grows():
    n, phases = 7, task_c_inputs(7, k=20)
    ideal = [task_c_distribution(n, None, p) for p in phases]
    means = [
        np.mean([tvd(i, task_c_distribution(n, d, p)) for i, p in zip(ideal, phases)])
        for d in range(1, n + 1)
    ]
    assert all(b < a for a, b in zip(means, means[1:])), means
    assert means[-1] == pytest.approx(0.0, abs=1e-12)


def test_noise_model_applies_to_the_circuit():
    qc, ideal = task_c(5, None, 0.3141)
    sim = AerSimulator(noise_model=h2_like_noise(eps2q=0.05))
    counts = sim.run(qc, shots=20_000, seed_simulator=2026).result().get_counts()
    assert tvd(ideal, probs(counts)) > 0.1


def test_inputs_are_reproducible_distinct_and_in_range():
    phases = task_c_inputs(6)
    assert phases == task_c_inputs(6) != task_c_inputs(8)
    assert len(set(phases)) == 5
    assert all(0 <= p < 1 for p in phases)


@pytest.mark.parametrize("phi", [-0.1, 1.0, "0.5", float("nan")])
def test_rejects_phase_out_of_range(phi):
    with pytest.raises(ValueError):
        task_c_circuit(3, None, phi)
