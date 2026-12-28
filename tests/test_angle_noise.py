"""Angle-dependent two-qubit error: rules, noise and fast sampler (task 4.3)."""

import numpy as np
import pytest
from qiskit.quantum_info import average_gate_fidelity
from qiskit_aer.noise import depolarizing_error

from src.dstar_model import d_model, d_model_angle, d_model_B, eps_jump, gate_eps, no_error_probability
from src.fast_task_a import sample_task_a
from src.noise import add_angle_noise, depolarizing_lambda, h2_like_noise
from src.run_local import run_aer
from src.tasks import task_a

EPS, B = 1.28e-3, 0.241


def test_gate_error():
    assert gate_eps(np.pi, EPS, B) == pytest.approx(EPS)  # the largest rotation costs p2
    assert gate_eps(0.3, EPS, 1.0) == EPS
    for k in range(1, 12):
        expected = EPS * (B + 2 * (1 - B) / 2**k)
        for phi in (2 * np.pi / 2**k, -2 * np.pi / 2**k, 2 * np.pi - 2 * np.pi / 2**k):
            assert gate_eps(phi, EPS, B) == pytest.approx(expected)


def test_uniform_limit_gives_the_old_rule():
    for eps in np.geomspace(1e-5, 1e-1, 200):
        for n in range(4, 21):
            assert d_model_angle(n, eps, 1.0) == d_model(n, eps), (n, eps)
            assert d_model_angle(n, eps, 1.0, c=16) == d_model_B(n, eps), (n, eps)


def test_reference_degrees():
    assert d_model_angle(20, EPS, B) == 7
    assert d_model_angle(8, EPS, B, c=16) == 6


@pytest.mark.parametrize("b", [1, 0.241, 0.05, 0])
def test_rule_switches_at_eps_jump(b):
    for d in range(4, 9):
        assert d_model_angle(20, 0.999 * eps_jump(d, b), b) == d + 1
        assert d_model_angle(20, 1.001 * eps_jump(d, b), b) == d


def test_noise_follows_every_cp_with_the_right_strength():
    qc, _ = task_a(5, 4, 11)
    noisy = add_angle_noise(qc, 1e-2, B)
    cps, errors = [], 0
    for item, following in zip(noisy.data, noisy.data[1:]):
        if item.operation.name == "cp":
            cps.append(gate_eps(item.operation.params[0], 1e-2, B))
            assert following.operation.name == "quantum_channel" and following.qubits == item.qubits
            errors += 1
    assert errors == qc.count_ops()["cp"] == noisy.count_ops()["quantum_channel"]
    assert no_error_probability(qc, 1e-2, B) == pytest.approx(np.prod([1 - r for r in cps]))
    for r in cps:
        channel = depolarizing_error(depolarizing_lambda(r, 4), 2).to_quantumchannel()
        assert average_gate_fidelity(channel) == pytest.approx(1 - r)


def success_aer(n, d, x, shots, seed, noise, angle=None):
    counts, _ = run_aer({"n": n, "d": d, "x": x, "shots": shots}, seed, noise, angle)
    return counts.get(format(x, f"0{n}b"), 0) / shots


def within(p, q, shots, sigmas=3):
    return abs(p - q) < sigmas * np.sqrt((p * (1 - p) + q * (1 - q)) / shots)


def test_uniform_limit_gives_the_old_noise_on_aer():
    shots = 40_000
    old = success_aer(6, 4, 37, shots, 1, h2_like_noise(3e-5, 2e-2, 1e-3))
    new = success_aer(6, 4, 37, shots, 2, h2_like_noise(3e-5, 0.0, 1e-3), (2e-2, 1.0))
    assert within(old, new, shots)


def test_uniform_limit_gives_the_old_samples():
    args = (12, 6, 1234, 5000)
    noise = {"eps1q": 3e-5, "eps2q": 1e-2, "spam": 1e-3}
    old = sample_task_a(*args, np.random.default_rng(3), **noise)
    assert (old == sample_task_a(*args, np.random.default_rng(3), **noise, b=1.0)).all()


@pytest.mark.parametrize("d, x, b", [(4, 77, B), (8, 200, B), (8, 77, 0.0)])
def test_fast_sampler_matches_aer(d, x, b):
    n, shots, eps = 8, 40_000, 2e-2
    aer = success_aer(n, d, x, shots, 1, h2_like_noise(3e-5, 0.0, 1e-3), (eps, b))
    rng = np.random.default_rng(1)
    fast = np.mean(sample_task_a(n, d, x, shots, rng, 3e-5, eps, 1e-3, b=b) == x)
    assert within(aer, fast, shots)
