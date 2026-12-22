"""Tests for Task C, small phase estimation (task 2.5)."""

import pytest
from qiskit_aer import AerSimulator

from src.circuits import rotation_count
from src.metrics import tvd
from src.tasks import TASK_C_PHIS, task_c, task_c_circuit, task_c_distribution


@pytest.mark.parametrize("t", [4, 6, 8])
@pytest.mark.parametrize("phi", TASK_C_PHIS)
def test_exact_peak_is_round_phi_times_2_to_t(t, phi):
    ideal = task_c_distribution(t, None, phi)
    peak = max(ideal, key=ideal.get)
    assert int(peak, 2) == round(phi * 2**t) % 2**t
    assert sum(ideal.values()) == pytest.approx(1.0)
    assert all(len(k) == t for k in ideal)


@pytest.mark.parametrize("t, k", [(3, 5), (4, 9), (6, 37)])
def test_dyadic_phase_is_read_exactly(t, k):
    assert task_c_distribution(t, None, k / 2**t) == pytest.approx({format(k, f"0{t}b"): 1.0})


def test_noiseless_sampling_returns_dyadic_phase():
    qc = task_c(5, None, 19 / 32)
    counts = AerSimulator().run(qc, shots=200, seed_simulator=2026).result().get_counts()
    assert counts == {format(19, "05b"): 200}


@pytest.mark.parametrize("t", [4, 6, 8])
@pytest.mark.parametrize("phi", TASK_C_PHIS)
def test_tvd_to_ideal_shrinks_as_d_grows(t, phi):
    ideal = task_c_distribution(t, None, phi)
    dists = [tvd(ideal, task_c_distribution(t, d, phi)) for d in range(2, t + 1)]
    assert all(b <= a + 1e-12 for a, b in zip(dists, dists[1:])), dists
    assert dists[0] > 0.1 and dists[-1] == pytest.approx(0.0, abs=1e-9)


@pytest.mark.parametrize("t, d", [(4, 2), (6, 3), (6, 6)])
def test_rotation_count(t, d):
    # t controlled powers of U plus the inverse AQFT_d
    assert task_c_circuit(t, d, 0.3183).count_ops()["cp"] == t + rotation_count(t, d)


@pytest.mark.parametrize("phi", [-0.1, 1.0, 1.5])
def test_rejects_phase_out_of_range(phi):
    with pytest.raises(ValueError):
        task_c_circuit(4, None, phi)