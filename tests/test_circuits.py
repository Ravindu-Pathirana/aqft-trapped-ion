import numpy as np
import pytest
from qiskit.quantum_info import Operator, Statevector, average_gate_fidelity

from src.circuits import aqft_qiskit, rotation_count
from src.fallback_pytket import aqft_tket
from src.tasks import task_a, task_a_ideal_success


def dft_matrix(n):
    size = 2**n
    j, k = np.meshgrid(np.arange(size), np.arange(size))
    return np.exp(2j * np.pi * j * k / size) / np.sqrt(size)


@pytest.mark.parametrize("n", range(1, 11))
def test_exact_matches_dft(n):
    qc = aqft_qiskit(n)
    for i in range(n // 2):  # the generator leaves out the final swaps
        qc.swap(i, n - 1 - i)
    assert np.allclose(Operator(qc).data, dft_matrix(n), atol=1e-9)


def test_rotation_count():
    for n in range(2, 21):
        for d in range(2, n + 1):
            expected = (d - 1) * (2 * n - d) // 2
            assert aqft_qiskit(n, d).count_ops().get("cp", 0) == expected, (n, d)
            assert rotation_count(n, d) == expected
    assert rotation_count(20, 4) == 54 and rotation_count(16, 12) == 110  # Table 2


@pytest.mark.parametrize("n", [4, 6, 8])
def test_fidelity_to_exact_rises_with_d(n):
    exact = Operator(aqft_qiskit(n))
    fidelity = [average_gate_fidelity(Operator(aqft_qiskit(n, d)), exact) for d in range(1, n + 1)]
    assert all(a < b for a, b in zip(fidelity, fidelity[1:]))
    assert fidelity[-1] == pytest.approx(1)


@pytest.mark.parametrize("d, expected", [(2, 0.60), (3, 0.90), (4, 0.99), (6, 1.00)])
def test_reference_values_n6_x37(d, expected):
    assert task_a_ideal_success(6, d, 37) == pytest.approx(expected, abs=0.015)


@pytest.mark.parametrize("n, x", [(1, 1), (4, 5), (6, 37), (8, 200)])
def test_exact_task_a_always_returns_x(n, x):
    qc, expected = task_a(n, n, x)
    qc.remove_final_measurements()
    assert Statevector(qc).probabilities_dict()[expected] == pytest.approx(1.0)


@pytest.mark.parametrize("inverse", [False, True])
def test_pytket_fallback_matches_qiskit(inverse):
    for d in (2, 3, 5):
        expected = Operator(aqft_qiskit(5, d, inverse)).reverse_qargs().data
        assert np.allclose(aqft_tket(5, d, inverse).get_unitary(), expected)


@pytest.mark.parametrize("n", range(2, 11))
def test_aqft_gets_closer_to_exact_as_d_grows(n):
    """Task 2.2: a larger d keeps more rotations, so AQFT_d moves closer to the exact QFT.

    Closeness is the overlap |Tr(U_exact^dagger U_d)| / 2**n (1 = identical).
    The operator-norm distance is not used: it stays near its maximum of 2 for
    small d and is therefore not strictly monotonic.
    """
    exact = Operator(aqft_qiskit(n)).data
    overlaps = [
        abs(np.trace(exact.conj().T @ Operator(aqft_qiskit(n, d)).data)) / 2**n
        for d in range(1, n + 1)
    ]
    assert all(b > a for a, b in zip(overlaps, overlaps[1:])), overlaps
    assert overlaps[-1] == pytest.approx(1.0)