"""Noise models for local qiskit-aer runs."""

from __future__ import annotations

from qiskit_aer.noise import NoiseModel, ReadoutError, depolarizing_error


def h2_like_noise() -> NoiseModel:
    """Depolarizing and readout noise at H2-like rates.

    Average gate infidelity of a depolarizing channel is 3/4 lambda for two qubits
    and 1/2 lambda for one, which gives 1e-3 and 3e-5 here. 'p' is a virtual Z
    rotation on trapped ions, so it is noiseless. 'cp' stays a single gate,
    because each one compiles to a single native RZZ.
    """
    nm = NoiseModel(basis_gates=["h", "x", "p", "cp"])
    nm.add_all_qubit_quantum_error(depolarizing_error(4 / 3 * 1e-3, 2), ["cp"])
    nm.add_all_qubit_quantum_error(depolarizing_error(2 * 3e-5, 1), ["h", "x"])
    nm.add_all_qubit_readout_error(ReadoutError([[1 - 1e-3, 1e-3], [1e-3, 1 - 1e-3]]))
    return nm
