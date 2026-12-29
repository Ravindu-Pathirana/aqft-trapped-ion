"""H2-like noise: depolarizing gates plus readout flips, or coherent over-rotation.

'H2-like' means matched error rates only. Quantinuum's own H2 emulator also models
coherent, memory and crosstalk errors. We did not run on it, so call our results H2-like local
simulation, never emulator or hardware results.
"""

from __future__ import annotations

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import RZZGate
from qiskit_aer.noise import (
    NoiseModel,
    ReadoutError,
    coherent_unitary_error,
    depolarizing_error,
)

from src.dstar_rules import gate_eps


def depolarizing_lambda(infidelity: float, dim: int) -> float:
    """Depolarizing parameter for an average gate infidelity, with dim = 2 or 4."""
    return infidelity * dim / (dim - 1)


def over_rotation_angle(infidelity: float) -> float:
    """Angle of RZZ whose average gate infidelity, (4/5) sin^2(angle / 2), is this."""
    return 2 * float(np.arcsin(np.sqrt(5 * infidelity / 4)))


def h2_like_noise(
    eps1q: float = 3e-5, eps2q: float = 1e-3, spam: float = 1e-3, over_rotation: int = 0
) -> NoiseModel:
    """Qiskit Aer noise model with the given average infidelities and readout error.

    'p' is a virtual Z rotation on trapped ions, so it is noiseless. 'cp' stays a
    single gate, because each one compiles to a single native RZZ: run circuits
    without transpiling them.

    With over_rotation = +1 or -1, each cp is followed by the same small RZZ rotation in
    that direction, with infidelity eps2q, instead of depolarizing noise.
    """
    nm = NoiseModel(basis_gates=["h", "x", "p", "cp"])
    if over_rotation:
        rotation = RZZGate(over_rotation * over_rotation_angle(eps2q))
        error_2q = coherent_unitary_error(rotation.to_matrix())
    else:
        error_2q = depolarizing_error(depolarizing_lambda(eps2q, 4), 2)
    nm.add_all_qubit_quantum_error(error_2q, ["cp"])
    nm.add_all_qubit_quantum_error(
        depolarizing_error(depolarizing_lambda(eps1q, 2), 1), ["h", "x"]
    )
    if spam > 0:
        nm.add_all_qubit_readout_error(ReadoutError([[1 - spam, spam], [spam, 1 - spam]]))
    return nm


def add_angle_noise(qc: QuantumCircuit, eps: float, b: float) -> QuantumCircuit:
    """Copy of qc with a two-qubit depolarizing channel after every cp, sized by its angle.

    The average infidelity of each channel is gate_eps(angle, eps, b). The channels are part
    of the circuit, so run it with h2_like_noise(eps2q=0) for the one-qubit and SPAM errors.
    """
    out = qc.copy_empty_like()
    for item in qc.data:
        out.append(item)
        if item.operation.name == "cp":
            infidelity = gate_eps(float(item.operation.params[0]), eps, b)
            channel = depolarizing_error(depolarizing_lambda(infidelity, 4), 2)
            out.append(channel.to_instruction(), item.qubits)
    return out
