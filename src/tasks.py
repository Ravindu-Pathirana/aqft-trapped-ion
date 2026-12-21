"""Benchmark task circuits (Qiskit). The Guppy Task A is src.guppy_circuits.make_task_a.

Task A (known-answer transform, QED-C style):
    Prepare the Fourier state QFT|x> using single-qubit gates only, apply the
    inverse AQFT_d, and measure. An ideal transform returns x with probability
    1, so nearly all the observed error comes from the transform under test.

The Fourier state is a product state. In the swap-free convention of
src.circuits, qubit q of QFT|x> is (|0> + exp(2*pi*i * x / 2**(q+1)) |1>)/sqrt(2),
so it is prepared with H then a phase P(2*pi * x / 2**(q+1)) on each qubit.
"""

from __future__ import annotations

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit
from qiskit.quantum_info import Statevector

from src.circuits import aqft_qiskit

__all__ = [
    "fourier_state_prep",
    "task_a",
    "task_a_ideal_success",
    "task_a_inputs",
    "task_a_self_check",
    "task_b",
    "task_b_circuit",
    "task_b_ideal_success",
    "task_b_inputs",
    "task_c",
    "task_c_circuit",
    "task_c_distribution",
    "task_c_inputs",
]


def _check_input(n: int, x: int) -> int:
    if not isinstance(x, (int, np.integer)) or not 0 <= x < 2**n:
        raise ValueError(f"x must be an integer in [0, 2**{n}), got {x!r}")
    return int(x)


def _phase_turns(x: int, q: int) -> float:
    """Phase of qubit q in QFT|x>, as a fraction of a full turn, in [0, 1).

    The angle is 2*pi * x / 2**(q+1). Reducing x modulo 2**(q+1) first keeps
    the angle small and exact for large x, since higher bits add whole turns.
    """
    m = 2 ** (q + 1)
    return (x % m) / m


def fourier_state_prep(n: int, x: int) -> QuantumCircuit:
    """Qiskit circuit preparing QFT|x> from |0...0> with single-qubit gates only."""
    x = _check_input(n, x)
    qc = QuantumCircuit(n, name=f"prep_x{x}_n{n}")
    for q in range(n):
        qc.h(q)
        turns = _phase_turns(x, q)
        if turns:
            qc.p(2 * np.pi * turns, q)
    return qc


def task_a(n: int, d: int | None, x: int) -> tuple[QuantumCircuit, str]:
    """Task A in Qiskit: prep QFT|x>, inverse AQFT_d, measure all qubits.

    Returns (circuit, expected bitstring). The bitstring is in Qiskit's
    counts-key order (qubit 0 is the rightmost character).
    """
    x = _check_input(n, x)
    qc = fourier_state_prep(n, x)
    qc.compose(aqft_qiskit(n, d, inverse=True), inplace=True)
    qc.measure_all()
    qc.name = f"taskA_n{n}_d{n if d is None else min(d, n)}_x{x}"
    return qc, format(x, f"0{n}b")


def task_a_ideal_success(n: int, d: int | None, x: int) -> float:
    """Exact noiseless success probability |<x| AQFT_d^-1 QFT |x>|^2 (no shots).

    Used for the noiseless curve, where sampling would only add shot noise.
    """
    x = _check_input(n, x)
    sv = Statevector(fourier_state_prep(n, x)).evolve(aqft_qiskit(n, d, inverse=True))
    return float(abs(sv.data[x]) ** 2)


def task_a_inputs(n: int, k: int = 5, seed: int = 2026) -> list[int]:
    """k distinct random inputs x for register size n, reproducible per (seed, n).

    Seeding with (seed, n) means the inputs for one n do not change when the
    list of n values changes or is run in a different order.
    """
    rng = np.random.default_rng([seed, n])
    k = min(k, 2**n)
    return sorted(int(v) for v in rng.choice(2**n, size=k, replace=False))


def task_a_self_check(n_max: int = 10, trials: int = 20, seed: int = 2026) -> None:
    """Check that the prep really makes QFT|x> and that exact Task A returns x.

    Raises AssertionError on failure. Covers n = 1..n_max with random x.
    """
    rng = np.random.default_rng(seed)
    for n in range(1, n_max + 1):
        for _ in range(trials):
            x = int(rng.integers(0, 2**n))
            ref = Statevector.from_int(x, 2**n).evolve(aqft_qiskit(n))
            overlap = abs(Statevector(fourier_state_prep(n, x)).inner(ref))
            assert np.isclose(overlap, 1.0), f"prep != QFT|x> for n={n}, x={x}"
            assert np.isclose(task_a_ideal_success(n, None, x), 1.0), (
                f"exact Task A does not return x for n={n}, x={x}"
            )


# --- Task B: Draper QFT adder (task 2.4) -------------------------------------


def _check_operand(n: int, v: int, name: str) -> int:
    if not isinstance(v, (int, np.integer)) or not 0 <= v < 2**n:
        raise ValueError(f"{name} must be an integer in [0, 2**{n}), got {v!r}")
    return int(v)


def task_b_circuit(n: int, d: int | None, a: int, b: int) -> QuantumCircuit:
    """Draper adder without measurement: register B ends in |(a + b) mod 2**n>.

    Qubits 0..n-1 hold a (register A) and n..2n-1 hold b (register B).
    B goes into Fourier space with AQFT_d, a is added as phases, and the inverse
    AQFT_d brings B back. In the swap-free convention, B qubit q carries the phase
    2*pi * b / 2**(q+1), so adding a means a phase 2*pi / 2**(q-m+1) on B[q]
    for every bit m <= q of a. Higher bits of a add whole turns and are skipped.
    The addition rotations are never truncated (unlike Draper 2000), so only
    the degree d of the two transforms changes between runs.
    """
    a = _check_operand(n, a, "a")
    b = _check_operand(n, b, "b")
    A, B = list(range(n)), list(range(n, 2 * n))
    qc = QuantumCircuit(2 * n, name=f"taskB_n{n}_d{n if d is None else min(d, n)}_a{a}_b{b}")
    for i in range(n):
        if (a >> i) & 1:
            qc.x(A[i])
        if (b >> i) & 1:
            qc.x(B[i])
    qc.compose(aqft_qiskit(n, d), qubits=B, inplace=True)
    for q in range(n):
        for m in range(q + 1):
            qc.cp(2 * np.pi / 2 ** (q - m + 1), A[m], B[q])
    qc.compose(aqft_qiskit(n, d, inverse=True), qubits=B, inplace=True)
    return qc


def task_b(n: int, d: int | None, a: int, b: int) -> tuple[QuantumCircuit, str]:
    """Task B in Qiskit: the Draper adder with register B measured.

    Returns (circuit, expected bitstring). The circuit has n classical bits, bit i
    holds B qubit i, so the bitstring is (a + b) mod 2**n in Qiskit counts order.
    """
    qc = task_b_circuit(n, d, a, b)
    qc.add_register(ClassicalRegister(n, "c"))
    qc.measure(list(range(n, 2 * n)), list(range(n)))
    return qc, format((a + b) % 2**n, f"0{n}b")


def task_b_ideal_success(n: int, d: int | None, a: int, b: int) -> float:
    """Exact noiseless probability that register B reads (a + b) mod 2**n (no shots)."""
    sv = Statevector(task_b_circuit(n, d, a, b))
    probs = sv.probabilities_dict(qargs=list(range(n, 2 * n)))
    return float(probs.get(format((a + b) % 2**n, f"0{n}b"), 0.0))


def task_b_inputs(n: int, k: int = 5, seed: int = 2026) -> list[tuple[int, int]]:
    """k distinct random (a, b) pairs for register size n, reproducible per (seed, n).

    Uses its own stream ([seed, n, 2]) so Task A inputs are not affected.
    """
    rng = np.random.default_rng([seed, n, 2])
    k = min(k, 4**n)
    picks = rng.choice(4**n, size=k, replace=False)
    return sorted((int(v) // 2**n, int(v) % 2**n) for v in picks)


# --- Task C: phase estimation (task 2.5) --------------------------------------


def _check_phase(phi: float) -> float:
    if isinstance(phi, bool) or not isinstance(phi, (int, float, np.number)) or not 0 <= phi < 1:
        raise ValueError(f"phi must be a number in [0, 1), got {phi!r}")
    return float(phi)


def _counting_angle(n: int, phi: float, q: int) -> float:
    """Phase that counting qubit q picks up from U**(2**(n-1-q)), in [0, 2*pi)."""
    return 2 * np.pi * ((phi * 2 ** (n - 1 - q)) % 1.0)


def task_c_circuit(n: int, d: int | None, phi: float) -> QuantumCircuit:
    """Phase estimation without measurement: estimates phi with n counting qubits.

    Qubits 0..n-1 are the counting register and qubit n holds |1>, the eigenstate of
    U = P(2*pi*phi) with eigenvalue exp(2*pi*i*phi). Every power of U is again a phase
    gate, so each controlled power is a single cp. In the swap-free convention, qubit q
    controls U**(2**(n-1-q)), which makes QFT|x> when phi = x / 2**n. The controlled
    powers are never truncated, so only the degree d of the inverse AQFT changes.
    """
    phi = _check_phase(phi)
    qc = QuantumCircuit(n + 1, name=f"taskC_n{n}_d{n if d is None else min(d, n)}_phi{phi:.6f}")
    qc.x(n)
    for q in range(n):
        qc.h(q)
        qc.cp(_counting_angle(n, phi, q), q, n)
    qc.compose(aqft_qiskit(n, d, inverse=True), qubits=range(n), inplace=True)
    return qc


def task_c_distribution(n: int, d: int | None, phi: float) -> dict[str, float]:
    """Exact noiseless distribution of the n-bit estimate (no shots).

    With d=None this is the ideal distribution, the reference for the TVD of every
    degree, so the approximation error of AQFT_d counts as error. The qubit holding |1>
    is never entangled with the counting register, so it is left out here.
    """
    phi = _check_phase(phi)
    qc = QuantumCircuit(n)
    for q in range(n):
        qc.h(q)
        qc.p(_counting_angle(n, phi, q), q)
    probabilities = Statevector(qc.compose(aqft_qiskit(n, d, inverse=True))).probabilities()
    return {format(y, f"0{n}b"): float(v) for y, v in enumerate(probabilities)}


def task_c(n: int, d: int | None, phi: float) -> tuple[QuantumCircuit, dict[str, float]]:
    """Task C in Qiskit: phase estimation with the counting register measured.

    Returns (circuit, ideal distribution). Unlike Tasks A and B there is usually no
    single right answer, because phi is not a multiple of 1 / 2**n. Score the counts with
    metrics.tvd against the ideal distribution. An outcome y means phi is about y / 2**n.
    """
    qc = task_c_circuit(n, d, phi)
    qc.add_register(ClassicalRegister(n, "c"))
    qc.measure(range(n), range(n))
    return qc, task_c_distribution(n, None, phi)


def task_c_inputs(n: int, k: int = 5, seed: int = 2026) -> list[float]:
    """k random phases in [0, 1) for n counting qubits, reproducible per (seed, n).

    Uses its own stream ([seed, n, 3]) so the inputs of Tasks A and B are not affected.
    """
    return sorted(np.random.default_rng([seed, n, 3]).random(k).tolist())
