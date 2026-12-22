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
    "TASK_C_PHIS",
    "task_c",
    "task_c_circuit",
    "task_c_distribution",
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

# --- Task C: small phase estimation (task 2.5) --------------------------------

# Non-dyadic phases, so the ideal outcome spreads over a few bitstrings and the
# TVD to it is meaningful, as in the PFA-TQFT study: 1/pi, Euler's gamma, 1/sqrt(2).
TASK_C_PHIS = (0.3183, 0.5772, 0.7071)


def _check_phase(phi: float) -> float:
    if not 0 <= phi < 1:
        raise ValueError(f"phi must be in [0, 1), got {phi!r}")
    return float(phi)


def task_c_circuit(t: int, d: int | None, phi: float) -> QuantumCircuit:
    """Phase estimation of U = P(2*pi*phi) with t counting qubits, no measurement.

    Qubits 0..t-1 count and qubit t holds the eigenstate |1> of U. Counting qubit
    j gets controlled-U^(2**(t-1-j)), which gives it the phase
    2*pi * (phi * 2**t) / 2**(j+1): the swap-free Fourier state of phi * 2**t.
    The inverse AQFT_d then reads it out, so the most likely outcome is
    round(phi * 2**t) mod 2**t.
    """
    phi = _check_phase(phi)
    qc = QuantumCircuit(t + 1, name=f"taskC_t{t}_d{t if d is None else min(d, t)}_phi{phi}")
    qc.x(t)
    for j in range(t):
        qc.h(j)
        qc.cp(2 * np.pi * phi * 2 ** (t - 1 - j), j, t)
    qc.compose(aqft_qiskit(t, d, inverse=True), qubits=range(t), inplace=True)
    return qc


def task_c(t: int, d: int | None, phi: float) -> QuantumCircuit:
    """Task C in Qiskit: phase estimation with the counting register measured.

    Counts keys are t-bit strings in Qiskit order (counting qubit 0 rightmost).
    Score the result with metrics.tvd against task_c_distribution(t, None, phi).
    """
    qc = task_c_circuit(t, d, phi)
    qc.add_register(ClassicalRegister(t, "c"))
    qc.measure(list(range(t)), list(range(t)))
    return qc


def task_c_distribution(t: int, d: int | None, phi: float) -> dict[str, float]:
    """Exact noiseless outcome distribution of the counting register (no shots).

    d=None (or d >= t) gives the ideal distribution that Task C is scored against.
    """
    sv = Statevector(task_c_circuit(t, d, phi))
    probs = sv.probabilities_dict(qargs=list(range(t)))
    return {k: float(v) for k, v in probs.items() if v > 1e-12}