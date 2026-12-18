"""Benchmark task circuits.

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
from pytket import Circuit
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector

from src.circuits import aqft_qiskit, aqft_tket

__all__ = [
    "fourier_state_prep",
    "fourier_state_prep_tket",
    "task_a",
    "task_a_tket",
    "task_a_ideal_success",
    "task_a_inputs",
    "task_a_self_check",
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


def fourier_state_prep_tket(n: int, x: int) -> Circuit:
    """pytket version of fourier_state_prep. pytket angles are in half-turns."""
    x = _check_input(n, x)
    c = Circuit(n, name=f"prep_x{x}_n{n}")
    for q in range(n):
        c.H(q)
        turns = _phase_turns(x, q)
        if turns:
            c.U1(2 * turns, q)
    return c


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


def task_a_tket(n: int, d: int | None, x: int) -> tuple[Circuit, tuple[int, ...]]:
    """Task A in pytket, for the H2 emulator.

    Qubit q is measured into bit q. Returns (circuit, expected counts key);
    pytket counts keys are bit tuples ordered (c[0], c[1], ...).
    """
    x = _check_input(n, x)
    c = Circuit(n, n, name=f"taskA_n{n}_d{n if d is None else min(d, n)}_x{x}")
    c.append(fourier_state_prep_tket(n, x))
    c.append(aqft_tket(n, d, inverse=True))
    for q in range(n):
        c.Measure(q, q)
    return c, tuple((x >> q) & 1 for q in range(n))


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
