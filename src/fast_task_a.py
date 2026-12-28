"""Fast exact sampling of Task A under the noise model in src/noise.py.

Aer tracks 2**n amplitudes for every noisy shot, which takes about 90 s for one run
at n = 20. Task A does not need them:

* The input is a product state, and each qubit stays one until its final H.
* After that H a qubit is only ever a control. Every later gate on it is diagonal,
  so measuring it straight away does not change the outcome statistics
  (the semiclassical QFT of Griffiths and Niu, 1996).

So each shot is one phase per qubit, rotated by classical bits. Depolarizing errors
are random Paulis, which flip a bit or change a phase. This is the same distribution
Aer samples from, not an approximation, and tests compare the two.

Coherent RZZ over-rotation is diagonal too, so it only shifts the phase by an angle whose
sign depends on the control bit. Tasks B and C do not have this structure and need Aer.
"""

from __future__ import annotations

import numpy as np

from src.dstar_rules import gate_eps
from src.noise import depolarizing_lambda, over_rotation_angle
from src.tasks import _phase_turns

# Paulis are numbered I, X, Y, Z = 0, 1, 2, 3.


def _apply_pauli(phase: np.ndarray, where: np.ndarray, pauli: np.ndarray) -> None:
    """Apply Paulis to qubits in the state (|0> + exp(i phase) |1>) / sqrt(2)."""
    p = phase[where]
    flipped = (pauli == 1) | (pauli == 2)
    p = np.where(flipped, -p, p) + np.where(pauli >= 2, np.pi, 0.0)
    phase[where] = p


def sample_task_a(
    n: int,
    d: int,
    x: int,
    shots: int,
    rng: np.random.Generator,
    eps1q: float = 0.0,
    eps2q: float = 0.0,
    spam: float = 0.0,
    over_rotation: int = 0,
    b: float = 1.0,
) -> np.ndarray:
    """Measured integer of each shot. Error rates are as in h2_like_noise.

    b < 1 makes the two-qubit error depend on the angle, as in noise.add_angle_noise.
    """
    lam1 = depolarizing_lambda(eps1q, 2)
    if over_rotation and b != 1:
        raise ValueError("over-rotation has no angle-dependent version")
    lam2 = {
        k: 0.0 if over_rotation else depolarizing_lambda(gate_eps(2 * np.pi / 2**k, eps2q, b), 4)
        for k in range(2, n + 1)
    }
    extra = over_rotation * over_rotation_angle(eps2q)

    def errors(lam: float, n_paulis: int) -> tuple[np.ndarray, np.ndarray]:
        where = np.flatnonzero(rng.random(shots) < lam)
        return where, rng.integers(0, n_paulis, size=where.size)

    bits: list[np.ndarray] = []  # value of each finished qubit
    for j in range(n):
        phase = np.zeros(shots)
        _apply_pauli(phase, *errors(lam1, 4))  # error on the preparation H
        phase += 2 * np.pi * _phase_turns(x, j)
        for k in range(min(j + 1, d), 1, -1):
            control = bits[j - k + 1]
            phase -= 2 * np.pi / 2**k * control
            if extra:
                phase += np.where(control, -extra, extra)
            where, pair = errors(lam2[k], 16)
            on_control = pair // 4
            control[where] ^= (on_control == 1) | (on_control == 2)
            _apply_pauli(phase, where, pair % 4)
        bit = rng.random(shots) < (1 - np.cos(phase)) / 2  # the final H, then measure
        where, pauli = errors(lam1, 4)
        bit[where] ^= (pauli == 1) | (pauli == 2)
        bits.append(bit)

    out = np.zeros(shots, dtype=np.int64)
    for q, bit in enumerate(bits):
        if spam > 0:
            bit = bit ^ (rng.random(shots) < spam)
        out |= bit.astype(np.int64) << q
    return out


def counts_from_samples(samples: np.ndarray, n: int) -> dict[str, int]:
    values, freq = np.unique(samples, return_counts=True)
    return {format(int(v), f"0{n}b"): int(c) for v, c in zip(values, freq)}
