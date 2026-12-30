"""Exact Task A success under the noise model in src/noise.py. No sampling, so no shot noise.

It describes the same process as src/fast_task_a.py. A depolarizing event on a cp replaces both
qubits by random ones: the target's bit becomes a coin toss, and the control's finished bit is
flipped with probability 1/2. So it is enough to follow the probability of every set of wrong
bits among the last d - 1 finished qubits. A bit that no later gate can touch must be right.
The state has at most 2^(d-1) entries.
"""

from __future__ import annotations

import numpy as np

from src.dstar_model import missing_phase
from src.dstar_rules import gate_eps
from src.noise import depolarizing_lambda


def exact_success(n: int, d: int, x: int, eps2q, eps1q: float = 0.0, b: float = 1.0) -> np.ndarray:
    """P(output = x) without SPAM, for every two-qubit error in eps2q."""
    lam = np.array([[depolarizing_lambda(gate_eps(2 * np.pi / 2**k, e, b), 4) for k in range(2, n + 1)]
                    for e in np.atleast_1d(eps2q)])  # fmt: skip
    keep_1q = (1 - depolarizing_lambda(eps1q, 2)) ** 2  # the two H gates of a qubit
    state = np.ones((len(lam), 1))  # [eps, set of wrong bits]; bit i is qubit j - 1 - i
    for j in range(n):
        m = min(j, d - 1)  # controls of qubit j; bit i is the control of R_(i+2)
        phase = np.array([missing_phase(x, j, d)])
        for i in range(m):
            angle = 2 * np.pi / 2 ** (i + 2) * (1 if (x >> (j - 1 - i)) & 1 else -1)
            phase = np.concatenate([phase, phase + angle])
        right = (1 + keep_1q * np.cos(phase)) / 2
        clean = state * np.prod(1 - lam[:, :m], axis=1)[:, None]  # no event on any gate

        after = state
        last = j == n - 1
        for i in reversed(range(m)):
            pair = after.reshape(len(lam), -1, 2, 2**i)
            half = lam[:, i, None, None] / 2
            zero, one = pair[:, :, 0], pair[:, :, 1]
            new_zero = (1 - half) * zero + half * one
            if last or (i == d - 2):  # this bit is final, so it must be right
                after = new_zero.reshape(len(lam), -1)
            else:
                after = np.stack([new_zero, (1 - half) * one + half * zero], axis=2).reshape(len(lam), -1)
        if last or m == d - 1:
            size = after.shape[1]
            clean, right = clean[:, :size], right[:size]
        events = (after - clean) / 2  # at least one event: qubit j is a coin toss
        if last:
            return (clean * right + events)[:, 0]
        state = np.stack([clean * right + events, clean * (1 - right) + events], axis=2)
        state = state.reshape(len(lam), -1)
    raise ValueError("n must be at least 1")
