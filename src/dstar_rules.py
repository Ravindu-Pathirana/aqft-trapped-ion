"""Rules for the optimal AQFT degree d*: our model and the two published ones.

    d_model     ceil(1/2 log2(pi^2 / (4 eps)))    Tasks A and C (task 4.1)
    d_model_B   ceil(1/2 log2(pi^2 / (16 eps)))   Task B: twice the noise cost, half the truncation cost
    d_basili    floor(log2 n)                     Basili et al.
    d_pfa       floor(log2(2 pi / eps))           PFA-TQFT

Every rule is limited to 2 <= d <= n. eps is the two-qubit error eps2q.
"""

from __future__ import annotations

import numpy as np

ALPHA = 1.0  # every two-qubit error spoils the shot; the fit on Task A gives 0.99-1.02


def _limit(value: float, n: int) -> int:
    return int(min(max(value, 2), n))


def d_model(n: int, eps: float, shift: float = 4.0) -> int:
    """shift = 4 for Tasks A and C, 16 for Task B (see d_model_B)."""
    return _limit(np.ceil(0.5 * np.log2(np.pi**2 / (shift * ALPHA * eps))), n)


def d_model_B(n: int, eps: float) -> int:
    return d_model(n, eps, shift=16.0)


def d_basili(n: int, eps: float | None = None) -> int:
    """eps is ignored. It is accepted so that every rule can be called as rule(n, eps)."""
    return _limit(np.floor(np.log2(n)), n)


def d_pfa(n: int, eps: float) -> int:
    return _limit(np.floor(np.log2(2 * np.pi / eps)), n)


def eps_threshold(k: int) -> float:
    """Error at which the Task A model switches: d* = k + 1 just below it and k at or above it."""
    return np.pi**2 / (4 * 4**k)
