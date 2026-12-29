"""Rules for the optimal AQFT degree d*: our model and the two published ones.

    d_model     ceil(1/2 log2(pi^2 / (4 eps)))    Tasks A and C (task 4.1)
    d_model_B   ceil(1/2 log2(pi^2 / (16 eps)))   Task B: twice the noise cost, half the truncation cost
    d_basili    floor(log2 n)                     Basili et al.
    d_pfa       floor(log2(2 pi / eps))           PFA-TQFT

Every rule is limited to 2 <= d <= n. eps is the two-qubit error eps2q.

Angle-dependent gate error (task 4.3), with numbers published in the H2 emulator data sheet
(przz_power = 1). We use the numbers only; nothing was run on the emulator:
an RZZ(theta) gate has error (przz_a |theta| / pi + przz_b) p2. A controlled phase CP(phi) is
RZZ(phi / 2) plus one-qubit RZ gates, so R_k (phi = 2 pi / 2^k) has |theta| / pi = 2^-k and

    eps_k = eps (b + 2 (1 - b) 2^-k),    b = przz_b, eps = p2, przz_a = 2 (1 - b).

b = 1 is the uniform model. b = 0 makes the error proportional to the angle.
"""

from __future__ import annotations

import numpy as np

H2_P2, H2_B = 1.28e-3, 0.241  # p2 and przz_b, H2 emulator data sheet v1.2 (June 2024)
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


def gate_eps(phi: float, eps: float, b: float) -> float:
    """Average infidelity of CP(phi). eps is the error of the largest rotation, phi = pi."""
    wrapped = np.pi - (np.pi - phi) % (2 * np.pi)  # to (-pi, pi]
    return eps * (b + 2 * (1 - b) * abs(wrapped) / (2 * np.pi))


def d_model_angle(n: int, eps: float, b: float, c: float = 4.0) -> int:
    """Smallest d whose next rotation R_(d+1) costs at least the truncation error it removes.

    c = 4 for Tasks A and C, 16 for the Task B adder. d = n if no smaller degree qualifies.
    """
    for d in range(2, n):
        if np.pi**2 / (c * 4**d) <= gate_eps(2 * np.pi / 2 ** (d + 1), eps, b):
            return d
    return n


def eps_jump(d: int, b: float, c: float = 4.0) -> float:
    """Error at which the model switches from d + 1 (below) to d (at or above)."""
    return np.pi**2 / (c * 4**d) / (b + 2 * (1 - b) * 2.0 ** -(d + 1))
