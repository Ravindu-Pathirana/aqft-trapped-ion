"""QFT and approximate QFT (AQFT) circuit generators for Qiskit and pytket.

Convention used throughout the project (see the proposal, Section 3.1):

* R_k is a controlled phase rotation by 2*pi / 2**k.
* AQFT_d keeps only the R_k with k <= d, so each qubit carries at most d - 1
  controlled rotations. d >= n is the exact QFT, so there is no separate
  "exact" code path.
* The final qubit-reversal swaps are left out. The output is therefore in
  bit-reversed order, which the tasks handle by relabelling bits classically.
  The swaps do not depend on d, so including them would add the same noise to
  every degree and hide the effect of d.

The two builders produce the same logical circuit:
``aqft_qiskit`` for local simulation in Qiskit Aer, and ``aqft_tket`` for the
Quantinuum H2 target. pytket orders unitaries with qubit 0 as the most
significant bit, so compare with ``Operator(qc).reverse_qargs()`` in Qiskit.
"""

from __future__ import annotations

import numpy as np
from pytket import Circuit
from qiskit import QuantumCircuit

__all__ = ["aqft_qiskit", "aqft_tket", "rotation_count"]


def _resolve_degree(n: int, d: int | None) -> int:
    """Return the effective degree: d capped at n, with None meaning exact."""
    if not isinstance(n, (int, np.integer)) or n < 1:
        raise ValueError(f"n must be a positive integer, got {n!r}")
    if d is None:
        return int(n)
    if not isinstance(d, (int, np.integer)) or d < 1:
        raise ValueError(f"d must be a positive integer or None, got {d!r}")
    return int(min(d, n))


def _rotations(n: int, d: int):
    """Yield (k, control, target) for every kept R_k, in circuit order.

    Qubits are processed from n-1 down to 0. Qubit j gets H, then R_k for
    k = 2 .. min(j+1, d), controlled by qubit j-k+1. Both builders use this,
    so the Qiskit and pytket circuits cannot drift apart.
    """
    for j in reversed(range(n)):
        yield None, None, j  # marker: Hadamard on qubit j
        for k in range(2, min(j + 1, d) + 1):
            yield k, j - k + 1, j


def aqft_qiskit(n: int, d: int | None = None, inverse: bool = False) -> QuantumCircuit:
    """Build the exact QFT (d=None or d>=n) or AQFT_d on n qubits in Qiskit.

    No final swaps: the output is bit-reversed. With inverse=True, the
    returned circuit is the inverse transform.
    """
    d_eff = _resolve_degree(n, d)
    qc = QuantumCircuit(n, name=f"{'IAQFT' if inverse else 'AQFT'}_{d_eff}_n{n}")
    for k, control, target in _rotations(n, d_eff):
        if k is None:
            qc.h(target)
        else:
            qc.cp(2 * np.pi / 2**k, control, target)
    if inverse:
        inv = qc.inverse()
        inv.name = qc.name
        return inv
    return qc


def aqft_tket(n: int, d: int | None = None, inverse: bool = False) -> Circuit:
    """Build the same circuit as aqft_qiskit in pytket.

    pytket gives angles in half-turns, so CU1(2 / 2**k) is a 2*pi/2**k phase.
    """
    d_eff = _resolve_degree(n, d)
    c = Circuit(n, name=f"{'IAQFT' if inverse else 'AQFT'}_{d_eff}_n{n}")
    for k, control, target in _rotations(n, d_eff):
        if k is None:
            c.H(target)
        else:
            c.CU1(2 / 2**k, control, target)
    return c.dagger() if inverse else c


def rotation_count(n: int, d: int | None = None) -> int:
    """Number of controlled rotations in AQFT_d: C(n, d) = (d-1)(2n-d)/2.

    For d = n this gives n(n-1)/2, the exact QFT. Proposal Table 2 lists
    reference values, for example C(20, 4) = 54 and C(16, 12) = 110.
    """
    d_eff = _resolve_degree(n, d)
    return (d_eff - 1) * (2 * n - d_eff) // 2
