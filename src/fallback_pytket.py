"""pytket versions of the AQFT and Task A circuits.

Fallback only: the main emulator path is the Guppy program in src.circuits.
Use this if the target device does not accept Guppy/HUGR programs. pytket
angles are in half-turns, and its unitaries put qubit 0 as the most significant
bit, so compare with ``Operator(qc).reverse_qargs()`` in Qiskit.
"""

from __future__ import annotations

from pytket import Circuit

from src.circuits import _resolve_degree, _rotations
from src.tasks import _check_input, _phase_turns

__all__ = ["aqft_tket", "fourier_state_prep_tket", "task_a_tket"]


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


def task_a_tket(n: int, d: int | None, x: int) -> tuple[Circuit, tuple[int, ...]]:
    """Task A in pytket. Qubit q is measured into bit q.

    Returns (circuit, expected counts key); pytket counts keys are bit tuples
    ordered (c[0], c[1], ...).
    """
    x = _check_input(n, x)
    c = Circuit(n, n, name=f"taskA_n{n}_d{n if d is None else min(d, n)}_x{x}")
    c.append(fourier_state_prep_tket(n, x))
    c.append(aqft_tket(n, d, inverse=True))
    for q in range(n):
        c.Measure(q, q)
    return c, tuple((x >> q) & 1 for q in range(n))
