"""Task A in Guppy, for emulators that accept HUGR programs.

NOT USED IN THE FINAL STUDY. The emulator route was dropped on 27 December 2026 (see
notes/scope_change.md). Kept for the record: do not submit jobs with it.

Same convention as src.circuits: R_k is kept for k <= d, and there are no final
swaps. The whole of Task A is one program, because Guppy programs include their own
measurement.
"""

from __future__ import annotations

import numpy as np
from guppylang import guppy
from guppylang.std.builtins import result
from guppylang.std.quantum import angle, crz, h, measure, qubit, rz

from src.circuits import _resolve_degree

__all__ = ["make_task_a", "guppy_counts"]


def make_task_a(n: int, d: int | None, x: int):
    """Guppy Task A: Fourier state of x -> inverse AQFT_d (no swaps) -> measure.

    The ideal result is x. Guppy angles are in half-turns. Returns a Guppy
    function: call .emulator(n_qubits=n) to run it locally on Selene, or
    .compile() to get the HUGR package for the AQORA emulator.
    """
    d = _resolve_degree(n, d)
    if not isinstance(x, (int, np.integer)) or not 0 <= x < 2**n:
        raise ValueError(f"x must be an integer in [0, 2**{n}), got {x!r}")
    n, x = int(n), int(x)

    @guppy.comptime
    def task_a() -> None:
        qs = [qubit() for _ in range(n)]
        for q in range(n):
            h(qs[q])
            rz(qs[q], angle(2 * x / 2 ** (q + 1)))
        for j in range(n):
            for k in range(min(j + 1, d), 1, -1):
                c, t, th = qs[j - k + 1], qs[j], -2 / 2**k
                crz(c, t, angle(th))
                rz(c, angle(th / 2))  # CRZ + RZ(control) = controlled-phase
            h(qs[j])
        for q in range(n):
            result(f"q{q}", measure(qs[q]).read())

    return task_a


def guppy_counts(emulator_result, n: int) -> dict[str, int]:
    """Convert Guppy shots to counts keyed like Qiskit's (qubit 0 rightmost).

    Accepts a local Selene result or a QsysResult downloaded through qnexus:
    both hold .results, a list of shots with (tag, value) .entries.
    """
    if not hasattr(emulator_result, "results"):
        raise TypeError(
            f"expected shots tagged q0..q{n - 1}, got {type(emulator_result).__name__}"
        )
    counts: dict[str, int] = {}
    for shot in emulator_result.results:
        bits = dict(shot.entries)
        value = sum(int(bits[f"q{q}"]) << q for q in range(n))
        key = format(value, f"0{n}b")
        counts[key] = counts.get(key, 0) + 1
    return counts
