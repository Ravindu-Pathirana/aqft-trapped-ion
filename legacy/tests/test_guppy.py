"""Guppy Task A against Qiskit. Skipped if the Guppy packages are not installed."""

import numpy as np
import pytest

for package in ("guppylang", "selene_sim"):
    pytest.importorskip(package, reason="unused emulator route")

from legacy.guppy_circuits import guppy_counts, make_task_a
from src.tasks import task_a_ideal_success


@pytest.mark.parametrize(
    "n, x, d",
    [
        (n, x, d)
        for n, inputs in [(4, (5, 2, 13)), (6, (37, 11, 58)), (8, (200, 77, 141))]
        for x in inputs
        for d in range(2, n + 1)
    ],
)
def test_guppy_matches_qiskit(n, x, d):
    shots = 2000
    res = make_task_a(n, d, x).emulator(n_qubits=n).with_shots(shots).with_seed(2026).run()
    counts = guppy_counts(res, n)
    assert sum(counts.values()) == shots
    got = counts.get(format(x, f"0{n}b"), 0) / shots
    p = task_a_ideal_success(n, d, x)  # fourier_state_prep + inverse aqft_qiskit
    sigma = max(np.sqrt(max(p * (1 - p), 0) / shots), 1e-3)
    assert abs(got - p) < 3 * sigma + 0.01, (got, p)


def test_guppy_counts_rejects_other_result_types():
    with pytest.raises(TypeError):
        guppy_counts({"0101": 10}, 4)
