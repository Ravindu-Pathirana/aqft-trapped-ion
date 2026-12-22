"""Tests for the AQFT cost table (task 3.1)."""

import csv

import pytest

from src.circuits import rotation_count
from src.cost_table import COLUMNS, build_table, cost_row, h2_backend


@pytest.fixture(scope="module")
def backend():
    return h2_backend()


@pytest.mark.parametrize("n, d", [(4, 2), (6, 3), (8, 8)])
def test_two_qubit_counts(backend, n, d):
    row = cost_row(n, d, backend)
    assert row["n_cp_logical"] == rotation_count(n, d)
    assert row["n_cx_qiskit"] == 2 * row["n_cp_logical"]  # one cp = two CNOTs
    assert row["n_zz_h2"] == row["n_cp_logical"]  # one cp = one ZZPhase on H2
    assert row["mem_bytes"] == 16 * 2**n


def test_truncation_lowers_cost(backend):
    small, exact = cost_row(8, 3, backend), cost_row(8, 8, backend)
    assert small["n_cx_qiskit"] < exact["n_cx_qiskit"]
    assert small["n_zz_h2"] < exact["n_zz_h2"]


def test_table_has_one_row_per_n_and_d(tmp_path):
    out = tmp_path / "cost.csv"
    assert build_table([4, 5], d_min=2, out=out) == 3 + 4
    with out.open() as f:
        rows = list(csv.DictReader(f))
    assert list(rows[0]) == COLUMNS
    assert [(int(r["n"]), int(r["d"])) for r in rows] == [
        (4, 2), (4, 3), (4, 4), (5, 2), (5, 3), (5, 4), (5, 5)
    ]