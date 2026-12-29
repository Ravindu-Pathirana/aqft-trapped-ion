"""Tests for the d* loss-balance model (tasks 4.1, 4.2)."""

import numpy as np
import pytest

from src import dstar_model as dm
from src import dstar_rules as rules
from src.circuits import rotation_count
from src.tasks import task_a_ideal_success, task_b_ideal_success


def test_closed_form_values():
    # eps2q = 1e-4 ... 1e-2 at n = 20 give 8, 7, 6, 5, 4
    assert [dm.d_model(20, e) for e in (1e-4, 3e-4, 1e-3, 3e-3, 1e-2)] == [8, 7, 6, 5, 4]


def test_closed_form_does_not_depend_on_n_and_is_capped():
    assert {dm.d_model(n, 1e-3) for n in range(8, 21)} == {6}
    assert dm.d_model(4, 1e-4) == 4


def test_task_b_rule_is_one_degree_lower():
    for e in (1e-4, 3e-4, 1e-3, 1e-2):
        assert dm.d_model(20, e, shift=16) == dm.d_model(20, e) - 1


def test_published_rules():
    assert dm.d_basili(20, 1e-3) == 4 and dm.d_pfa(20, 1e-3) == 12


@pytest.mark.parametrize("n, d, x", [(4, 2, 5), (6, 3, 37), (8, 2, 200), (8, 5, 77)])
def test_task_a_product_formula_is_exact(n, d, x):
    assert np.isclose(dm.task_a_success(n, d, x), task_a_ideal_success(n, d, x), atol=1e-12)


@pytest.mark.parametrize("n, d, a, b", [(3, 2, 5, 6), (4, 2, 9, 14), (5, 3, 17, 30), (6, 2, 40, 33)])
def test_task_b_product_formula_is_exact(n, d, a, b):
    assert np.isclose(dm.task_b_success(n, d, a, b), task_b_ideal_success(n, d, a, b), atol=1e-12)


def test_exact_degree_has_no_truncation_loss():
    assert dm.task_a_success(8, 8, 123) == pytest.approx(1.0)
    assert dm.task_b_success(6, 6, 17, 40) == pytest.approx(1.0)


# --- rules, gate counts and thresholds (src/dstar_rules.py) --------------------------------

EPS_GRID = (1e-4, 3e-4, 1e-3, 3e-3, 1e-2)


def test_task_a_product_formula_on_random_circuits():
    rng = np.random.default_rng(0)
    for _ in range(60):
        n = int(rng.integers(2, 11))
        d, x = int(rng.integers(2, n + 1)), int(rng.integers(0, 2**n))
        assert abs(dm.task_a_success(n, d, x) - task_a_ideal_success(n, d, x)) < 1e-12, (n, d, x)


def test_each_extra_degree_adds_n_minus_d_gates():
    for n in range(3, 21):
        for d in range(2, n):
            assert rotation_count(n, d + 1) - rotation_count(n, d) == n - d
            assert dm.gates(n, d) == rotation_count(n, d)


def test_rules_at_every_sweep_error():
    assert [rules.d_model(20, e) for e in EPS_GRID] == [8, 7, 6, 5, 4]
    assert [rules.d_model_B(20, e) for e in EPS_GRID] == [7, 6, 5, 4, 3]
    assert [rules.d_model(5, e) for e in EPS_GRID] == [5, 5, 5, 5, 4]
    assert rules.d_model_B(20, 0.5) == 2 and rules.d_model(20, 0.5) == 2
    assert [rules.d_basili(n) for n in (4, 8, 12, 16, 20)] == [2, 3, 3, 4, 4]


def test_thresholds():
    expected = {5: 2.41e-3, 6: 6.02e-4, 7: 1.51e-4}
    for k, value in expected.items():
        assert rules.eps_threshold(k) == pytest.approx(value, rel=5e-3)
        assert rules.d_model(20, 0.999 * rules.eps_threshold(k)) == k + 1
        assert rules.d_model(20, 1.001 * rules.eps_threshold(k)) == k


def test_gain_per_gate_is_close_to_the_closed_form():
    n, xs = 16, np.random.default_rng(0).integers(0, 2**16, size=2000)
    loss = {}
    for d in range(4, 10):
        success = np.ones(len(xs))
        for j in range(n):
            success = success * np.cos(dm.missing_phase(xs, j, d) / 2) ** 2
        loss[d] = 1 - success.mean()
    for d in range(4, 9):
        gain = (loss[d] - loss[d + 1]) / (n - d)
        assert 0.75 <= gain / (np.pi**2 / (4 * 4**d)) <= 1.0, d
