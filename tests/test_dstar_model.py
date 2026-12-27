"""Tests for the d* loss-balance model (tasks 4.1, 4.2)."""

import numpy as np
import pytest

from src import dstar_model as dm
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