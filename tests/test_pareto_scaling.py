"""Tests for the Pareto frontier and scaling fits (task 5.5)."""

import numpy as np

from src import pareto_scaling as ps
from src.tasks import task_a_ideal_success


def test_pareto_keeps_only_non_dominated_points():
    cost = np.array([10, 20, 30, 40, 50])
    acc = np.array([0.5, 0.8, 0.9, 0.85, 0.95])
    assert ps.pareto(cost, acc).tolist() == [True, True, True, False, True]


def test_noiseless_success_matches_the_circuit():
    for n, d, x in [(4, 2, 5), (6, 3, 37), (8, 5, 77)]:
        assert np.isclose(ps.noiseless_success(n, d, x), task_a_ideal_success(n, d, x), atol=1e-12)


def test_angle_model_with_b_1_is_a_uniform_error():
    n, d, inputs, eps = 8, 5, [3, 77, 200], 1e-3
    s0 = np.mean([ps.noiseless_success(n, d, x) for x in inputs])
    gates = (d - 1) * (2 * n - d) / 2
    assert np.isclose(ps.angle_model(n, d, inputs, eps, b=1.0), s0 * (1 - eps) ** gates)


def test_angle_model_cheaper_small_rotations_help_the_exact_transform():
    inputs = [3, 77, 200, 1000, 4000]
    uniform = ps.angle_model(12, 12, inputs, 1e-3, b=1.0)
    angle = ps.angle_model(12, 12, inputs, 1e-3, b=0.241)
    assert angle > uniform