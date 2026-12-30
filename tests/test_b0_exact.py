"""Exact Task A success, and the b = 0 analysis that uses it (task 4.4)."""

import numpy as np
import pytest
import yaml

from src import b0_exact as f
from src.dstar_model import task_a_success
from src.exact_task_a import exact_success
from src.fast_task_a import sample_task_a

CFG = yaml.safe_load((f.ROOT / "config/experiment.yaml").read_text())


@pytest.mark.parametrize("n,d,x", [(1, 2, 1), (4, 4, 5), (8, 3, 201), (12, 6, 1234)])
def test_without_noise_it_is_the_product_formula(n, d, x):
    assert exact_success(n, d, x, 0.0)[0] == pytest.approx(task_a_success(n, d, x), abs=1e-12)


@pytest.mark.parametrize("b", [1, 0.241, 0])
@pytest.mark.parametrize("n,d", [(5, 2), (6, 4), (7, 7)])
def test_agrees_with_the_sampler(n, d, b):
    """Large errors, so that shots with several errors matter."""
    x, shots = 2**n // 3, 400_000
    p = exact_success(n, d, x, 0.08, 0.01, b)[0]
    hits = sample_task_a(n, d, x, shots, np.random.default_rng(n), eps1q=0.01, eps2q=0.08, b=b) == x
    assert abs(hits.mean() - p) < 4.5 * np.sqrt(p * (1 - p) / shots)


def test_capped_cells():
    assert not f.uncapped([12], np.array([1e-3]))[12][0]  # eps_jump(11, 0) = 1.2e-3
    assert all(k.all() for k in f.uncapped(f.SIZES, f.eps_grid()).values())


def test_fit_on_the_models_own_curves():
    eps = f.eps_grid()
    mean = {n: v.mean(-1) for n, v in f.curves(f.SIZES, eps, CFG["seed"]).items()}
    r = f.slope_fit(mean, {n: v[None] for n, v in mean.items()}, eps, f.uncapped(f.SIZES, eps))
    assert r["s"] == pytest.approx(1, abs=0.1) and r["s_lo"] == pytest.approx(r["s"])


@pytest.mark.parametrize("d", [6, 9])
def test_finite_size_shift_of_the_jump(d):
    """Averaged over every input at n = 12, the jump is mean(1 - 2^-m) of the formula, m = 1..n-d."""
    n, x = 12, np.arange(2**12)
    low, high = (np.mean([task_a_success(n, k, v) for v in x]) for k in (d, d + 1))
    eps_next = 1 - (low / high) ** (1 / (n - d))  # error of R_(d+1) at which both degrees tie
    ratio = eps_next / 2.0**-d / f.eps_jump(d, 0)
    assert ratio == pytest.approx(np.mean(1 - 2.0 ** -np.arange(1, n - d + 1)), rel=0.01)
