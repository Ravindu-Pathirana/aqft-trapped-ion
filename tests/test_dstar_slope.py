"""Tests for the d* slope test (task 4.3)."""

import numpy as np
import pandas as pd

from src.dstar_slope import fit, vertex


def test_vertex_finds_the_top_of_a_parabola():
    d = np.arange(2, 12)
    assert np.isclose(vertex(d, -((d - 6.3) ** 2)), 6.3)


def test_vertex_is_nan_at_the_edges():
    d = np.arange(2, 9)
    assert np.isnan(vertex(d, d.astype(float)))  # best at d = n
    assert np.isnan(vertex(d, -d.astype(float)))  # best at d = 2


def test_fit_recovers_known_slopes():
    n, eps = np.meshgrid([8, 12, 16, 20], [1e-4, 1e-3, 1e-2])
    cells = pd.DataFrame({"n": n.ravel(), "eps2q": eps.ravel()})
    cells["d"] = 1.2 + 0.5 * np.log2(1 / cells.eps2q) + 0.1 * np.log2(cells.n)
    assert np.allclose(fit(cells, "d"), [1.2, 0.5, 0.1])