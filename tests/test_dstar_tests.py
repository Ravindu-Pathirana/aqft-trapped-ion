"""Checks of the slope fit and of the write-once predictions, on made-up data (tasks 4.3 to 4.5)."""

import numpy as np
import pandas as pd
import pytest

from src import slope_test as st
from src.predict_bc import write_once


def test_vertex():
    d = np.arange(2, 12)
    assert st.vertex(d, -((d - 6.3) ** 2)) == pytest.approx(6.3)
    assert np.isnan(st.vertex(d, d * 1.0)) and np.isnan(st.vertex(d, -d * 1.0))
    both = st.vertex(d, np.array([-((d - 4.8) ** 2), d * 1.0]))
    assert both[0] == pytest.approx(4.8) and np.isnan(both[1])


def test_fit_recovers_known_slopes():
    n, eps = (v.ravel() for v in np.meshgrid([8.0, 12, 16, 20], [1e-4, 1e-3, 1e-2]))
    d = 1.2 + 0.5 * np.log2(1 / eps) + 0.1 * np.log2(n)
    d[0] = np.nan
    assert np.allclose(st.fit(n, eps, d), [1.2, 0.5, 0.1])


def test_predictions_are_never_overwritten(tmp_path):
    path, table = tmp_path / "p.csv", pd.DataFrame({"d": [1]})
    assert write_once(table, path) and not write_once(table, path)
    with pytest.raises(SystemExit):
        write_once(table + 1, path)
    assert path.read_text() == "d\n1\n"
