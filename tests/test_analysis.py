import numpy as np
import pandas as pd
import pytest

from src.analysis import crossing, crossover_table, dstar_table


def frame(success, **columns):
    """Rows for n = 4 from {d: success}, with four identical inputs."""
    return pd.DataFrame([
        {"n": 4, "d": d, "input": x, "success": s, "shots": 10**6, **columns}
        for d, s in success.items() for x in range(4)
    ])  # fmt: skip


def test_dstar_and_gain():
    row = dstar_table(frame({2: 0.5, 3: 0.9, 4: 0.8}), "t").iloc[0]
    assert row["d_star"] == row["d_lo"] == row["d_hi"] == 3
    assert row["gain_lo"] < row["gain"] < row["gain_hi"]
    assert row["gain"] == pytest.approx(0.1 / (1 - 1 / 16))


def test_gain_is_negative_when_exact_is_best():
    row = dstar_table(frame({2: 0.5, 3: 0.8, 4: 0.9}), "t").iloc[0]
    assert row["d_star"] == 4 and row["gain_hi"] < 0


def test_crossing():
    eps = np.array([1e-4, 1e-3, 1e-2])
    assert crossing(eps, np.array([-1, -1, 1])) == pytest.approx(10**-2.5)
    assert crossing(eps, np.array([1, 1, 1])) == 0
    assert np.isinf(crossing(eps, np.array([-1, -1, -1])))


def test_crossover_table_side_of_h2():
    low = frame({3: 0.90, 4: 0.92}, eps2q=1e-4, spam=0.0)
    high = frame({3: 0.80, 4: 0.60}, eps2q=3e-4, spam=0.0)
    stars, gains = crossover_table(pd.concat([low, high]))
    assert 1e-4 < stars["eps_star"][0] < 3e-4 and stars["H2"][0] == "above"
    assert len(gains) == 2


def test_missing_runs_are_reported():
    with pytest.raises(ValueError, match="missing runs"):
        dstar_table(frame({2: 0.5, 3: 0.9}).iloc[1:], "t")
