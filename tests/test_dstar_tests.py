"""Checks of the slope, threshold and strong test code on made-up data (tasks 4.3 to 4.5)."""

import numpy as np
import pandas as pd
import pytest
import yaml

from src import slope_test as st
from src import strong_test as strong
from src import threshold_sweep as ts
from src.dstar_model import gates, task_a_success
from src.predict_bc import write_once
from src.tasks import task_a_inputs

CFG = yaml.safe_load((ts.ROOT / "config/experiment.yaml").read_text())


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


def test_threshold_grid_and_flip_analysis():
    """Noise that follows the model exactly must give back the model's own flips."""
    p = ts.prediction_table(CFG["seed"])
    runs = ts.grid(CFG, p)
    # 3 k x 3 n x 7 errors x 20 inputs x 4 degrees, less the runs that k and k + 1 share:
    # 2 pairs x 3 n x 1 error x 20 inputs x 3 degrees
    assert len(runs) == len({r["run_id"] for r in runs}) == 5040 - 360
    s0 = {(n, d, x): task_a_success(n, d, x) for n in ts.SIZES for d in range(4, 10)
          for x in task_a_inputs(n, ts.INPUTS, CFG["seed"])}  # fmt: skip
    sweep = pd.DataFrame(runs)
    sweep["success"] = [s0[r["n"], r["d"], r["input"]] * (1 - r["eps2q"]) ** gates(r["n"], r["d"])
                        for r in runs]  # fmt: skip
    table = ts.flips(sweep, p)
    assert len(table) == 12
    assert np.allclose(table["eps_flip"], table["eps_flip_curves"], rtol=0.01)
    assert (table["ci_lo"] <= table["eps_flip"]).all() and (table["eps_flip"] <= table["ci_hi"]).all()
    with pytest.raises(ValueError, match="missing runs"):
        ts.flips(sweep.iloc[1:], p)


def test_strong_grid():
    b, c = strong.grid(CFG, "B"), strong.grid(CFG, "C")
    assert len(b) == 20 * 2 * (3 + 5 + 7) and len(c) == 20 * 2 * (5 + 7 + 9)
    assert {r["shots"] for r in b + c} == {10_000}
    assert {r["eps2q"] for r in b + c} == {1e-3, 1e-2}


def test_predictions_are_never_overwritten(tmp_path):
    path, table = tmp_path / "p.csv", pd.DataFrame({"d": [1]})
    assert write_once(table, path) and not write_once(table, path)
    with pytest.raises(SystemExit):
        write_once(table + 1, path)
    assert path.read_text() == "d\n1\n"
