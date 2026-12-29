"""The angle sweep's grid and analysis, on data that follow the model exactly (task 4.4)."""

import numpy as np
import pandas as pd
import pytest
import yaml

from src import angle_sweep as an
from src.dstar_model import gates

CFG = yaml.safe_load((an.ROOT / "config/experiment.yaml").read_text())


@pytest.fixture(scope="module")
def model():
    return an.model_cubes(CFG)


def test_grid_has_no_duplicates_and_stays_below_the_limit():
    runs = an.grid(CFG)
    assert len({r["run_id"] for r in runs}) == len(runs)
    assert max(r["eps2q"] for r in runs) <= an.EPS_MAX
    assert {r["b"] for r in runs} == set(an.BS)


def test_uniform_weights_match_the_uniform_model(model):
    ratio = model[1, 16][3] / model[1, 16][0]
    eps, d = an.eps_values(1), np.arange(2, 17)
    expected = ((1 - eps[3]) / (1 - eps[0])) ** gates(16, d)
    assert np.allclose(ratio, expected[:, None])


def test_analysis_recovers_the_model(model):
    slopes, jumps, _ = an.analyse(model)
    slopes = slopes.set_index("b")
    assert slopes.loc[1, "s"] == pytest.approx(0.5, abs=0.05)
    assert slopes.loc[0, "s"] > 0.8
    for r in jumps[(jumps["n"] != "all") & (jumps["b"] == 1)].itertuples():
        assert r.lo <= r.measured <= r.hi
        assert r.line == pytest.approx(r.measured, rel=0.02)


def test_missing_runs_are_reported():
    sweep = pd.DataFrame(an.grid(CFG)).assign(success=0.5)
    an.cubes(sweep, CFG)
    with pytest.raises(ValueError, match="missing runs"):
        an.cubes(sweep.iloc[1:], CFG)
