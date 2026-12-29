"""The blind B/C test with angle noise: grid, runner and scoring (task 4.5)."""

import pandas as pd
import yaml

from src import angle_test_bc as at
from src import run_local_bc as bc
from src.dstar_model import no_error_probability
from src.results_schema import read_rows
from src.tasks import task_b_circuit

CFG = yaml.safe_load((at.ROOT / "config/experiment.yaml").read_text())


def test_grid():
    b, c = bc.strong_grid(CFG, "B"), bc.strong_grid(CFG, "C")
    assert len(b) == 20 * 2 * (3 + 5 + 7) and len(c) == 20 * 2 * (5 + 7 + 9)
    assert len({r["run_id"] for r in b + c}) == len(b + c)
    assert {(r["b"], r["shots"]) for r in b + c} == {(0.241, 10_000)}


def test_runs_in_parallel_and_restarts(tmp_path):
    runs = [{**r, "shots": 200} for r in bc.strong_grid(CFG, "B")[:4]]
    out = tmp_path / "b.csv"
    assert bc.run_sweep(runs[:3], out, workers=2) == 3
    assert bc.run_sweep(runs, out, workers=2) == 1
    rows = read_rows(out)
    assert [r["run_id"] for r in rows] == [r["run_id"] for r in runs]
    assert {r["noise_tag"] for r in rows} == {"angle_b0.241"}


def test_noise_reaches_the_circuit():
    """Mean success of small adders is close to noiseless success x chance of no error."""
    run = {**bc.strong_grid(CFG, "B")[0], "d": 4, "eps2q": 1e-2, "shots": 20_000}
    row = bc.simulate(run, commit="")
    w = no_error_probability(task_b_circuit(4, 4, 0, 0), 1e-2, 0.241)
    assert w - 0.01 < row["success"] < w + 0.03  # a few errors leave the answer intact


def test_scoring():
    cells = pd.DataFrame({
        "task": ["B"] * 5 + ["C"] * 5, "d_star": 5, "d_lo": 5, "d_hi": 6, "angle": [5, 5, 5, 6, 7] * 2,
        "closed": [5, 5, 5, 6, 7] * 2, "curves": 5, "uniform": 4, "basili": 3, "pfa": 8,
    })  # fmt: skip
    table = at.score(cells)
    assert all(ok for _, ok in at.criteria(table))
    t = table.set_index(["task", "rule"])
    assert t.loc[("B", "angle"), "inside_ci"] == 0.8 and t.loc[("B", "angle"), "exact"] == 0.6
    cells.loc[0, "closed"] = cells.loc[0, "angle"] = 9
    assert not all(ok for _, ok in at.criteria(at.score(cells)))
