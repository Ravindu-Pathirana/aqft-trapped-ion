"""Tests for the local Task B and Task C sweeps (task 3.5)."""

import pytest
import yaml

import src.run_local_bc as bc
from src.results_schema import read_rows


@pytest.fixture(scope="module")
def cfg():
    return yaml.safe_load(open(bc.ROOT / "config/experiment.yaml"))


def test_sizes_respect_the_qubit_limits(cfg):
    assert all(2 * n <= bc.MAX_AER_QUBITS for n in bc.sizes(cfg, "B"))
    assert max(bc.sizes(cfg, "C")) <= cfg["tasks_bc_max_n"]


@pytest.mark.parametrize("task", ["B", "C"])
def test_grid_has_every_input_degree_and_noise(cfg, task):
    runs = bc.sweep_grid(cfg, task, [4])
    assert len(runs) == cfg["inputs_per_n"] * (4 - cfg["d_min"] + 1) * (1 + len(bc.BC_EPS2Q))
    assert len({r["run_id"] for r in runs}) == len(runs)


@pytest.mark.parametrize("task", ["B", "C"])
def test_exact_noiseless_runs_are_perfect(cfg, task):
    run = next(
        r for r in bc.sweep_grid(cfg, task, [4]) if r["d"] == 4 and r["noise_tag"] == "noiseless"
    )
    row = bc.simulate(run, "test")
    if task == "B":
        assert row["success"] == 1.0 and row["F_norm"] == pytest.approx(1.0)
    else:  # sampling a spread distribution leaves only shot noise
        assert row["tvd"] < 0.1
    assert row["ci_lo"] <= row["ci_hi"]


def test_more_noise_lowers_success(cfg):
    grid = bc.sweep_grid(cfg, "B", [4])
    runs = [r for r in grid if r["d"] == 4 and r["input"] == grid[0]["input"]]
    by_eps = {r["eps2q"]: bc.simulate(r, "test")["success"] for r in runs}
    assert by_eps[1e-2] < by_eps[0.0]


def test_sweep_is_restart_safe(cfg, tmp_path):
    out = tmp_path / "local_taskC.csv"
    runs = [r for r in bc.sweep_grid(cfg, "C", [4]) if r["d"] == 2][:3]
    assert bc.run_sweep(runs, out) == 3
    assert bc.run_sweep(runs, out) == 0
    assert len(read_rows(out)) == 3