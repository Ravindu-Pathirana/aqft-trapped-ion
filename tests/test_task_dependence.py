"""Tests for the task-dependence analysis (task 5.4)."""

import json

import numpy as np
import pandas as pd
import pytest
import yaml

import src.task_dependence as td
from src.tasks import task_c_distribution


def success_frame(task, success, n=4, eps2q=1e-2):
    """Rows for one n from {d: success}, with four identical inputs and many shots."""
    return pd.DataFrame([
        {"task": task, "n": n, "eps2q": eps2q, "d": d, "input": x, "success": s,
         "shots": 10**6, "counts_json": ""}
        for d, s in success.items() for x in range(4)
    ])  # fmt: skip


def tvd_frame(phi, best, n=4, eps2q=1e-2):
    """Task C rows at 10**6 shots, where degree `best` reads the ideal distribution
    and every other degree, the exact one included, reads the d = 2 distribution."""
    rows = []
    for d in range(2, n + 1):
        dist = task_c_distribution(n, None if d == best else 2, phi)
        counts = {k: round(v * 10**6) for k, v in dist.items()}
        rows.append({"task": "C", "n": n, "eps2q": eps2q, "d": d, "input": repr(phi),
                     "success": np.nan, "shots": sum(counts.values()),
                     "counts_json": json.dumps(counts)})  # fmt: skip
    return pd.DataFrame(rows)


def test_success_tasks_pick_the_highest_score():
    table = td.dependence_table({"B": success_frame("B", {2: 0.5, 3: 0.9, 4: 0.8})})
    row = table.iloc[0]
    assert row["d_star"] == row["d_lo"] == row["d_hi"] == 3
    assert row["score_d_star"] == pytest.approx(0.9)
    assert row["score_exact"] == pytest.approx(0.8)


def test_tvd_task_picks_the_lowest_tvd_and_reports_it_positive():
    table = td.dependence_table({"C": tvd_frame(0.3183, best=3)})
    row = table.iloc[0]
    assert row["metric"] == "tvd" and row["d_star"] == 3
    assert 0 <= row["score_d_star"] < 0.01 < row["score_exact"]


def test_missing_runs_are_reported():
    frame = success_frame("A", {2: 0.5, 3: 0.9}).iloc[1:]
    with pytest.raises(ValueError, match="missing runs"):
        td.dependence_table({"A": frame})


def test_task_a_runs_match_the_protocol():
    cfg = yaml.safe_load((td.ROOT / "config/experiment.yaml").read_text())
    runs = td.task_a_runs(cfg, [4, 6], 1e-2)
    assert len(runs) == cfg["inputs_per_n"] * (3 + 5)
    assert len({r["run_id"] for r in runs}) == len(runs)
    assert {r["eps2q"] for r in runs} == {1e-2}
    assert {r["spam"] for r in runs} == {cfg["h2_noise"]["spam"]}



def test_task_a_protocol_file_keeps_one_noise_level():
    # analysis.py pivots every H2-like row of local_taskA.csv, so a second eps2q breaks it
    a = pd.read_csv(td.ROOT / "results/local_taskA.csv").query("noise_tag == 'h2like'")
    assert a["eps2q"].nunique() == 1