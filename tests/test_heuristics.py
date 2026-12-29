"""Heuristic head-to-head (task 5.2)."""

import numpy as np
import pandas as pd
import pytest

from src import heuristics as h
from src.dstar_rules import d_model, d_model_B


@pytest.fixture(scope="module")
def result():
    return h.run()


def toy(scores: dict[int, list[float]], n: int) -> pd.DataFrame:
    return pd.DataFrame([
        {"n": n, "d": d, "input": str(i), "eps2q": 0.01, "spam": 0.0, "score": s, "n_cp_logical": 10 * d}
        for d, values in scores.items() for i, s in enumerate(values)
    ])  # fmt: skip


def test_lost_error_and_gates_by_hand():
    # n = 5, eps = 0.01: Basili gives 2, PFA and the exact QFT give 5, the uniform model gives 4
    cells, _ = h.compare(toy({2: [0.5, 0.7], 3: [0.9, 0.9], 4: [0.8, 0.9], 5: [0.7, 0.8]}, 5), "A, uniform")
    c = cells.set_index("policy")
    assert (c["d_star"] == 3).all()
    assert c["d"].to_dict() == {"basili": 2, "pfa": 5, "model": 4, "exact": 5}
    assert c["error"].to_dict() == {"basili": -1, "pfa": 2, "model": 1, "exact": 2}
    np.testing.assert_allclose(c.loc[["basili", "pfa", "model"], "lost"], [30, 15, 5])
    assert c.loc["pfa", "extra_gates"] == 20
    assert (c["lost_lo"] <= c["lost"]).all() and (c["lost"] <= c["lost_hi"]).all()


def test_missing_run_is_an_error():
    with pytest.raises(ValueError, match="missing runs"):
        h.compare(toy({2: [0.5], 3: [0.9], 5: [0.7]}, 5), "A, uniform")


def test_model_policy_is_the_uniform_rule_at_b_1():
    for n in range(4, 21, 2):
        for eps in (1e-4, 3e-4, 1e-3, 3e-3, 1e-2):
            assert h.degree("model", "A", n, eps, 1.0) == d_model(n, eps)
            assert h.degree("model", "B", n, eps, 1.0) == d_model_B(n, eps)


def test_agrees_with_the_tables_already_reported(result):
    cells, table = result
    t = table.set_index(["group", "policy"])
    old = pd.read_csv(h.RESULTS / "strong_test_summary.csv").set_index(["task", "rule"])
    for task in "BC":
        for policy, rule in (("basili", "basili"), ("pfa", "pfa"), ("model", "angle")):
            new, ref = t.loc[(f"{task}, angle", policy)], old.loc[(task, rule)]
            assert new["exact_match"] / new["cells"] == pytest.approx(ref["exact"], abs=1e-4)
            assert new["inside_ci"] / new["cells"] == pytest.approx(ref["inside_ci"], abs=1e-4)
            assert new["mean_abs_error"] == pytest.approx(ref["mean_abs_err"], abs=1e-4)
    a = t.loc["A, uniform"]
    assert a.loc[["model", "pfa", "basili"], "exact_match"].tolist() == [125, 25, 6]
    assert (cells["lost"] >= 0).all()
    assert (cells.loc[cells["error"] == 0, "lost"] == 0).all()
