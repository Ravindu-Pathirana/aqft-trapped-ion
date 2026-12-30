"""Strong test of the uniform-error d* model on Tasks B and C. Not run.

Superseded by task 4.5 (src/angle_test_bc.py) on 29 December 2026, before any run, when the main
model became angle dependent. Kept so that its committed predictions can
still be tested. Its files have "uniform" in their names.

    python legacy/strong_test.py predict    first: write the predictions, then commit them
    python legacy/strong_test.py time       time runs outside the test grid
    python legacy/strong_test.py taskB      run Task B (restart-safe)
    python legacy/strong_test.py taskC      run Task C (restart-safe)
    python legacy/strong_test.py compare    score the model and the published rules

The runs use the grid, noise and simulator of src/run_local_bc.py, without the noiseless rows.
Measured d* and its 95% interval come from src/task_dependence.py, as in the first test. The
pass criteria are in notes/strong_tests_preregistration.md.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python legacy/strong_test.py" finds the src package

import src.run_local_bc as bc  # noqa: E402
from src.dstar_model import plot_bc, predictions, summary  # noqa: E402
from src.dstar_rules import d_basili, d_pfa  # noqa: E402
from src.predict_bc import write_once  # noqa: E402
from src.task_dependence import dependence_table  # noqa: E402

INPUTS, SHOTS = 20, 10_000
SIZES = {"B": (4, 6, 8), "C": (6, 8, 10)}
RESULTS = FIGURES = ROOT / "legacy/results"  # never the main results/
PREDICTIONS = RESULTS / "dstar_model_predictions_BC_strong.csv"


def grid(cfg: dict, task: str) -> list[dict]:
    cfg = {**cfg, "inputs_per_n": INPUTS, "shots": SHOTS}
    return [r for r in bc.sweep_grid(cfg, task, SIZES[task]) if r["noise_tag"] == "h2like"]


def time_runs(cfg: dict) -> None:
    """Time one middle-degree run per size, at an input and error outside the test."""
    total = 0.0
    for task, sizes in SIZES.items():
        runs = grid(cfg, task)
        for n in sizes:
            mine = [r for r in runs if r["n"] == n]
            inp = "1+1" if task == "B" else "0.123456789"
            if any(r["input"] == inp for r in mine):
                raise SystemExit("the timing input is part of the test")
            run = {**mine[0], "d": (n + 2) // 2, "input": inp, "eps2q": 5e-3}
            start = time.perf_counter()
            bc.simulate(run, commit="")
            each = time.perf_counter() - start
            total += each * len(mine)
            print(f"Task {task} n = {n}: {each:.2f} s per run x {len(mine)} runs = "
                  f"{each * len(mine) / 60:.1f} min", flush=True)  # fmt: skip
    print(f"total about {total / 60:.0f} min")


def compare() -> pd.DataFrame:
    frames = {t: pd.read_csv(RESULTS / f"strong_uniform_task{t}.csv") for t in SIZES}
    for task, df in frames.items():
        cfg = yaml.safe_load((ROOT / "config/experiment.yaml").read_text())
        if set(df["run_id"]) != {r["run_id"] for r in grid(cfg, task)}:
            raise SystemExit(f"Task {task} is not complete")
    r = dependence_table(frames).merge(
        pd.read_csv(PREDICTIONS), on=["task", "n", "eps2q"], how="left", validate="1:1"
    )
    r["model"] = r["d_model"]
    r["basili"] = [d_basili(n) for n in r["n"]]
    r["pfa"] = [d_pfa(n, e) for n, e in zip(r["n"], r["eps2q"])]
    r.to_csv(RESULTS / "strong_uniform_cells.csv", index=False)
    table = summary(r, ["task"])
    table.to_csv(RESULTS / "strong_uniform_summary.csv", index=False)
    print(r.to_string(index=False), table.to_string(index=False), sep="\n\n")
    for task, g in table.groupby("task"):
        t = g.set_index("rule")
        rest = min(t.loc["basili", "mean_abs_err"], t.loc["pfa", "mean_abs_err"])
        report(f"1. Task {task}: model inside the CI in at least 80% of cells",
               t.loc["model", "inside_ci"] >= 0.8)  # fmt: skip
        report(f"2. Task {task}: model error below both rules", t.loc["model", "mean_abs_err"] < rest)
    b = r[r["task"] == "B"]
    share = ((b["d_closed"] >= b["d_lo"]) & (b["d_closed"] <= b["d_hi"])).mean()
    report("3. Task B: closed form inside the CI in at least 80% of cells", share >= 0.8)
    plot_bc(r, FIGURES / "fig_dstar_uniform_BC.png")
    return r


def report(criterion: str, passed: bool) -> None:
    print(f"{'PASS' if passed else 'FAIL'}  {criterion}")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["predict", "time", "taskB", "taskC", "compare"])
    args = ap.parse_args(argv)
    cfg = yaml.safe_load((ROOT / "config/experiment.yaml").read_text())
    if args.what == "predict":
        write_once(predictions(SIZES["B"], SIZES["C"], INPUTS), PREDICTIONS)
        return
    if args.what == "time":
        time_runs(cfg)
        return
    if not PREDICTIONS.exists():
        ap.error("write and commit the predictions first: python legacy/strong_test.py predict")
    if args.what == "compare":
        compare()
    else:
        task = args.what[-1]
        bc.run_sweep(grid(cfg, task), RESULTS / f"strong_uniform_task{task}.csv")


if __name__ == "__main__":
    main()
