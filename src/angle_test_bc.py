"""Blind test of the angle-dependent d* model on Tasks B and C, b = 0.241 (task 4.5).

    python src/angle_test_bc.py predict     first: write the predictions, then commit them
    python src/angle_test_bc.py time        time runs outside the test
    python src/run_local_bc.py taskB --strong --workers 9     then the same for taskC
    python src/angle_test_bc.py compare     score the predictions

Predictions, in results/dstar_angle_predictions_BC.csv:

    angle     the model under test. Task B: d_model_angle with c = 16. Task C: best degree of
              the general form below.
    curves    Task B: best degree of the general form, for information.
    closed    Task C: d_model_angle with c = 4, for information.
    uniform   the same recipe as "angle" with b = 1, the old model
    basili, pfa   the published rules, floor(log2 n) and floor(log2(2 pi / eps))

General form: exact noiseless score at degree d, times w = the product of (1 - gate error) over
every cp in the circuit. For Task C, scored by TVD, the failed shots are taken as uniform, as in
the first test. Multiplying 1 - TVD by w instead gives the same degree in every cell here.

Pass criteria, fixed before running and the same as in task 4.2, for each task separately:

    1. "angle" lies inside the measured 95% interval in at least 80% of cells (5 of 6)
    2. its mean |error| is below that of both Basili and PFA
    3. Task B: the closed form lies inside the interval in at least 80% of cells. Here the closed
       form is the model under test, so this repeats criterion 1.

Not fully blind: d* of both tasks under uniform noise was already known at similar errors.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import yaml

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python src/angle_test_bc.py" finds the src package

import src.run_local_bc as bc  # noqa: E402
from src.analysis import AQUA, INK, MUTED, ORANGE, style  # noqa: E402
from src.dstar_model import no_error_probability, task_b_success  # noqa: E402
from src.dstar_rules import d_basili, d_model_angle, d_pfa  # noqa: E402
from src.predict_bc import write_once  # noqa: E402
from src.task_dependence import dependence_table  # noqa: E402
from src.tasks import (  # noqa: E402
    task_b_circuit,
    task_b_inputs,
    task_c_circuit,
    task_c_distribution,
    task_c_inputs,
)

RESULTS, FIGURES = ROOT / "results", ROOT / "figures"
PREDICTIONS = RESULTS / "dstar_angle_predictions_BC.csv"
RULES = ("angle", "uniform", "basili", "pfa")


def curve_degree(task: str, n: int, eps: float, b: float, k: int) -> int:
    """Best degree of the general form, averaged over k inputs."""
    score = []
    for d in range(2, n + 1):
        if task == "B":
            w = no_error_probability(task_b_circuit(n, d, 0, 0), eps, b)
            score.append(w * np.mean([task_b_success(n, d, *ab) for ab in task_b_inputs(n, k)]))
            continue
        tvds = []
        for phi in task_c_inputs(n, k):
            w = no_error_probability(task_c_circuit(n, d, phi), eps, b)
            out, ideal = (np.array(list(task_c_distribution(n, v, phi).values())) for v in (d, None))
            tvds.append(0.5 * np.abs(w * out + (1 - w) / 2**n - ideal).sum())
        score.append(-np.mean(tvds))
    return 2 + int(np.argmax(score))


def predictions() -> pd.DataFrame:
    rows, b, k = [], bc.STRONG["b"], bc.STRONG["inputs"]
    for task, sizes in bc.STRONG["sizes"].items():
        for n in sizes:
            for eps in bc.STRONG["eps2q"]:
                closed = [d_model_angle(n, eps, v, c=16 if task == "B" else 4) for v in (b, 1)]
                curves = [curve_degree(task, n, eps, v, k) for v in (b, 1)]
                angle, uniform = closed if task == "B" else curves
                rows.append({
                    "task": task, "n": n, "eps2q": eps, "angle": angle, "curves": curves[0],
                    "closed": closed[0], "uniform": uniform, "basili": d_basili(n),
                    "pfa": d_pfa(n, eps),
                })  # fmt: skip
    return pd.DataFrame(rows)


def score(cells: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for task, g in cells.groupby("task"):
        for rule in (*RULES, "curves", "closed"):
            rows.append({
                "task": task, "rule": rule, "cells": len(g),
                "inside_ci": g[rule].between(g["d_lo"], g["d_hi"]).mean(),
                "exact": (g[rule] == g["d_star"]).mean(),
                "mean_abs_err": (g[rule] - g["d_star"]).abs().mean(),
            })  # fmt: skip
    return pd.DataFrame(rows)


def criteria(table: pd.DataFrame) -> list[tuple[str, bool]]:
    t, out = table.set_index(["task", "rule"]), []
    for task in "BC":
        best = min(t.loc[(task, r), "mean_abs_err"] for r in ("basili", "pfa"))
        out.append((f"1. Task {task}: inside the interval in at least 80% of cells",
                    bool(t.loc[(task, "angle"), "inside_ci"] >= 0.8)))  # fmt: skip
        out.append((f"2. Task {task}: mean error below Basili and PFA",
                    bool(t.loc[(task, "angle"), "mean_abs_err"] < best)))  # fmt: skip
    out.append(("3. Task B: closed form inside the interval in at least 80% of cells",
                bool(t.loc[("B", "closed"), "inside_ci"] >= 0.8)))  # fmt: skip
    return out


def compare(cfg: dict) -> None:
    frames = {}
    for task in "BC":
        frames[task] = pd.read_csv(RESULTS / f"strong_task{task}.csv")
        if sorted(frames[task]["run_id"]) != sorted(r["run_id"] for r in bc.strong_grid(cfg, task)):
            raise SystemExit(f"Task {task} is not complete")
    cells = dependence_table(frames).merge(
        pd.read_csv(PREDICTIONS), on=["task", "n", "eps2q"], how="left", validate="1:1"
    )
    table = score(cells)
    cells.to_csv(RESULTS / "strong_test_cells.csv", index=False, float_format="%.5f")
    table.to_csv(RESULTS / "strong_test_summary.csv", index=False, float_format="%.4f")
    print(cells.to_string(index=False), table.round(2).to_string(index=False), sep="\n\n")
    for text, passed in criteria(table):
        print("PASS" if passed else "FAIL", text)
    plot(cells, FIGURES / "fig_dstar_model_BC.png")


def plot(cells: pd.DataFrame, path: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.4), sharey=True, layout="constrained")
    names = {"B": "Task B, adder", "C": "Task C, phase estimation"}
    marks = {"angle": ("angle-dependent model", "x", INK, 9), "uniform": ("uniform model", "+", MUTED, 10),
             "basili": ("Basili", "v", AQUA, 6), "pfa": ("PFA", "^", ORANGE, 6)}  # fmt: skip
    for row, task in zip(axes, "BC"):
        for ax, eps in zip(row, bc.STRONG["eps2q"]):
            g = cells[(cells["task"] == task) & np.isclose(cells["eps2q"], eps)]
            err = [g["d_star"] - g["d_lo"], g["d_hi"] - g["d_star"]]
            ax.errorbar(g["n"], g["d_star"], yerr=err, fmt="o", color="#257de0", capsize=4,
                        markersize=8, label="measured d*, 95% CI")  # fmt: skip
            for k, (rule, (label, marker, color, size)) in enumerate(marks.items()):
                ax.plot(g["n"] + 0.18 * (k + 1), g[rule], marker, color=color, markersize=size,
                        markeredgewidth=2 if marker in "x+" else 0, label=label)  # fmt: skip
            ax.set_title(f"{names[task]}, ε = {eps:g}", fontsize=10, color=INK, loc="left")
            ax.set_xticks(g["n"])
            style(ax, "Register size n")
        row[0].set_ylabel("Optimal degree d*", color=INK)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, ncols=5, fontsize=9, loc="outside lower center")
    fig.savefig(path, dpi=200)
    plt.close(fig)


def time_runs(cfg: dict) -> None:
    """One run per size, with an input and error outside the test. No score is shown."""
    total = 0.0
    for task, sizes in bc.STRONG["sizes"].items():
        runs = bc.strong_grid(cfg, task)
        for n in sizes:
            mine = [r for r in runs if r["n"] == n]
            inp = "1+1" if task == "B" else "0.123456789"
            if any(r["input"] == inp for r in mine):
                raise SystemExit("the timing input is part of the test")
            start = time.perf_counter()
            bc.simulate({**mine[0], "d": (n + 2) // 2, "input": inp, "eps2q": 5e-3}, commit="")
            each = time.perf_counter() - start
            total += each * len(mine)
            print(f"Task {task} n = {n}: {each:.2f} s x {len(mine)} runs", flush=True)
    print(f"total {total / 3600:.1f} h on 1 core, about {total / 60 / 9:.0f} min on 9")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["predict", "time", "compare"])
    args = ap.parse_args(argv)
    cfg = yaml.safe_load((ROOT / "config/experiment.yaml").read_text())
    if args.what == "predict":
        table = predictions()
        print(table.to_string(index=False))
        write_once(table, PREDICTIONS)
    elif args.what == "time":
        time_runs(cfg)
    else:
        compare(cfg)


if __name__ == "__main__":
    main()
