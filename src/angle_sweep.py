"""d* under the angle-dependent gate error: slope and jumps for several b (task 4.4).

    python src/angle_sweep.py predict   write results/dstar_angle_predictions.csv, run nothing
    python src/angle_sweep.py time      time runs outside the test
    python src/angle_sweep.py run       Task A sweep (restart-safe)
    python src/angle_sweep.py analyse   tables and figure

The gate error is gate_eps in src/dstar_rules.py, with offset b: 1 is uniform, 0.241 the H2 data
sheet, 0 proportional to the angle. One-qubit errors are as in h2_noise, without SPAM.

Grid: for each b, eps_jump(d, b) x FACTORS for d = 5, 6, 7 (up to 0.05) and a coarse grid. The
run's noise_tag holds b, because the results columns have no place for it.

Slope: continuous d* is the vertex of the parabola around the best degree; cells whose best
degree is 2 or n are left out. Per b, d*_cont = a + s log2(1/eps) + c log2(n).

Jump: the error where the mean success of degree d overtakes that of d + 1. The main estimate
interpolates the first crossing in log(eps). The second one, less sensitive to shot noise, is
the root of a straight line fitted to 1 - F_(d+1) / F_d against eps over the points around the
jump. The jump per d is the geometric mean over n.

The 95% intervals resample the inputs, with one resample per n for every eps and d. The shot
noise of each input is part of the spread between inputs, so it is not added again.
"""

from __future__ import annotations

import argparse
import os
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
sys.path.insert(0, str(ROOT))  # so "python src/angle_sweep.py" finds the src package

import src.run_local as rl  # noqa: E402
from src.analysis import INK, MUTED, ORANGE, RAMP, crossing, interval, style  # noqa: E402
from src.circuits import aqft_qiskit  # noqa: E402
from src.dstar_model import no_error_probability, task_a_success  # noqa: E402
from src.dstar_rules import d_model_angle, eps_jump  # noqa: E402
from src.predict_bc import write_once  # noqa: E402
from src.results_schema import make_run_id  # noqa: E402
from src.slope_test import fit, vertex  # noqa: E402
from src.tasks import task_a_inputs  # noqa: E402

BS, DEGREES, SIZES = (1, 0.241, 0.05, 0), (5, 6, 7), (12, 16, 20)
FACTORS = (0.5, 0.7, 0.85, 1.0, 1.2, 1.4, 2.0)
COARSE, EPS_MAX = (1e-4, 3e-4, 1e-3, 3e-3, 1e-2), 0.05
INPUTS, SHOTS = 20, 100_000
N_BOOT, SEED = 1000, 2026
RESULTS, FIGURES = ROOT / "results", ROOT / "figures"
PREDICTIONS, SWEEP = RESULTS / "dstar_angle_predictions.csv", RESULTS / "angle_sweep.csv"
EXPECTED_SLOPE = {1: 0.5, 0.241: 0.5, 0: 1.0}  # stated in the task, before any run


def jump_eps(d: int, b: float) -> np.ndarray:
    """Errors simulated around one jump."""
    values = [float(f"{eps_jump(d, b) * f:.6g}") for f in FACTORS]
    return np.array([v for v in values if v <= EPS_MAX])


def eps_values(b: float) -> np.ndarray:
    return np.unique(np.concatenate([COARSE, *(jump_eps(d, b) for d in DEGREES)]))


def tag(b: float) -> str:
    return f"angle_b{b:g}"


def make_run(cfg: dict, n: int, d: int, x: int, eps: float, b: float) -> dict:
    run = {
        "platform": "local_fast", "task": "A", "n": n, "d": d, "input": x,
        "noise_tag": tag(b), "shots": SHOTS, "seed": cfg["seed"],
        "eps1q": cfg["h2_noise"]["eps1q"], "eps2q": float(eps), "spam": 0.0, "b": float(b),
    }  # fmt: skip
    return {**run, "run_id": make_run_id(**run)}


def grid(cfg: dict) -> list[dict]:
    return [
        make_run(cfg, n, d, x, eps, b)
        for b in BS for eps in eps_values(b) for n in SIZES
        for x in task_a_inputs(n, INPUTS, cfg["seed"]) for d in range(2, n + 1)
    ]  # fmt: skip


def cubes(sweep: pd.DataFrame, cfg: dict) -> dict:
    """{(b, n): success[eps, d, input]}. Raises if any run is missing."""
    out = {}
    for b in BS:
        for n in SIZES:
            g = sweep[(sweep["noise_tag"] == tag(b)) & (sweep["n"] == n)]
            t = g.pivot(index=["eps2q", "d"], columns="input", values="success").sort_index()
            shape = (len(eps_values(b)), n - 1, INPUTS)
            if t.size != np.prod(shape) or t.isna().any().any():
                raise ValueError(f"missing runs for b = {b}, n = {n}")
            out[b, n] = t.to_numpy().reshape(shape)
    return out


def model_cubes(cfg: dict) -> dict:
    """The model's own success curves, in the same form."""
    out = {}
    for n in SIZES:
        inputs = task_a_inputs(n, INPUTS, cfg["seed"])
        s0 = np.array([[task_a_success(n, d, x) for x in inputs] for d in range(2, n + 1)])
        for b in BS:
            w = np.array([[no_error_probability(aqft_qiskit(n, d), e, b) for d in range(2, n + 1)]
                          for e in eps_values(b)])  # fmt: skip
            out[b, n] = w[:, :, None] * s0
    return out


def line_root(eps: np.ndarray, low: np.ndarray, high: np.ndarray) -> float:
    """Root in eps of the line through 1 - high / low, where low is degree d and high d + 1."""
    slope, start = np.polyfit(eps, 1 - high / low, 1)
    return float(-start / slope) if slope > 0 else np.nan


def analyse(data: dict) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """(slopes per b, jumps per b, d and n, continuous d* per cell)."""
    rng = np.random.default_rng(SEED)
    picks = {n: rng.integers(0, INPUTS, size=(N_BOOT, INPUTS)) for n in SIZES}
    slopes, jumps, cells = [], [], []
    for b in BS:
        eps = eps_values(b)
        mean = {n: data[b, n].mean(axis=-1) for n in SIZES}
        boot = {n: np.moveaxis(data[b, n][:, :, picks[n]].mean(axis=-1), -1, 0) for n in SIZES}

        point = {n: vertex(np.arange(2, n + 1), mean[n]) for n in SIZES}
        used = np.concatenate([np.isfinite(point[n]) for n in SIZES])
        ns, es = np.repeat(SIZES, len(eps)), np.tile(eps, len(SIZES))
        d_cont = np.concatenate([point[n] for n in SIZES])
        draws = np.concatenate([vertex(np.arange(2, n + 1), boot[n]) for n in SIZES], axis=1)
        est = fit(ns[used], es[used], d_cont[used])
        coef = np.array([fit(ns[used], es[used], row[used]) for row in draws])
        cells += [{"b": b, "n": n, "eps2q": e, "d_cont": v} for n, e, v in zip(ns, es, d_cont)]
        row = {"b": b, "cells": int(used.sum()), "a": est[0]}
        for k, name in ((1, "s"), (2, "c")):
            lo, hi = interval(coef[:, k])
            row |= {name: est[k], f"{name}_lo": lo, f"{name}_hi": hi}
        slopes.append(row)

        for d in DEGREES:
            near = np.flatnonzero(np.isclose(eps[:, None], jump_eps(d, b), rtol=1e-6, atol=0).any(1))
            found = []
            for n in SIZES:
                low, high = (np.vstack([mean[n][None, near, i], boot[n][:, near, i]])
                             for i in (d - 2, d - 1))  # fmt: skip
                first = np.array([crossing(eps[near], g) for g in low - high])
                line = (np.array([line_root(eps[near], lo, hi) for lo, hi in zip(low, high)])
                        if len(near) > 2 else np.full(len(low), np.nan))  # fmt: skip
                found.append((first, line))
                jumps.append(jump_row(b, d, n, first, line))
            with np.errstate(divide="ignore", invalid="ignore"):
                first, line = (np.exp(np.log(np.array(v)).mean(axis=0)) for v in zip(*found))
            jumps.append(jump_row(b, d, "all", first, line))
    return pd.DataFrame(slopes), pd.DataFrame(jumps), pd.DataFrame(cells)


def jump_row(b: float, d: int, n, first: np.ndarray, line: np.ndarray) -> dict:
    """Element 0 is the estimate, the rest are bootstrap draws. 0 and inf mean off the grid."""
    # 'nearest' avoids averaging with the 0 and infinity used for off-grid values
    lo, hi = np.quantile(np.nan_to_num(first[1:], nan=np.inf, posinf=np.inf), [0.025, 0.975], method="nearest")
    line_lo, line_hi = np.nanquantile(line, [0.025, 0.975]) if np.isfinite(line[0]) else (np.nan,) * 2
    return {
        "b": b, "d": d, "n": n, "eps_jump": eps_jump(d, b), "measured": first[0], "lo": lo, "hi": hi,
        "line": line[0], "line_lo": line_lo, "line_hi": line_hi,
    }  # fmt: skip


def prediction_table(cfg: dict) -> pd.DataFrame:
    slopes, jumps, _ = analyse(model_cubes(cfg))
    rows = []

    def add(quantity, b, d, n, formula, curves, note):
        rows.append({"quantity": quantity, "b": b, "d": d, "n": n, "formula": formula,
                     "model_curves": curves, "note": note})  # fmt: skip

    for j in jumps.itertuples():
        if j.n == "all" and jump_eps(j.d, j.b).max() < eps_jump(j.d, j.b) * 1.2:
            note = "not measurable: the grid stops at eps = 0.05"
        elif j.n == "all":
            note = ("the gain constant is about 88% of the formula, so the measured jump may sit "
                    "about 12% lower in eps")  # fmt: skip
        else:
            note = "for these 20 inputs"
        curves = j.measured if 0 < j.measured < np.inf else np.nan
        add("eps_jump", j.b, j.d, j.n, eps_jump(j.d, j.b), curves, note)
    for r in slopes.itertuples():
        expected = EXPECTED_SLOPE.get(r.b, np.nan)
        add("s, slope in log2(1/eps)", r.b, "", "", expected, r.s, "formula: approximate")
        add("c, slope in log2(n)", r.b, "", "", 0.0, r.c, "")
    return pd.DataFrame(rows)


def report(cfg: dict) -> None:
    data, pred = cubes(pd.read_csv(SWEEP), cfg), pd.read_csv(PREDICTIONS)
    slopes, jumps, cells = analyse(data)
    model_slopes, _, model_cells = analyse(model_cubes(cfg))
    slopes = slopes.merge(model_slopes[["b", "s", "c"]].rename(
        columns={"s": "s_model_curves", "c": "c_model_curves"}), on="b")  # fmt: skip
    slopes.insert(2, "s_expected", slopes["b"].map(EXPECTED_SLOPE))
    p = pred[pred["quantity"] == "eps_jump"]
    jumps = jumps.astype({"n": str, "d": int}).merge(
        p.assign(n=p["n"].astype(str), d=p["d"].astype(int))[["b", "d", "n", "model_curves"]],
        on=["b", "d", "n"], validate="1:1",
    )  # fmt: skip
    jumps["ratio"], jumps["line_ratio"] = (jumps[c] / jumps["eps_jump"] for c in ("measured", "line"))
    jumps["formula_in_ci"] = jumps["eps_jump"].between(jumps["lo"], jumps["hi"])
    jumps["curves_in_ci"] = jumps["model_curves"].between(jumps["lo"], jumps["hi"])
    for name, table in (("slopes", slopes), ("jumps", jumps), ("cells", cells)):
        table.to_csv(RESULTS / f"angle_{name}.csv", index=False, float_format="%.6g")
    plot(cells, model_cells, slopes, FIGURES / "fig_dstar_vs_b.png")
    for table in (slopes, jumps):
        print(table.to_string(index=False, float_format=lambda v: f"{v:.4g}"), end="\n\n")


def plot(cells: pd.DataFrame, model: pd.DataFrame, slopes: pd.DataFrame, path: Path) -> None:
    fig, axes = plt.subplots(1, len(BS), figsize=(12, 3.9), sharey=True, layout="constrained")
    names = {1: "b = 1 (uniform)", 0.241: "b = 0.241 (H2 data sheet)", 0.05: "b = 0.05",
             0: "b = 0 (error ∝ angle)"}  # fmt: skip
    colors = dict(zip(SIZES, (RAMP[0], RAMP[1], RAMP[3])))
    for ax, b in zip(axes, BS):
        e = np.geomspace(eps_values(b)[0], eps_values(b)[-1], 400)
        ax.step(e, [d_model_angle(20, v, b) for v in e], where="mid", color=MUTED, linewidth=1.2,
                label="closed form, n = 20")  # fmt: skip
        ax.plot(e, np.minimum(np.log2(2 * np.pi / e), 20), ":", color=ORANGE, label="PFA, log₂(2π/ε)")
        for n in SIZES:
            m = model[(model["b"] == b) & (model["n"] == n)]
            c = cells[(cells["b"] == b) & (cells["n"] == n)]
            ax.plot(m["eps2q"], m["d_cont"], color=colors[n], linewidth=1)
            ax.plot(c["eps2q"], c["d_cont"], "o", color=colors[n], markersize=4.5,
                    label=f"measured, n = {n} (line: model curves)")  # fmt: skip
        r = slopes.set_index("b").loc[b]
        ax.set_title(f"{names[b]}\nslope {r.s:.2f} [{r.s_lo:.2f}, {r.s_hi:.2f}]", fontsize=10,
                     color=INK, loc="left")  # fmt: skip
        ax.set_xscale("log")
        ax.set_ylim(3, 17)
        style(ax, "Two-qubit error ε")
    axes[0].set_ylabel("Continuous d*", color=INK)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, ncols=5, fontsize=8, loc="outside lower center")
    fig.savefig(path, dpi=200)
    plt.close(fig)


def time_runs(cfg: dict) -> None:
    """Runs with an input and error rate outside the test. No score is shown."""
    total = 0.0
    for n in SIZES:
        x = next(v for v in range(2**n) if v not in task_a_inputs(n, INPUTS, cfg["seed"]))
        degrees = (2, (n + 2) // 2, n)
        start = time.perf_counter()
        for d in degrees:
            rl.simulate(make_run(cfg, n, d, x, 5.5e-3, 0.5), commit="")
        each = (time.perf_counter() - start) / len(degrees)
        runs = sum(len(eps_values(b)) for b in BS) * INPUTS * (n - 1)
        total += each * runs
        print(f"n = {n}: {each:.3f} s per run x {runs} runs")
    cores = max(1, (os.cpu_count() or 2) - 2)
    print(f"total {total / 3600:.2f} h on 1 core, {total / 7200:.2f} h on 2, "
          f"about {total / 60 / cores:.0f} min on {cores}")  # fmt: skip


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["predict", "time", "run", "analyse"])
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    args = ap.parse_args(argv)
    cfg = yaml.safe_load((ROOT / "config/experiment.yaml").read_text())
    if args.what == "predict":
        table = prediction_table(cfg)
        print(table.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
        write_once(table, PREDICTIONS)
    elif args.what == "time":
        time_runs(cfg)
    elif not PREDICTIONS.exists():
        ap.error("write and commit the predictions first")
    elif args.what == "run":
        rl.run_sweep(grid(cfg), SWEEP, args.workers)
    else:
        report(cfg)


if __name__ == "__main__":
    main()
