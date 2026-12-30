"""Does d* switch where the uniform model says it does? Fine sweep around eps_k. Not run.

Superseded by task 4.4 (src/angle_sweep.py), whose b = 1 case covers the same jumps. Kept with its
committed predictions, for the record.

    python legacy/threshold_sweep.py predict   write the predictions, run nothing
    python legacy/threshold_sweep.py time      time one n = 20 run outside the test grid
    python legacy/threshold_sweep.py run       Task A sweep (restart-safe), then the analysis
    python legacy/threshold_sweep.py analyse   the analysis only

The closed form switches from d* = k + 1 to d* = k at eps_k = pi^2 / (4 * 4^k). Two flips are
predicted: eps_k itself, and eps_flip_curves, where the model's own success curves for degrees
k and k + 1 cross, for the inputs used here. Averaged over many inputs the second is about 12%
lower, because the real truncation gain per gate is about 0.88 of the closed form's, but with 20
inputs it also moves with the inputs.

Noise is h2_like_noise without SPAM: eps2q on every cp and the usual one-qubit error on h.
Task A is sampled exactly by src/fast_task_a.py. The measured flip is where the mean success of
degree k overtakes that of k + 1, interpolated in log(eps). The 95% bootstrap resamples the
shots and the inputs, with the same inputs for every eps and d of one n. The flip per k is the
geometric mean over n.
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
sys.path.insert(0, str(ROOT))  # so "python legacy/threshold_sweep.py" finds the src package

import src.run_local as rl  # noqa: E402
from src.analysis import BLUE, INK, MUTED, ORANGE, crossing, interval, style  # noqa: E402
from src.dstar_model import task_a_success  # noqa: E402
from src.dstar_rules import ALPHA, d_model, eps_threshold  # noqa: E402
from src.predict_bc import write_once  # noqa: E402
from src.results_schema import make_run_id  # noqa: E402
from src.tasks import task_a_inputs  # noqa: E402

KS, SIZES = (5, 6, 7), (12, 16, 20)
FACTORS = (0.5, 0.7, 0.85, 1.0, 1.2, 1.4, 2.0)
INPUTS, SHOTS = 20, 100_000
N_BOOT, SEED = 1000, 2026
RESULTS = FIGURES = ROOT / "legacy/results"  # never the main results/
PREDICTIONS, SWEEP = RESULTS / "threshold_predictions.csv", RESULTS / "threshold_sweep.csv"


def curve_flip(n: int, k: int, inputs: list[int]) -> float:
    """Error where the model's success curves for degrees k and k + 1 cross."""
    low, high = (np.mean([task_a_success(n, d, x) for x in inputs]) for d in (k, k + 1))
    return float((1 - (low / high) ** (1 / (n - k))) / ALPHA)


def prediction_table(seed: int) -> pd.DataFrame:
    rows = []
    for k in KS:
        for n in SIZES:
            flip = curve_flip(n, k, task_a_inputs(n, INPUTS, seed))
            for factor in FACTORS:
                eps = float(f"{eps_threshold(k) * factor:.6g}")
                rows.append({
                    "k": k, "n": n, "factor": factor, "eps2q": eps,
                    "eps_k": eps_threshold(k), "eps_flip_curves": flip,
                    "d_closed": d_model(n, eps_threshold(k) * factor),
                    "d_curves": k if eps >= flip else k + 1,
                })  # fmt: skip
    return pd.DataFrame(rows)


def make_run(cfg: dict, n: int, d: int, x: int, eps: float) -> dict:
    run = {
        "platform": "local_fast", "task": "A", "n": n, "d": d, "input": x,
        "noise_tag": "threshold", "shots": SHOTS, "seed": cfg["seed"],
        "eps1q": cfg["h2_noise"]["eps1q"], "eps2q": eps, "spam": 0.0,
    }  # fmt: skip
    return {**run, "run_id": make_run_id(**run)}


def grid(cfg: dict, predictions: pd.DataFrame) -> list[dict]:
    """Every distinct run. eps_k * 0.5 is also eps_(k+1) * 2, so neighbouring k share some."""
    runs = [
        make_run(cfg, int(p.n), d, x, float(p.eps2q))
        for p in predictions.itertuples()
        for x in task_a_inputs(int(p.n), INPUTS, cfg["seed"])
        for d in range(p.k - 1, p.k + 3)
    ]
    return list({r["run_id"]: r for r in runs}.values())


def time_one(cfg: dict, workers: int) -> None:
    """Time a run that is not part of the test: another input and error rate. No score shown."""
    n = max(SIZES)
    x = next(v for v in range(2**n) if v not in task_a_inputs(n, INPUTS, cfg["seed"]))
    start = time.perf_counter()
    for d in (4, 9):
        rl.simulate(make_run(cfg, n, d, x, 5e-3), commit="")
    each = (time.perf_counter() - start) / 2
    total = len(grid(cfg, prediction_table(cfg["seed"])))
    print(f"{each:.2f} s per run at n = {n}; {total} runs; at most "
          f"{total * each / 60:.0f} min on one core, about {total * each / workers / 60:.1f} min "
          f"with {workers} workers")  # fmt: skip


def flips(sweep: pd.DataFrame, predictions: pd.DataFrame) -> pd.DataFrame:
    """Measured flip error per (k, n), and per k as the geometric mean over n (n = 'all')."""
    rng, rows = np.random.default_rng(SEED), []
    for k, by_k in predictions.groupby("k"):
        points, boots, curves = [], [], []
        for n, p in by_k.groupby("n"):
            eps = np.sort(p["eps2q"].to_numpy())
            near = np.isclose(sweep["eps2q"].to_numpy()[:, None], eps, rtol=1e-6, atol=0).any(axis=1)
            degrees = range(k - 1, k + 3)
            g = sweep[(sweep["n"] == n) & near & sweep["d"].isin(degrees)]
            table = g.pivot(index=["eps2q", "d"], columns="input", values="success").sort_index()
            if table.shape != (len(eps) * len(degrees), INPUTS) or table.isna().any().any():
                raise ValueError(f"missing runs for k = {k}, n = {n}")
            p_hat = table.to_numpy().reshape(len(eps), len(degrees), INPUTS)[:, 1:3]  # k, k + 1
            shots = int(g["shots"].iloc[0])
            picks = rng.integers(0, INPUTS, size=(N_BOOT, INPUTS))
            draws = rng.binomial(shots, p_hat[:, :, picks]).mean(axis=-1) / shots
            gain, gains = p_hat[:, 0] - p_hat[:, 1], draws[:, 0] - draws[:, 1]
            point = crossing(eps, gain.mean(axis=-1))
            boot = np.array([crossing(eps, b) for b in gains.T])
            points.append(point)
            boots.append(boot)
            curves.append(p["eps_flip_curves"].iloc[0])
            rows.append(flip_row(k, n, point, boot, curves[-1]))
        with np.errstate(divide="ignore", invalid="ignore"):
            mean, boot = (np.exp(np.log(v).mean(axis=0)) for v in (np.array(points), np.array(boots)))
        rows.append(flip_row(k, "all", float(mean), boot, float(np.exp(np.log(curves).mean()))))
    return pd.DataFrame(rows)


def flip_row(k: int, n, point: float, boot: np.ndarray, curves: float) -> dict:
    # 'nearest' avoids averaging with the 0 and infinity used for off-grid values
    lo, hi = np.quantile(boot, [0.025, 0.975], method="nearest")
    eps_k = eps_threshold(k)
    return {
        "k": k, "n": n, "eps_k": eps_k, "eps_flip_curves": curves, "eps_flip": point,
        "ci_lo": lo, "ci_hi": hi, "ratio_to_eps_k": point / eps_k,
        "eps_k_in_ci": lo <= eps_k <= hi, "curves_in_ci": lo <= curves <= hi,
    }  # fmt: skip


def plot(table: pd.DataFrame, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 4.2), layout="constrained")
    ax.axvline(1, color=BLUE, linestyle="--", label="closed form, ε_k")
    y, labels = 0, []
    for k, group in table.groupby("k"):
        for r in group.itertuples():
            lo, mid, hi = (v / r.eps_k for v in (r.ci_lo, r.eps_flip, r.ci_hi))
            color = INK if r.n == "all" else MUTED
            ax.errorbar(mid, y, xerr=[[mid - lo], [hi - mid]], fmt="o", color=color, capsize=3,
                        label="measured flip, 95% CI" if r.n == "all" and k == KS[0] else None)  # fmt: skip
            ax.plot(r.eps_flip_curves / r.eps_k, y, "x", color=ORANGE, markersize=8,
                    label="model's own curves" if y == 0 else None)  # fmt: skip
            labels.append((y, f"d* {k + 1}→{k}, " + ("all n" if r.n == "all" else f"n = {r.n}")))
            y -= 1
        y -= 0.6
    ax.set_yticks([v for v, _ in labels], [t for _, t in labels])
    style(ax, "Two-qubit error at the flip, relative to ε_k")
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def analyse() -> None:
    table = flips(pd.read_csv(SWEEP), pd.read_csv(PREDICTIONS))
    table.to_csv(RESULTS / "threshold_flips.csv", index=False, float_format="%.6g")
    plot(table, FIGURES / "fig_threshold_sweep.png")
    print(table.to_string(index=False, float_format=lambda v: f"{v:.4g}"))


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["predict", "time", "run", "analyse"])
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    args = ap.parse_args(argv)
    cfg = yaml.safe_load((ROOT / "config/experiment.yaml").read_text())
    if args.what == "predict":
        table = prediction_table(cfg["seed"])
        print(table.to_string(index=False))
        write_once(table, PREDICTIONS)
    elif args.what == "time":
        time_one(cfg, args.workers)
    else:
        if not PREDICTIONS.exists():
            ap.error("write and commit the predictions first")
        if args.what == "run":
            rl.run_sweep(grid(cfg, pd.read_csv(PREDICTIONS)), SWEEP, args.workers)
        analyse()


if __name__ == "__main__":
    main()
