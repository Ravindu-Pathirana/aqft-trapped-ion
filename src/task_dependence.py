"""Does the optimal degree d* depend on the task? Tasks A, B and C compared (task 5.4).

    python src/task_dependence.py

The two published rules disagree by a factor of three at n = 20: Basili's d = log2(n)
came from QFT arithmetic (like Task B), PFA-TQFT's d = log2(2 pi / eps2q) from phase
estimation scored by TVD (like Task C). Here the circuits, noise model and shots are the
same for all three tasks and only the objective changes, so any difference in d* comes
from the objective.

    Task A   known-answer transform, success probability (higher is better)
    Task B   Draper adder, success probability (higher is better)
    Task C   phase estimation, TVD to the ideal distribution (lower is better)

Reads local_taskA.csv, local_taskB.csv and local_taskC.csv in results/, using the
H2-like rows at eps2q = 1e-3 and 1e-2. Task A had only 1e-3, so its 1e-2 rows are run
first with the exact fast sampler into results/local_taskA_eps1e-2.csv (restart-safe,
about a second). local_taskA.csv is left as it is, since analysis.py reads all of it.
Writes results/task_dependence.csv and figures/fig_task_dependence.png.

d* is the degree with the best mean score over inputs. Its 95% interval comes from a
percentile bootstrap that resamples both the inputs and the shots of every run.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import yaml

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python src/task_dependence.py" finds the src package

import src.run_local as rl  # noqa: E402
from src.analysis import INK, MUTED, N_BOOT, SEED, interval, style  # noqa: E402
from src.dstar_rules import d_basili, d_pfa  # noqa: E402
from src.metrics import tvd  # noqa: E402
from src.results_schema import make_run_id  # noqa: E402
from src.tasks import task_a_inputs, task_c_distribution  # noqa: E402

EPS = (1e-3, 1e-2)  # the two-qubit error rates of the Task B and C sweeps
TASKS = {
    "A": ("success", "Task A: transform, success"),
    "B": ("success", "Task B: adder, success"),
    "C": ("tvd", "Task C: phase estimation, TVD"),
}
COLORS = {"A": "#257de0", "B": "#f47230", "C": "#00b894"}
COLUMNS = [
    "n", "eps2q", "task", "metric", "d_star", "d_lo", "d_hi",
    "score_d_star", "score_exact", "n_inputs",
]  # fmt: skip


def task_a_runs(cfg: dict, n_values: list[int], eps2q: float) -> list[dict]:
    """Task A runs at one two-qubit error, built like run_local's own grid."""
    runs = []
    for n in n_values:
        for x in task_a_inputs(n, cfg["inputs_per_n"], cfg["seed"]):
            for d in range(cfg["d_min"], n + 1):
                run = {
                    "platform": "local_fast", "task": "A", "n": n, "d": d, "input": x,
                    "noise_tag": "h2like", "shots": cfg["shots"], "seed": cfg["seed"],
                    **{**cfg["h2_noise"], "eps2q": eps2q},
                }  # fmt: skip
                runs.append({**run, "run_id": make_run_id(**run)})
    return runs


def boot_scores(group: pd.DataFrame, task: str, rng: np.random.Generator):
    """(degrees, mean[d], bootstrap[B, d]) for one task, n and noise level.

    Scores are oriented so that higher is better: success, or minus the TVD.
    Each run's shots are resampled, then the inputs are resampled.
    """
    n = int(group["n"].iloc[0])
    degrees = np.sort(group["d"].unique())
    inputs = list(dict.fromkeys(group["input"]))
    if len(group) != len(degrees) * len(inputs):
        raise ValueError(f"missing runs for task {task}, n = {n}")
    shots = int(group["shots"].iloc[0])
    rows = group.set_index(["input", "d"])
    per_run = np.empty((len(inputs), len(degrees), N_BOOT))
    mean_run = np.empty((len(inputs), len(degrees)))
    for i, inp in enumerate(inputs):
        ideal = task_c_distribution(n, None, float(inp)) if task == "C" else None
        for j, d in enumerate(degrees):
            row = rows.loc[(inp, d)]
            if task == "C":
                counts = json.loads(row["counts_json"])
                keys = sorted(set(counts) | set(ideal))
                p = np.array([counts.get(k, 0) for k in keys]) / shots
                q = np.array([ideal.get(k, 0.0) for k in keys])
                resampled = rng.multinomial(shots, p, size=N_BOOT) / shots
                per_run[i, j] = -0.5 * np.abs(resampled - q).sum(axis=1)
                mean_run[i, j] = -tvd(ideal, dict(zip(keys, p)))
            else:
                s = float(row["success"])
                per_run[i, j] = rng.binomial(shots, s, size=N_BOOT) / shots
                mean_run[i, j] = s
    picks = rng.integers(0, len(inputs), size=(N_BOOT, len(inputs)))
    boot = per_run[picks, :, np.arange(N_BOOT)[:, None]].mean(axis=1)
    return degrees, mean_run.mean(axis=0), boot


def dependence_table(frames: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """One row per (n, eps2q, task) with d* and its interval."""
    rng, rows = np.random.default_rng(SEED), []
    for task, df in frames.items():
        metric = TASKS[task][0]
        for (n, eps2q), group in df.groupby(["n", "eps2q"]):
            degrees, mean, boot = boot_scores(group, task, rng)
            d_lo, d_hi = interval(degrees[boot.argmax(axis=1)])
            sign = -1 if metric == "tvd" else 1  # report the TVD itself, not minus it
            rows.append({
                "n": n, "eps2q": eps2q, "task": task, "metric": metric,
                "d_star": degrees[mean.argmax()], "d_lo": d_lo, "d_hi": d_hi,
                "score_d_star": sign * mean.max(), "score_exact": sign * mean[-1],
                "n_inputs": group["input"].nunique(),
            })  # fmt: skip
    return pd.DataFrame(rows, columns=COLUMNS).sort_values(["eps2q", "n", "task"])


def plot(table: pd.DataFrame, path: Path) -> None:
    fig, axes = plt.subplots(1, len(EPS), figsize=(9, 4.2), sharey=True, layout="constrained")
    for ax, eps in zip(axes, EPS):
        sub = table[np.isclose(table["eps2q"], eps)]
        n_all = np.sort(sub["n"].unique())
        ax.plot(n_all, n_all, color="#cccccc", linewidth=1, label="d = n (exact QFT)")
        ax.plot(n_all, [d_basili(n) for n in n_all], ":", color=MUTED,
                label="Basili: log2 n")  # fmt: skip
        pfa = [d_pfa(n, eps) for n in n_all]
        ax.plot(n_all, pfa, "--", color=MUTED, label="PFA: log2(2pi/eps)")
        for k, (task, (_, label)) in enumerate(TASKS.items()):
            t = sub[sub["task"] == task]
            x = t["n"].to_numpy() + (k - 1) * 0.18  # side by side, so the bars do not hide
            err = [t["d_star"] - t["d_lo"], t["d_hi"] - t["d_star"]]
            ax.errorbar(x, t["d_star"], yerr=err, fmt="o", color=COLORS[task], capsize=3,
                        markersize=6, label=label)  # fmt: skip
        ax.set_title(f"two-qubit error {eps:g}", fontsize=10, color=INK, loc="left")
        ax.set_xticks(n_all)
        style(ax, "register size n")
    axes[0].set_ylabel("optimal degree d*  (95% interval)", color=INK)
    axes[-1].legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle("Optimal degree by task, same circuits and H2-like noise", fontsize=11)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    results, figures = ROOT / "results", ROOT / "figures"
    cfg = yaml.safe_load((ROOT / "config/experiment.yaml").read_text())
    b = pd.read_csv(results / "local_taskB.csv").query("noise_tag == 'h2like'")
    c = pd.read_csv(results / "local_taskC.csv").query("noise_tag == 'h2like'")
    n_values = sorted(set(b["n"]) | set(c["n"]))

    extra = results / "local_taskA_eps1e-2.csv"  # a file of its own: see the docstring
    rl.run_sweep(task_a_runs(cfg, n_values, 1e-2), extra, workers=1)
    a = pd.concat([pd.read_csv(results / "local_taskA.csv"), pd.read_csv(extra)])
    a = a.query("noise_tag == 'h2like' and n in @n_values")

    frames = {k: df[df["eps2q"].isin(EPS)] for k, df in {"A": a, "B": b, "C": c}.items()}
    table = dependence_table(frames)
    table.to_csv(results / "task_dependence.csv", index=False, float_format="%.5f")
    figures.mkdir(exist_ok=True)
    plot(table, figures / "fig_task_dependence.png")
    wide = table.pivot_table(index=["eps2q", "n"], columns="task", values="d_star")
    print(wide.to_string())


if __name__ == "__main__":
    main()