"""Heuristic head-to-head: what each rule for d* costs (task 5.2).

    python src/heuristics.py

Reads sweeps that already exist and runs no simulation. Writes results/heuristic_cells.csv,
results/heuristic_error.csv and figures/fig_heuristics.png.

Policies for choosing the degree:

    basili   floor(log2 n)
    pfa      floor(log2(2 pi / eps))
    model    our rule, d_model_angle, with the offset b of the noise used and c = 16 for Task B
    exact    d = n, no truncation

Two measures per cell (one n and one noise level), as defined in the proposal:

    error    the policy's degree minus the measured d*
    lost     score at d* minus score at the policy's degree, in points (0 to 100).
             The score is the normalised fidelity for Tasks A and B, and 1 - TVD for Task C.

extra_gates is the policy's number of controlled rotations minus that of d*, over the circuit.

Intervals of "lost" are 95% bootstraps over the inputs, with one resample per task and n for
every noise level, because those cells share their inputs. d* stays fixed at its measured value
in them. As d* is the best degree in the same data, "lost" is slightly too large for every
policy, by about the shot noise. The intervals of d* come from the tables that already report
them (INTERVALS), so the counts agree; only "A, angle" has none and is computed here.

Not independent for our rule: the uniform rule was derived after the "A, uniform" sweep was seen.
The other three groups were run after our predictions were committed.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python src/heuristics.py" finds the src package

from src.analysis import AQUA, BLUE, INK, MUTED, ORANGE, interval, style  # noqa: E402
from src.dstar_rules import H2_B, d_basili, d_model_angle, d_pfa  # noqa: E402

N_BOOT, SEED = 1000, 2026
RESULTS, FIGURES = ROOT / "results", ROOT / "figures"
POLICIES = ("basili", "pfa", "model", "exact")
# group: (file, noise_tag, task, offset b)
GROUPS = {
    "A, uniform": ("local_sweep_eps.csv", "sweep", "A", 1.0),
    "A, angle": ("angle_sweep.csv", "angle_b0.241", "A", H2_B),
    "B, angle": ("strong_taskB.csv", "angle_b0.241", "B", H2_B),
    "C, angle": ("strong_taskC.csv", "angle_b0.241", "C", H2_B),
}
INTERVALS = {
    "A, uniform": "dstar_model_taskA.csv",
    "B, angle": "strong_test_cells.csv",
    "C, angle": "strong_test_cells.csv",
}


def degree(policy: str, task: str, n: int, eps: float, b: float) -> int:
    if policy == "model":
        return d_model_angle(n, eps, b, c=16.0 if task == "B" else 4.0)
    return {"basili": d_basili(n), "pfa": d_pfa(n, eps), "exact": n}[policy]


def load(group: str) -> pd.DataFrame:
    file, tag, task, _ = GROUPS[group]
    cols = ["n", "d", "input", "noise_tag", "eps2q", "spam", "F_norm", "tvd", "n_cp_logical"]
    df = pd.read_csv(RESULTS / file, usecols=cols, dtype={"input": str})
    df = df[df["noise_tag"] == tag].copy()
    df["score"] = 1 - df["tvd"] if task == "C" else df["F_norm"]
    return df


def compare(df: pd.DataFrame, group: str) -> tuple[pd.DataFrame, dict]:
    """(one row per cell and policy, bootstrap draws of "lost" per cell and policy)."""
    _, _, task, b = GROUPS[group]
    rng, rows, draws, picks = np.random.default_rng(SEED), [], {}, {}
    for (n, eps, spam), g in df.groupby(["n", "eps2q", "spam"]):
        t = g.pivot(index="input", columns="d", values="score").sort_index()
        if t.isna().any().any() or list(t.columns) != list(range(2, n + 1)):
            raise ValueError(f"missing runs in {group}: n = {n}, eps = {eps}")
        picks.setdefault(n, rng.integers(0, len(t), size=(N_BOOT, len(t))))
        s, gates = t.to_numpy(), g.groupby("d")["n_cp_logical"].first()
        mean, boot = s.mean(axis=0), s[picks[n]].mean(axis=1)  # index 0 is d = 2
        best = int(mean.argmax()) + 2
        d_lo, d_hi = interval(boot.argmax(axis=1) + 2)
        for policy in POLICIES:
            d = degree(policy, task, n, eps, b)
            lost = 100 * (boot[:, best - 2] - boot[:, d - 2])
            lo, hi = interval(lost)
            draws[n, eps, spam, policy] = lost
            rows.append({
                "group": group, "n": n, "eps2q": eps, "spam": spam, "policy": policy,
                "d_star": best, "d_lo": d_lo, "d_hi": d_hi, "d": d, "error": d - best,
                "lost": 100 * (mean[best - 2] - mean[d - 2]), "lost_lo": lo, "lost_hi": hi,
                "extra_gates": int(gates[d] - gates[best]),
            })  # fmt: skip
    return pd.DataFrame(rows), draws


def use_published(cells: pd.DataFrame, group: str) -> pd.DataFrame:
    """Replace the interval of d* by the one already reported for the same cell."""
    if group not in INTERVALS:
        return cells
    old = pd.read_csv(RESULTS / INTERVALS[group])
    if "task" in old:
        old = old[old["task"] == GROUPS[group][2]]
    keys = [k for k in ("n", "eps2q", "spam") if k in old]
    out = cells.drop(columns=["d_lo", "d_hi"]).merge(
        old[[*keys, "d_star", "d_lo", "d_hi"]], on=keys, how="left", validate="m:1",
        suffixes=("", "_old"),
    )  # fmt: skip
    if not (out["d_star"] == out["d_star_old"]).all():
        raise ValueError(f"d* differs from {INTERVALS[group]}")
    return out[cells.columns]


def summary(cells: pd.DataFrame, draws: dict) -> pd.DataFrame:
    rows = []
    for (group, policy), g in cells.groupby(["group", "policy"], sort=False):
        lost = np.mean([draws[group][k] for k in zip(g["n"], g["eps2q"], g["spam"], g["policy"])], axis=0)
        lo, hi = interval(lost)
        rows.append({
            "group": group, "policy": policy, "cells": len(g),
            "exact_match": int((g["error"] == 0).sum()),
            "inside_ci": int(g["d"].between(g["d_lo"], g["d_hi"]).sum()),
            "mean_error": g["error"].mean(), "mean_abs_error": g["error"].abs().mean(),
            "mean_lost": g["lost"].mean(), "lost_lo": lo, "lost_hi": hi,
            "max_lost": g["lost"].max(), "mean_extra_gates": g["extra_gates"].mean(),
        })  # fmt: skip
    return pd.DataFrame(rows)


def run() -> tuple[pd.DataFrame, pd.DataFrame]:
    parts, draws = [], {}
    for group in GROUPS:
        cells, draws[group] = compare(load(group), group)
        parts.append(use_published(cells, group))
    cells = pd.concat(parts, ignore_index=True)
    return cells, summary(cells, draws)


def plot(cells: pd.DataFrame, path: Path) -> None:
    """Task A with the angle-dependent error: degree (top) and accuracy lost (bottom)."""
    looks = {
        "basili": ("⌊log₂ n⌋ (Basili et al.)", AQUA, "-"),
        "pfa": ("⌊log₂(2π/ε)⌋ (PFA-TQFT)", ORANGE, "-"),
        "model": ("our model", INK, "-"),
        "exact": ("exact QFT (d = n)", MUTED, "--"),
    }
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.8), sharex=True, sharey="row", layout="constrained")
    for (top, bottom), n in zip(axes.T, (12, 20)):
        g = cells[(cells["group"] == "A, angle") & (cells["n"] == n)]
        fine = np.geomspace(g["eps2q"].min(), g["eps2q"].max(), 2000)  # steps at the true thresholds
        for policy, (label, color, line) in looks.items():
            c = g[g["policy"] == policy]
            top.plot(fine, [degree(policy, "A", n, e, H2_B) for e in fine], color=color, linewidth=2,
                     linestyle=line, label=label)  # fmt: skip
            bottom.fill_between(c["eps2q"], c["lost_lo"], c["lost_hi"], color=color, alpha=0.15, linewidth=0)
            bottom.plot(c["eps2q"], c["lost"], color=color, linewidth=2, linestyle=line)
        err = [c["d_star"] - c["d_lo"], c["d_hi"] - c["d_star"]]
        top.errorbar(c["eps2q"], c["d_star"], yerr=np.clip(err, 0, None), fmt="o", color=BLUE, markersize=6,
                     markeredgecolor="white", markeredgewidth=0.8, elinewidth=1.2, zorder=3,
                     label="measured d*, 95% CI")  # fmt: skip
        top.set_title(f"n = {n}", fontsize=10, color=INK, loc="left")
        top.set_xscale("log")
        top.set_yticks(range(2, 21, 3))
        top.minorticks_off()
        style(top)
        style(bottom, "Two-qubit error ε₂q")
    axes[0, 0].set_ylabel("Degree d", color=INK)
    axes[1, 0].set_ylabel("Accuracy lost against d* (points)", color=INK)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, ncols=5, fontsize=9, loc="outside lower center")
    fig.suptitle("Following each rule in Task A (H2-like local simulation, b = 0.241)", fontsize=11)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    cells, table = run()
    cells.to_csv(RESULTS / "heuristic_cells.csv", index=False, float_format="%.6g")
    table.to_csv(RESULTS / "heuristic_error.csv", index=False, float_format="%.4f")
    plot(cells, FIGURES / "fig_heuristics.png")
    print(table.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
