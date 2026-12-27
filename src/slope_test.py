"""Slope test of the d* model on the Task A noise sweep (task 4.3). No new simulation.

    python src/slope_test.py

Per (n, eps2q, spam) cell, the continuous d* is the vertex of the parabola through the best
degree and its two neighbours on the mean success curve. Cells with n < 8, or with the best
degree at d = 2 or d = n, are left out. The fit is

    d_cont = a + b log2(1/eps2q) + c log2(n)

    model   b = 0.5, c = 0        PFA   b = 1        Basili   c = 1

All cells of one n share the same 20 inputs, so the bootstrap draws one resample of inputs
per n and uses it in every cell of that n. The same fit on the model's own curves (not the
closed form) is reported too, since it shows the n dependence that the closed form drops.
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
sys.path.insert(0, str(ROOT))  # so "python src/slope_test.py" finds the src package

from src.analysis import BLUE, INK, MUTED, ORANGE, RAMP, interval, style  # noqa: E402
from src.dstar_model import gates, task_a_success  # noqa: E402
from src.dstar_rules import ALPHA  # noqa: E402

N_BOOT, SEED, N_MIN = 1000, 2026, 8
REFERENCES = {"b": {"model": 0.5, "PFA": 1.0}, "c": {"model": 0.0, "Basili": 1.0}}


def vertex(degrees: np.ndarray, curves: np.ndarray) -> np.ndarray:
    """Continuous argmax along the last axis; nan where the best degree is at an edge."""
    i = curves.argmax(axis=-1)
    edge = (i == 0) | (i == len(degrees) - 1)
    j = np.where(edge, 1, i)
    y0, y1, y2 = (np.take_along_axis(curves, (j + s)[..., None], -1)[..., 0] for s in (-1, 0, 1))
    bend = y0 - 2 * y1 + y2
    shift = 0.5 * (y0 - y2) / np.where(bend < 0, bend, -np.inf)  # flat top: no shift
    return np.where(edge, np.nan, degrees[j] + shift)


def fit(n: np.ndarray, eps: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Least-squares (a, b, c), leaving out cells without a vertex."""
    ok = np.isfinite(d)
    x = np.column_stack([np.ones(ok.sum()), np.log2(1 / eps[ok]), np.log2(n[ok])])
    return np.linalg.lstsq(x, d[ok], rcond=None)[0]


def slopes(sweep: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(one row per coefficient, one row per cell used)."""
    rng, cells, boots = np.random.default_rng(SEED), [], []
    for n, by_n in sweep[sweep["n"] >= N_MIN].groupby("n"):
        inputs = np.sort(by_n["input"].unique())
        picks = rng.integers(0, len(inputs), size=(N_BOOT, len(inputs)))
        degrees = np.sort(by_n["d"].unique())
        s0 = np.array([np.mean([task_a_success(n, int(d), int(x)) for x in inputs])
                       for d in degrees])  # fmt: skip
        for (eps, spam), g in by_n.groupby(["eps2q", "spam"]):
            table = g.pivot(index="input", columns="d", values="success").to_numpy()
            if table.shape != (len(inputs), len(degrees)) or np.isnan(table).any():
                raise ValueError(f"missing runs for n = {n}, eps2q = {eps}, spam = {spam}")
            d_cont = float(vertex(degrees, table.mean(axis=0)))
            if np.isnan(d_cont):
                continue
            curve = s0 * (1 - ALPHA * eps) ** gates(n, degrees)
            cells.append({"n": n, "eps2q": eps, "spam": spam, "d_cont": d_cont,
                          "d_cont_model": float(vertex(degrees, curve))})  # fmt: skip
            boots.append(vertex(degrees, table[picks].mean(axis=1)))
    cells = pd.DataFrame(cells)
    n, eps = cells["n"].to_numpy(), cells["eps2q"].to_numpy()
    point, curves = fit(n, eps, cells["d_cont"].to_numpy()), fit(n, eps, cells["d_cont_model"].to_numpy())
    draws = np.array([fit(n, eps, d) for d in np.array(boots).T])
    rows = []
    for k, term in enumerate("abc"):
        lo, hi = interval(draws[:, k])
        rows.append({"term": term, "estimate": point[k], "ci_lo": lo, "ci_hi": hi,
                     "model_curves": curves[k], "cells": len(cells)})  # fmt: skip
    return pd.DataFrame(rows), cells


def verdict(table: pd.DataFrame) -> None:
    for term, references in REFERENCES.items():
        r = table.set_index("term").loc[term]
        print(f"{term} = {r.estimate:.3f}  95% CI [{r.ci_lo:.3f}, {r.ci_hi:.3f}]")
        for name, value in {**references, "model's own curves": r.model_curves}.items():
            inside = "inside the CI" if r.ci_lo <= value <= r.ci_hi else "REJECTED, outside the CI"
            print(f"    {name}: {value:.3g} is {inside}")


def plot(table: pd.DataFrame, cells: pd.DataFrame, path: Path) -> None:
    a, b, c = table["estimate"]
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4), layout="constrained")
    e, m = np.log2(1 / cells["eps2q"]), np.log2(cells["n"])
    shades = plt.matplotlib.colors.LinearSegmentedColormap.from_list("ramp", RAMP)
    size = (m - m.min()) / (m.max() - m.min())
    level = (e - e.min()) / (e.max() - e.min())
    x = np.linspace(e.min(), e.max(), 2)
    y = cells["d_cont"] - c * (m - m.mean())
    axes[0].scatter(e, y, c=size, cmap=shades, s=22, zorder=3)
    axes[0].plot(x, a + c * m.mean() + b * x, color=INK, label=f"fit: slope {b:.2f}")
    mid = y.mean()
    axes[0].plot(x, mid + 0.5 * (x - e.mean()), "--", color=BLUE, label="model: slope 0.5")
    axes[0].plot(x, mid + (x - e.mean()), ":", color=ORANGE, label="PFA: slope 1")
    style(axes[0], "log₂(1/ε₂q)   (darker = larger n)", "Continuous d*, adjusted to the mean n")
    x = np.linspace(m.min(), m.max(), 2)
    y = cells["d_cont"] - b * (e - e.mean())
    axes[1].scatter(m, y, c=level, cmap=shades, s=22, zorder=3)
    axes[1].plot(x, a + b * e.mean() + c * x, color=INK, label=f"fit: slope {c:.2f}")
    axes[1].plot(x, 0 * x + y.mean(), "--", color=BLUE, label="model: slope 0")
    axes[1].plot(x, y.mean() + (x - m.mean()), ":", color=MUTED, label="Basili: slope 1")
    style(axes[1], "log₂ n   (darker = smaller ε₂q)", "Continuous d*, adjusted to the mean ε₂q")
    for ax in axes:
        ax.legend(frameon=False, fontsize=9)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    table, cells = slopes(pd.read_csv(ROOT / "results/local_sweep_eps.csv"))
    table.to_csv(ROOT / "results/slope_test.csv", index=False, float_format="%.5f")
    plot(table, cells, ROOT / "figures/fig_slope_test.png")
    print(f"{len(cells)} cells")
    verdict(table)


if __name__ == "__main__":
    main()
