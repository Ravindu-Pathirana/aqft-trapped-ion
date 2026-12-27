"""Slope test of the d* model on the Task A noise sweep (task 4.3).

    python src/dstar_slope.py

The model says d* = ceil(1/2 log2(pi^2 / (4 eps2q))): d* grows by 1/2 per doubling of
1/eps2q and does not depend on n. PFA (d = log2(2 pi / eps)) predicts a slope of 1 in
log2(1/eps); Basili (d = log2 n) predicts a slope of 1 in log2 n.

An integer d* is a step function, so this test uses a continuous d*: the vertex of the
parabola through the best degree and its two neighbours on the mean success curve. Cells
whose best degree sits at an edge (d = 2 or d = n) have no vertex and are left out. The fit

    d*_cont = a + b log2(1/eps2q) + c log2(n)

is run on the measured curves and on the model's own curves, and bootstrapped over the
inputs of each cell. The closed form drops a weak n dependence (c = 0); the model's own
curves keep it (c about 0.2 here), so measured c is compared with those curves. Writes results/dstar_slope.csv, results/dstar_slope_cells.csv and
figures/fig_dstar_slope.png.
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
sys.path.insert(0, str(ROOT))

from src.dstar_model import ALPHA, gates, task_a_success  # noqa: E402

N_BOOT, SEED = 1000, 2026
TERMS = ("a", "b", "c")  # intercept, slope in log2(1/eps), slope in log2(n)


def vertex(d: np.ndarray, f: np.ndarray) -> float:
    """Continuous argmax: vertex of the parabola through the best point and its neighbours.

    Returns nan when the best degree is the first or last one on the grid.
    """
    i = int(np.argmax(f))
    if i == 0 or i == len(f) - 1:
        return np.nan
    y0, y1, y2 = f[i - 1], f[i], f[i + 1]
    den = y0 - 2 * y1 + y2
    if den >= 0:  # flat or not a maximum
        return float(d[i])
    return float(d[i] + 0.5 * (y0 - y2) / den)  # unit spacing in d


def fit(cells: pd.DataFrame, col: str) -> np.ndarray:
    ok = cells[col].notna()
    x = np.column_stack([np.ones(ok.sum()), np.log2(1 / cells.eps2q[ok]), np.log2(cells.n[ok])])
    coef, *_ = np.linalg.lstsq(x, cells[col][ok].to_numpy(), rcond=None)
    return coef


def load() -> tuple[pd.DataFrame, dict]:
    s = pd.read_csv(ROOT / "results/local_sweep_eps.csv",
                    usecols=["n", "d", "input", "eps2q", "spam", "success"])  # fmt: skip
    tables = {}
    for key, g in s.groupby(["n", "eps2q", "spam"]):
        tables[key] = g.pivot(index="input", columns="d", values="success").sort_index(axis=1)
    return s, tables


def model_curve(n: int, eps: float, ds: np.ndarray, inputs: np.ndarray) -> np.ndarray:
    s0 = np.array([np.mean([task_a_success(n, int(d), int(x)) for x in inputs]) for d in ds])
    return s0 * (1 - ALPHA * eps) ** gates(n, ds)


def run() -> pd.DataFrame:
    _, tables = load()
    rng = np.random.default_rng(SEED)
    rows = []
    for (n, eps, spam), tab in tables.items():
        ds = tab.columns.to_numpy()
        rows.append({"n": n, "eps2q": eps, "spam": spam,
                     "d_meas": vertex(ds, tab.mean().to_numpy()),
                     "d_model": vertex(ds, model_curve(n, eps, ds, tab.index.to_numpy()))})  # fmt: skip
    cells = pd.DataFrame(rows)
    cells.to_csv(ROOT / "results/dstar_slope_cells.csv", index=False)

    keys = list(tables)
    boot = []
    for _ in range(N_BOOT):
        dm = []
        for key in keys:
            tab = tables[key]
            pick = tab.iloc[rng.integers(0, len(tab), len(tab))]
            dm.append(vertex(tab.columns.to_numpy(), pick.mean().to_numpy()))
        b = cells.copy()
        b["d_meas"] = dm
        boot.append(fit(b, "d_meas"))
    boot = np.array(boot)

    est, mod = fit(cells, "d_meas"), fit(cells, "d_model")
    lo, hi = np.nanpercentile(boot, [2.5, 97.5], axis=0)
    out = pd.DataFrame({"term": TERMS, "measured": est, "ci_lo": lo, "ci_hi": hi,
                        "model_curves": mod, "model_rule": [np.nan, 0.5, 0.0],
                        "pfa_rule": [np.nan, 1.0, 0.0], "basili_rule": [np.nan, 0.0, 1.0]})  # fmt: skip
    out.to_csv(ROOT / "results/dstar_slope.csv", index=False)
    pd.set_option("display.width", 120)
    print(out.round(3).to_string(index=False))
    both = cells.dropna(subset=["d_meas", "d_model"])
    gap = (both.d_meas - both.d_model).abs()
    print(f"cells used: {cells.d_meas.notna().sum()} of {len(cells)}")
    print(f"cell by cell, measured vs model curves: mean |gap| {gap.mean():.3f}, max {gap.max():.3f}")
    print("b = 1/2 inside CI:", bool(lo[1] <= 0.5 <= hi[1]),
          "| b = 1 (PFA) inside CI:", bool(lo[1] <= 1 <= hi[1]),
          "| c from model curves inside CI:", bool(lo[2] <= mod[2] <= hi[2]),
          "| c = 1 (Basili) inside CI:", bool(lo[2] <= 1 <= hi[2]))  # fmt: skip
    plot(cells, est, ROOT / "figures/fig_dstar_slope.png")
    return out


def plot(cells: pd.DataFrame, est: np.ndarray, path: Path) -> None:
    c = cells[cells.d_meas.notna() & (cells.spam == 0)]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    x = np.log2(1 / c.eps2q)
    sc = ax.scatter(x, c.d_meas, c=np.log2(c.n), cmap="viridis", s=28, zorder=3)
    xx = np.linspace(x.min() - 0.3, x.max() + 0.3, 50)
    mid = est[0] + est[2] * np.log2(12)
    ax.plot(xx, mid + est[1] * xx, color="k", lw=1.5, label=f"fit, slope {est[1]:.2f}")
    m = c.dropna(subset=["d_model"]).groupby("eps2q").d_model.mean()
    ax.plot(np.log2(1 / m.index), m.to_numpy(), color="#2a6fdb", lw=2, ls=":", marker="s",
            ms=4, label="model curves (mean over n)")  # fmt: skip
    ax.plot(xx, np.log2(2 * np.pi) + xx, color="#d9822b", lw=2, ls="--", label="PFA, slope 1")
    ax.set_xlabel(r"$\log_2(1/\varepsilon_{2q})$")
    ax.set_ylabel("continuous d* (parabola vertex)")
    ax.set_ylim(2, 16)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.colorbar(sc, ax=ax, label=r"$\log_2 n$")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Task A: d* rises by 1/2 per doubling of 1/eps, not by 1", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    run()