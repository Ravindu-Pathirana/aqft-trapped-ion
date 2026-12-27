"""A loss-balance model for the optimal AQFT degree d*, and its tests (tasks 4.1, 4.2).

    python src/dstar_model.py taskA     check on the Task A noise sweep (task 4.1)
    python src/dstar_model.py predict   d* predictions for Tasks B and C (task 4.2)
    python src/dstar_model.py compare   compare those predictions with task_dependence.csv

Model. Raising d by one adds n - d noisy two-qubit gates and removes truncation error
on the same n - d qubits, so n cancels. Truncation loss is quadratic in the omitted angle
2 pi / 2**k, so it falls as 4**-d; noise loss is eps2q per gate (ALPHA = 1: any two-qubit
error spoils the shot). Balancing the two gives

    d* = ceil(1/2 log2(pi**2 / (4 eps2q))),  at most n.

For Tasks B and C the same two ingredients are used without the closed form: predicted
score = exact noiseless score at degree d times (1 - eps2q)**G(d), with G(d) the cp count
of the actual circuit. For Task C (scored by TVD) the noisy part of the output is uniform.
Run "predict" before "compare": the predictions are written down before the comparison.
See notes/dstar_model_preregistration.md.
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
sys.path.insert(0, str(ROOT))  # so "python src/dstar_model.py" finds the src package

from src.tasks import (  # noqa: E402
    task_b_circuit,
    task_b_inputs,
    task_c_circuit,
    task_c_distribution,
    task_c_inputs,
)

ALPHA = 1.0  # every two-qubit error spoils the shot; the fit on Task A gives 0.99-1.02
EPS_BC = (1e-3, 1e-2)  # noise levels of the Task B and C sweeps
N_B, N_C = (4, 6, 8, 10), (4, 6, 8, 10, 12)
N_BOOT, SEED = 500, 1


# --- the model ------------------------------------------------------------------------


def d_model(n: int, eps: float, shift: float = 4.0) -> int:
    """Closed form d* = ceil(1/2 log2(pi^2 / (shift * ALPHA * eps))), between 2 and n.

    shift = 4 for Task A and C; shift = 16 for Task B (two transforms: twice the noise
    cost, half the truncation cost).
    """
    x = 0.5 * np.log2(np.pi**2 / (shift * ALPHA * eps))
    return int(min(max(np.ceil(x), 2), n))


def d_basili(n: int, eps: float) -> int:
    return int(min(max(np.floor(np.log2(n)), 2), n))


def d_pfa(n: int, eps: float) -> int:
    return int(min(max(np.floor(np.log2(2 * np.pi / eps)), 2), n))


RULES = {"model": d_model, "basili": d_basili, "pfa": d_pfa}


def gates(n, d):
    """Two-qubit gates in AQFT_d: (d - 1)(2n - d) / 2."""
    return (d - 1) * (2 * n - d) / 2


def missing_phase(x: int, j: int, d: int) -> float:
    """Phase (radians) on qubit j that AQFT_d leaves out for basis state x."""
    return 2 * np.pi * sum(((x >> (j - k + 1)) & 1) / 2**k for k in range(d + 1, j + 2))


def task_a_success(n: int, d: int, x: int) -> float:
    """Exact noiseless Task A success, prod_j cos^2(delta_j / 2): both states are products."""
    return float(np.prod([np.cos(missing_phase(x, j, d) / 2) ** 2 for j in range(n)]))


def task_b_success(n: int, d: int, a: int, b: int) -> float:
    """Exact noiseless Task B success: phase error m(a + b) - m(b) on each qubit."""
    s = (a + b) % 2**n
    return float(
        np.prod([np.cos((missing_phase(s, j, d) - missing_phase(b, j, d)) / 2) ** 2 for j in range(n)])
    )


# --- test 1: Task A noise sweep (task 4.1) -----------------------------------------------


def taska() -> pd.DataFrame:
    s = pd.read_csv(ROOT / "results/local_sweep_eps.csv",
                    usecols=["n", "d", "input", "eps2q", "spam", "success"])  # fmt: skip
    rng, rows = np.random.default_rng(SEED), []
    for (n, eps, spam), g in s.groupby(["n", "eps2q", "spam"]):
        tab = g.pivot(index="input", columns="d", values="success")
        ds = tab.columns.to_numpy()
        boot = [
            ds[tab.iloc[rng.integers(0, len(tab), len(tab))].mean().to_numpy().argmax()]
            for _ in range(N_BOOT)
        ]
        lo, hi = np.percentile(boot, [2.5, 97.5])
        row = {"n": n, "eps2q": eps, "spam": spam, "d_star": ds[tab.mean().to_numpy().argmax()],
               "d_lo": lo, "d_hi": hi}  # fmt: skip
        row.update({name: rule(n, eps) for name, rule in RULES.items()})
        rows.append(row)
    r = pd.DataFrame(rows)
    r.to_csv(ROOT / "results/dstar_model_taskA.csv", index=False)
    print(summary(r).to_string(index=False))
    plot_taska(r[(r.spam == 0) & (r.n >= 10)], ROOT / "figures/fig_dstar_rule.png")
    return r


def summary(r: pd.DataFrame, by: list[str] | None = None) -> pd.DataFrame:
    out = []
    for key, g in r.groupby(by) if by else [((), r)]:
        for name in RULES:
            out.append({
                **dict(zip(by or [], key if isinstance(key, tuple) else (key,))),
                "rule": name, "cells": len(g),
                "inside_ci": round(((g[name] >= g.d_lo) & (g[name] <= g.d_hi)).mean(), 2),
                "exact": round((g[name] == g.d_star).mean(), 2),
                "mean_abs_err": round((g[name] - g.d_star).abs().mean(), 2),
            })  # fmt: skip
    return pd.DataFrame(out)


def plot_taska(q: pd.DataFrame, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    e = np.logspace(-4.2, -1.8, 200)
    ax.plot(e, 0.5 * np.log2(np.pi**2 / (4 * e)), color="#2a6fdb", lw=2,
            label=r"model: $\frac{1}{2}\log_2(\pi^2/4\varepsilon)$")  # fmt: skip
    ax.plot(e, np.log2(2 * np.pi / e), "--", color="#d9822b", lw=2,
            label=r"PFA: $\log_2(2\pi/\varepsilon)$")  # fmt: skip
    ax.axhspan(np.log2(10), np.log2(20), color="#888", alpha=0.2,
               label=r"Basili: $\log_2 n$ (n = 10-20)")  # fmt: skip
    for k, (n, g) in enumerate(q.groupby("n")):
        x = g.eps2q * (1 + 0.03 * (k - 2))
        ax.errorbar(x, g.d_star, yerr=[g.d_star - g.d_lo, g.d_hi - g.d_star], fmt="o",
                    color="k", ms=4, capsize=2, label="measured d* (n = 10-20)" if k == 0 else None)  # fmt: skip
    ax.set_xscale("log")
    ax.set_ylim(2, 16)
    ax.set_xlabel(r"two-qubit error $\varepsilon_{2q}$")
    ax.set_ylabel("best degree d*")
    ax.set_title("Task A, H2-like noise: d* does not depend on n", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


# --- test 2: Tasks B and C (task 4.2) ----------------------------------------------------


def predict(k: int = 5) -> pd.DataFrame:
    """Predicted d* for Tasks B and C, from circuits alone. Reads no measured results."""
    rows = []
    for n in N_B:
        pairs = task_b_inputs(n, k)
        for d in range(2, n + 1):
            g = task_b_circuit(n, d, 0, 0).count_ops().get("cp", 0)
            s0 = np.mean([task_b_success(n, d, a, b) for a, b in pairs])
            rows += [{"task": "B", "n": n, "eps2q": e, "d": d,
                      "score": s0 * (1 - ALPHA * e) ** g} for e in EPS_BC]  # fmt: skip
    for n in N_C:
        phis = task_c_inputs(n, k)
        ideal = [task_c_distribution(n, None, p) for p in phis]
        for d in range(2, n + 1):
            g = task_c_circuit(n, d, 0.3).count_ops().get("cp", 0)
            pd_ = [task_c_distribution(n, d, p) for p in phis]
            for e in EPS_BC:
                w = (1 - ALPHA * e) ** g
                tvd = np.mean([0.5 * sum(abs(w * p[y] + (1 - w) / 2**n - q[y]) for y in q)
                               for p, q in zip(pd_, ideal)])  # fmt: skip
                rows.append({"task": "C", "n": n, "eps2q": e, "d": d, "score": -tvd})
    p = pd.DataFrame(rows)
    best = p.loc[p.groupby(["task", "n", "eps2q"]).score.idxmax(), ["task", "n", "eps2q", "d"]]
    best = best.rename(columns={"d": "d_model"}).reset_index(drop=True)
    best["d_closed"] = [d_model(n, e, 16 if t == "B" else 4)
                        for t, n, e in zip(best.task, best.n, best.eps2q)]  # fmt: skip
    best.to_csv(ROOT / "results/dstar_model_predictions_BC.csv", index=False)
    print(best.to_string(index=False))
    return best


def compare() -> pd.DataFrame:
    pred = pd.read_csv(ROOT / "results/dstar_model_predictions_BC.csv")
    meas = pd.read_csv(ROOT / "results/task_dependence.csv").query("task in ['B', 'C']")
    r = meas.merge(pred, on=["task", "n", "eps2q"], how="inner")
    r["model"], r["closed"] = r.d_model, r.d_closed
    r["basili"] = [d_basili(n, e) for n, e in zip(r.n, r.eps2q)]
    r["pfa"] = [d_pfa(n, e) for n, e in zip(r.n, r.eps2q)]
    r.to_csv(ROOT / "results/dstar_model_test_BC.csv", index=False)
    s = summary(r, ["task"])
    closed = r[r.task == "B"]
    print(s.to_string(index=False))
    print("Task B closed form inside CI:",
          round(((closed.closed >= closed.d_lo) & (closed.closed <= closed.d_hi)).mean(), 2))
    plot_bc(r, ROOT / "figures/fig_dstar_model_BC.png")
    return r


def plot_bc(r: pd.DataFrame, path: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4), sharey=True)
    colors = {"B": "#f47230", "C": "#00b894"}
    for ax, eps in zip(axes, EPS_BC):
        s = r[np.isclose(r.eps2q, eps)]
        for k, t in enumerate("BC"):
            g = s[s.task == t].sort_values("n")
            x = g.n + (k - 0.5) * 0.35
            ax.errorbar(x, g.d_star, yerr=[g.d_star - g.d_lo, g.d_hi - g.d_star], fmt="o",
                        color=colors[t], capsize=3, label=f"Task {t}: measured d* (95% CI)")  # fmt: skip
            ax.plot(x, g.model, "x", color="k", ms=9, mew=2,
                    label="model prediction" if t == "B" else None)  # fmt: skip
        ax.set_title(f"two-qubit error {eps:g}", loc="left", fontsize=10)
        ax.set_xlabel("register size n")
        ax.set_xticks(N_C)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("optimal degree d*")
    axes[1].legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle("Out-of-sample test: model fixed on Task A, predicting Tasks B and C", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main(argv: list[str] | None = None) -> None:
    cmd = (argv if argv is not None else sys.argv[1:]) or ["taskA"]
    {"taskA": taska, "predict": predict, "compare": compare}[cmd[0]]()


if __name__ == "__main__":
    main()