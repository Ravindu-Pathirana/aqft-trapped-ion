"""A loss-balance model for the optimal AQFT degree d*, and its tests (tasks 4.1, 4.2).

    python src/dstar_model.py taskA     check on the Task A noise sweep (task 4.1)
    python src/dstar_model.py predict   d* predictions for Tasks B and C (task 4.2)
    python src/dstar_model.py compare   compare those predictions with task_dependence.csv
    python src/dstar_model.py jumps     table of the angle-dependent model's jumps (task 4.3)

Output goes to results/ and figures/, replacing earlier versions. Use --out-dir to write
everything somewhere else. The rules are in src/dstar_rules.py.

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

import argparse
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python src/dstar_model.py" finds the src package

from src.dstar_rules import (  # noqa: E402, F401
    ALPHA,
    d_basili,
    d_model,
    d_model_angle,
    d_model_B,
    d_pfa,
    eps_jump,
    gate_eps,
)
from src.tasks import (  # noqa: E402
    task_b_circuit,
    task_b_inputs,
    task_c_circuit,
    task_c_distribution,
    task_c_inputs,
)

EPS_BC = (1e-3, 1e-2)  # noise levels of the Task B and C sweeps
N_B, N_C = (4, 6, 8, 10), (4, 6, 8, 10, 12)
N_BOOT, SEED = 500, 1
RESULTS, FIGURES = ROOT / "results", ROOT / "figures"


# --- the model ------------------------------------------------------------------------


RULES = {"model": d_model, "basili": d_basili, "pfa": d_pfa}


def gates(n, d):
    """Two-qubit gates in AQFT_d: (d - 1)(2n - d) / 2."""
    return (d - 1) * (2 * n - d) / 2


def no_error_probability(qc, eps: float, b: float) -> float:
    """Chance that no cp gate of the circuit fails, with the angle-dependent gate error."""
    angles = [float(i.operation.params[0]) for i in qc.data if i.operation.name == "cp"]
    return float(np.prod([1 - ALPHA * gate_eps(phi, eps, b) for phi in angles]))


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


def taska(results: Path = RESULTS, figures: Path = FIGURES) -> pd.DataFrame:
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
    r.to_csv(results / "dstar_model_taskA.csv", index=False)
    print(summary(r).to_string(index=False))
    plot_taska(r[(r.spam == 0) & (r.n >= 10)], figures / "fig_dstar_rule.png")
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
    ax.set_title("Task A, H2-like noise: d* depends only weakly on n", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


# --- test 2: Tasks B and C (task 4.2) ----------------------------------------------------


def predictions(n_b=N_B, n_c=N_C, k: int = 5) -> pd.DataFrame:
    """Predicted d* for Tasks B and C, from circuits alone. Reads no measured results."""
    rows = []
    for n in n_b:
        pairs = task_b_inputs(n, k)
        for d in range(2, n + 1):
            g = task_b_circuit(n, d, 0, 0).count_ops().get("cp", 0)
            s0 = np.mean([task_b_success(n, d, a, b) for a, b in pairs])
            rows += [{"task": "B", "n": n, "eps2q": e, "d": d,
                      "score": s0 * (1 - ALPHA * e) ** g} for e in EPS_BC]  # fmt: skip
    for n in n_c:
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
    best["d_closed"] = [(d_model_B if t == "B" else d_model)(n, e)
                        for t, n, e in zip(best.task, best.n, best.eps2q)]  # fmt: skip
    return best


def predict(results: Path = RESULTS, figures: Path = FIGURES) -> pd.DataFrame:
    best = predictions()
    best.to_csv(results / "dstar_model_predictions_BC.csv", index=False)
    print(best.to_string(index=False))
    return best


def compare(results: Path = RESULTS, figures: Path = FIGURES) -> pd.DataFrame:
    pred = pd.read_csv(ROOT / "results/dstar_model_predictions_BC.csv")
    meas = pd.read_csv(ROOT / "results/task_dependence.csv").query("task in ['B', 'C']")
    r = meas.merge(pred, on=["task", "n", "eps2q"], how="inner")
    r["model"], r["closed"] = r.d_model, r.d_closed
    r["basili"] = [d_basili(n, e) for n, e in zip(r.n, r.eps2q)]
    r["pfa"] = [d_pfa(n, e) for n, e in zip(r.n, r.eps2q)]
    r.to_csv(results / "dstar_model_test_BC.csv", index=False)
    s = summary(r, ["task"])
    closed = r[r.task == "B"]
    print(s.to_string(index=False))
    print("Task B closed form inside CI:",
          round(((closed.closed >= closed.d_lo) & (closed.closed <= closed.d_hi)).mean(), 2))
    plot_bc(r, figures / "fig_dstar_check_BC.png")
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
    fig.suptitle("Out-of-sample consistency check: model fixed on Task A, applied to Tasks B and C", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


# --- angle-dependent gate error (task 4.3) ------------------------------------------------


def jumps(results: Path = RESULTS, figures: Path = FIGURES) -> pd.DataFrame:
    """Error at which d* switches from d + 1 to d, for several offsets b."""
    table = pd.DataFrame([
        {"b": b, "d": d, "eps_jump_A_C": eps_jump(d, b), "eps_jump_B": eps_jump(d, b, c=16)}
        for b in (1, 0.241, 0.05, 0) for d in range(4, 9)
    ])  # fmt: skip
    table.to_csv(results / "eps_jump_table.csv", index=False, float_format="%.6g")
    print(table.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    return table


def main(argv: list[str] | None = None) -> None:
    commands = {"taskA": taska, "predict": predict, "compare": compare, "jumps": jumps}
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=commands, nargs="?", default="taskA")
    ap.add_argument("--out-dir", type=Path, help="write here instead of results/ and figures/")
    args = ap.parse_args(argv)
    if args.out_dir:
        args.out_dir.mkdir(parents=True, exist_ok=True)
        commands[args.what](args.out_dir, args.out_dir)
    else:
        commands[args.what]()


if __name__ == "__main__":
    main()
