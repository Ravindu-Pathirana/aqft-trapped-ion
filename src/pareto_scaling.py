"""Cost-fidelity Pareto frontier and scaling laws (task 5.5).

    python src/pareto_scaling.py

Pareto frontier. For each n, every degree d is a point: cost = native H2 two-qubit gates
(n_zz_h2 from results/cost_table.csv), accuracy = mean Task A success over the inputs of
results/local_taskA.csv (H2-like, uniform eps2q = 1e-3), with a bootstrap 95% interval over
inputs. A degree is on the frontier if no other degree has at most its cost and a higher
success. "d_1pct" is the cheapest degree within 0.01 of the best success. The dashed curve
is the model with H2's angle-dependent error (b = 0.241) at the same eps2q, computed from
the exact noiseless success times prod_k (1 - eps_k)^(n - k + 1); it is a model, not data.

Scaling. Fits the H2 two-qubit gate count of the exact QFT as a n^2 + b n + c and of AQFT_d
at fixed d as a n + b (cost table, n = 8 to 28), and the two-qubit depth as a n + b.

Writes results/pareto_table.csv, results/scaling_fits.csv, figures/fig_pareto.png and
figures/fig_scaling.png.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
N_PANELS = (8, 12, 16, 20)
EPS, B_H2 = 1e-3, 0.241
N_BOOT, SEED = 1000, 2026


# --- helpers --------------------------------------------------------------------------


def pareto(cost: np.ndarray, acc: np.ndarray) -> np.ndarray:
    """True where no other point has cost <= this cost and accuracy > this accuracy."""
    on = np.ones(len(cost), dtype=bool)
    for i in range(len(cost)):
        on[i] = not np.any((cost <= cost[i]) & (acc > acc[i]))
    return on


def missing_phase(x: int, j: int, d: int) -> float:
    return 2 * np.pi * sum(((x >> (j - k + 1)) & 1) / 2**k for k in range(d + 1, j + 2))


def noiseless_success(n: int, d: int, x: int) -> float:
    return float(np.prod([np.cos(missing_phase(x, j, d) / 2) ** 2 for j in range(n)]))


def angle_model(n: int, d: int, inputs, eps: float = EPS, b: float = B_H2) -> float:
    """Model success with gate error eps_k = eps (b + 2 (1 - b) 2^-k) on each R_k."""
    s0 = np.mean([noiseless_success(n, d, int(x)) for x in inputs])
    w = np.prod([(1 - eps * (b + 2 * (1 - b) * 2.0**-k)) ** (n - k + 1) for k in range(2, d + 1)])
    return float(s0 * w)


# --- Pareto ---------------------------------------------------------------------------


def pareto_table() -> pd.DataFrame:
    cost = pd.read_csv(ROOT / "results/cost_table.csv")
    a = pd.read_csv(ROOT / "results/local_taskA.csv").query("noise_tag == 'h2like'")
    rng, rows = np.random.default_rng(SEED), []
    for n, g in a.groupby("n"):
        tab = g.pivot_table(index="input", columns="d", values="success").sort_index(axis=1)
        ds = tab.columns.to_numpy()
        boot = np.array([tab.iloc[rng.integers(0, len(tab), len(tab))].mean().to_numpy()
                         for _ in range(N_BOOT)])  # fmt: skip
        lo, hi = np.percentile(boot, [2.5, 97.5], axis=0)
        zz = cost.set_index(["n", "d"]).loc[[(n, d) for d in ds], "n_zz_h2"].to_numpy()
        mean = tab.mean().to_numpy()
        on = pareto(zz, mean)
        for d, c, m, l, h, p in zip(ds, zz, mean, lo, hi, on):
            rows.append({"n": n, "d": d, "zz_gates": c, "success": m, "ci_lo": l, "ci_hi": h,
                         "pareto": bool(p),
                         "angle_model": angle_model(n, int(d), tab.index)})  # fmt: skip
    t = pd.DataFrame(rows)
    t.to_csv(ROOT / "results/pareto_table.csv", index=False, float_format="%.5g")
    return t


def pareto_summary(t: pd.DataFrame) -> pd.DataFrame:
    out = []
    for n, g in t.groupby("n"):
        best = g.loc[g.success.idxmax()]
        exact = g[g.d == n].iloc[0]
        cheap = g[g.success >= best.success - 0.01].sort_values("zz_gates").iloc[0]
        out.append({"n": n, "d_star": int(best.d), "success_dstar": best.success,
                    "success_exact": exact.success, "gates_dstar": int(best.zz_gates),
                    "gates_exact": int(exact.zz_gates),
                    "gate_saving": 1 - best.zz_gates / exact.zz_gates,
                    "d_1pct": int(cheap.d), "gates_1pct": int(cheap.zz_gates),
                    "d_star_angle_model": int(g.loc[g.angle_model.idxmax()].d)})  # fmt: skip
    return pd.DataFrame(out)


def plot_pareto(t: pd.DataFrame, path: Path) -> None:
    fig, axes = plt.subplots(1, len(N_PANELS), figsize=(12, 3.6), sharey=False)
    for ax, n in zip(axes, N_PANELS):
        g = t[t.n == n].sort_values("zz_gates")
        ax.plot(g.zz_gates, g.angle_model, "--", color="#2a6fdb", lw=1.4,
                label="model, H2 angle error (b = 0.24)")  # fmt: skip
        ax.errorbar(g.zz_gates, g.success, yerr=[g.success - g.ci_lo, g.ci_hi - g.success],
                    fmt="o", color="#bbb", ms=4, capsize=2, zorder=2, label="measured, d off frontier")  # fmt: skip
        p = g[g.pareto]
        ax.plot(p.zz_gates, p.success, "-o", color="#c8371e", ms=5, zorder=3,
                label="measured, Pareto frontier")  # fmt: skip
        best = g.loc[g.success.idxmax()]
        ax.annotate(f"d* = {int(best.d)}", (best.zz_gates, best.success), textcoords="offset points",
                    xytext=(4, 6), fontsize=8)  # fmt: skip
        ex = g[g.d == n].iloc[0]
        ax.annotate("exact", (ex.zz_gates, ex.success), textcoords="offset points",
                    xytext=(-10, -14), fontsize=8)  # fmt: skip
        ax.set_title(f"n = {n}", fontsize=10, loc="left")
        ax.set_xlabel("H2 two-qubit gates")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Task A success")
    axes[0].legend(frameon=False, fontsize=7, loc="lower right")
    fig.suptitle("Cost against accuracy, H2-like noise, two-qubit error 1e-3", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


# --- scaling --------------------------------------------------------------------------


def scaling_fits() -> pd.DataFrame:
    """Gate counts: exact QFT fitted as a n^2 + b n + c (n = 8 to 18), AQFT_d as a n + b (8 to 28).

    Above n = 18 the H2 compiler adds gates to the exact QFT (196 against 190 at n = 20, 485
    against 378 at n = 28), so the exact fit stops at 18. A likely cause, not checked, is the
    minimum native RZZ angle of 1e-4 in the H-series documentation.

    The two-qubit depth is fitted as a n + b for n <= 16, where the compiler schedules the
    exact QFT and AQFT_d alike; above that its exact-QFT depth departs (see the figure).
    """
    c = pd.read_csv(ROOT / "results/cost_table.csv").query("n >= 8")
    rows = []
    series = {"exact": c[c.d == c.n]}
    series.update({f"AQFT_{d}": c[c.d == d] for d in (4, 6)})
    for name, g in series.items():
        deg = 2 if name == "exact" else 1
        fitted = g[g.n <= 18] if name == "exact" else g  # exact departs above 18 (see docstring)
        coef = np.polyfit(fitted.n, fitted.n_zz_h2, deg)
        rows.append({"series": name, "quantity": "n_zz_h2", "form": "a n^2 + b n + c" if deg == 2 else "a n + b",
                     "a": coef[0], "b": coef[1], "c": coef[2] if deg == 2 else np.nan,
                     "n_min": int(fitted.n.min()), "n_max": int(fitted.n.max())})  # fmt: skip
        h = g[g.n <= 16]
        coef = np.polyfit(h.n, h.depth_2q_h2, 1)
        rows.append({"series": name, "quantity": "depth_2q_h2", "form": "a n + b", "a": coef[0],
                     "b": coef[1], "c": np.nan, "n_min": int(h.n.min()), "n_max": int(h.n.max())})  # fmt: skip
    f = pd.DataFrame(rows)
    f.to_csv(ROOT / "results/scaling_fits.csv", index=False, float_format="%.4g")
    return f


def plot_scaling(path: Path) -> None:
    c = pd.read_csv(ROOT / "results/cost_table.csv")
    f = scaling_fits().set_index(["series", "quantity"])
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 3.8))
    styles = {"exact": ("k", "-"), "AQFT_6": ("#c8371e", "-"), "AQFT_4": ("#2a6fdb", "--")}
    for key, (col, ls) in styles.items():
        g = c[c.d == c.n] if key == "exact" else c[c.d == int(key[-1])]
        name = "exact QFT" if key == "exact" else f"AQFT$_{key[-1]}$"
        r = f.loc[(key, "n_zz_h2")]
        lab = f"{name}: {r.a:.2f} n$^2$ (n ≤ 18)" if key == "exact" else f"{name}: {r.a:.2f} n"
        ax.plot(g.n, g.n_zz_h2, ls, color=col, marker="o", ms=3, label=lab)
        r = f.loc[(key, "depth_2q_h2")]
        bx.plot(g.n, g.depth_2q_h2, ls, color=col, marker="o", ms=3, label=f"{name}: {r.a:.2f} n (n ≤ 16)")
    lo = c[(c.d == c.n)]
    ax.plot(lo.n, lo.n_cp_logical, ":", color="#888", lw=1.2, label="exact, logical n(n-1)/2")
    ax.set_title("Gates: exact grows as n², AQFT as n", fontsize=10, loc="left")
    bx.set_title("Depth after H2 compilation", fontsize=10, loc="left")
    for a_, t in ((ax, "two-qubit gates"), (bx, "two-qubit depth")):
        a_.set_xlabel("register size n")
        a_.set_ylabel(f"H2 {t}")
        a_.legend(frameon=False, fontsize=8)
        a_.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main() -> None:
    t = pareto_table()
    s = pareto_summary(t)
    pd.set_option("display.width", 160)
    print(s.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(scaling_fits().to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    plot_pareto(t, ROOT / "figures/fig_pareto.png")
    plot_scaling(ROOT / "figures/fig_scaling.png")


if __name__ == "__main__":
    main()