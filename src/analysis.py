"""Task A analysis: optimal degree d* (5.1), crossover eps* (5.3), coherent noise (5.6).

    python src/analysis.py

Reads local_taskA.csv, local_sweep_eps.csv and local_coherent.csv in results/, and writes
dstar_table.csv, crossover_table.csv and coherent_table.csv there, plus four figures.

Scores are normalised fidelities averaged over inputs. Confidence intervals are 95%
percentile bootstraps that resample both the inputs and the shots.

    d*     the degree with the highest score
    gain   best score among the truncated degrees (d < n), minus the exact QFT's.
           Negative means the exact QFT is best.
    eps*   the two-qubit error where the gain crosses zero, interpolated in log(eps)

These are H2-like local simulations. No emulator or hardware was used.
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
sys.path.insert(0, str(ROOT))  # so "python src/analysis.py" finds the src package

from src.dstar_rules import d_basili, d_pfa  # noqa: E402

N_BOOT, SEED = 1000, 2026
H2_EPS, PFA_EPS = 1e-3, 4e-3  # H2-like two-qubit error used in our sweeps; threshold reported by PFA-TQFT

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
RAMP = ["#84b9f3", "#519ced", "#2370cd", "#0e3d7e"]  # light to dark = small to large n
INK, MUTED = "#191919", "#666666"


def bootstrap_scores(df: pd.DataFrame, n: int, rng: np.random.Generator):
    """Scores for one n and one noise level: (degrees, mean[d], bootstrap[B, d])."""
    table = df.pivot(index="input", columns="d", values="success")
    if table.isna().any().any():
        raise ValueError(f"missing runs for n = {n}")
    p, shots, u = table.to_numpy(), int(df["shots"].iloc[0]), 2.0**-n
    picks = rng.integers(0, len(p), size=(N_BOOT, len(p)))
    boot = rng.binomial(shots, p[picks]).mean(axis=1) / shots
    return table.columns.to_numpy(), (p.mean(axis=0) - u) / (1 - u), (boot - u) / (1 - u)


def gain(scores: np.ndarray) -> np.ndarray:
    """Best truncated score minus the exact one (the last column)."""
    return scores[..., :-1].max(axis=-1) - scores[..., -1]


def interval(values: np.ndarray) -> tuple[float, float]:
    lo, hi = np.quantile(values, [0.025, 0.975])
    return float(lo), float(hi)


def dstar_table(df: pd.DataFrame, source: str) -> pd.DataFrame:
    """One row per n. df holds a single platform and noise level."""
    rng, rows = np.random.default_rng(SEED), []
    for n, group in df.groupby("n"):
        degrees, mean, boot = bootstrap_scores(group, n, rng)
        d_lo, d_hi = interval(degrees[boot.argmax(axis=1)])
        g_lo, g_hi = interval(gain(boot))
        rows.append({
            "source": source, "n": n, "d_star": degrees[mean.argmax()],
            "d_lo": d_lo, "d_hi": d_hi, "F_d_star": mean.max(), "F_exact": mean[-1],
            "gain": gain(mean), "gain_lo": g_lo, "gain_hi": g_hi,
        })  # fmt: skip
    return pd.DataFrame(rows)


def crossing(eps: np.ndarray, gains: np.ndarray) -> float:
    """First eps where the gain turns positive: 0 if it already is at the smallest
    eps, infinity if it never does."""
    if gains[0] > 0:
        return 0.0
    above = np.flatnonzero(gains > 0)
    if above.size == 0:
        return np.inf
    i = above[0]
    t = -gains[i - 1] / (gains[i] - gains[i - 1])
    return float(np.exp(np.log(eps[i - 1]) + t * np.log(eps[i] / eps[i - 1])))


def crossover_table(sweep: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(eps* per n and SPAM, gain per n, SPAM and eps)."""
    rng, rows, gains = np.random.default_rng(SEED), [], []
    for (n, spam), group in sweep.groupby(["n", "spam"]):
        eps = np.sort(group["eps2q"].unique())
        point, boots = [], []
        seed = int(rng.integers(2**32))
        for e in eps:
            # The same seed picks the same inputs at every eps, as in the experiment.
            _, mean, boot = bootstrap_scores(
                group[group["eps2q"] == e], n, np.random.default_rng(seed)
            )
            point.append(gain(mean))
            boots.append(gain(boot))
            lo, hi = interval(boots[-1])
            gains.append({"n": n, "spam": spam, "eps2q": e, "gain": point[-1],
                          "gain_lo": lo, "gain_hi": hi})  # fmt: skip
        stars = np.array([crossing(eps, b) for b in np.array(boots).T])
        # 'nearest' avoids averaging with the 0 and infinity used for off-grid values
        lo, hi = np.quantile(stars, [0.025, 0.975], method="nearest")
        rows.append({
            "n": n, "spam": spam, "eps_star": crossing(eps, np.array(point)),
            "eps_lo": lo, "eps_hi": hi,
            "H2": "above" if hi < H2_EPS else "below" if lo > H2_EPS else "unclear",
        })  # fmt: skip
    return pd.DataFrame(rows), pd.DataFrame(gains)


def off_grid(value: float, eps: np.ndarray) -> str:
    if value == 0:
        return f"<{eps.min():g}"
    return f">{eps.max():g}" if np.isinf(value) else f"{value:.2e}"


def style(ax, xlabel: str = "", ylabel: str = "") -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#cccccc")
    ax.grid(axis="y", color="#e8e8e8", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors=MUTED, length=0)
    ax.set_xlabel(xlabel, color=INK)
    ax.set_ylabel(ylabel, color=INK)


def plot_curves(curves: pd.DataFrame, table: pd.DataFrame, path: Path) -> None:
    fig, axes = plt.subplots(3, 3, figsize=(9, 7.5), sharey=True, layout="constrained")
    for ax, (n, c) in zip(axes.flat, curves.groupby("n")):
        row = table[table["n"] == n].iloc[0]
        ax.axhline(row["F_exact"], color=MUTED, linewidth=1, linestyle="--")
        ax.plot(c["d"], c["F_norm"], color=BLUE, linewidth=2)
        ax.plot(row["d_star"], row["F_d_star"], "o", color=ORANGE, markersize=9,
                markeredgecolor="white", markeredgewidth=1.5)  # fmt: skip
        ax.text(0.96, 0.08, f"d* = {row['d_star']:.0f}", transform=ax.transAxes, ha="right",
                color=INK)  # fmt: skip
        ax.set_title(f"n = {n}", fontsize=10, color=INK, loc="left")
        ax.set_xlim(1.5, 20.5)
        ax.set_xticks([2, 6, 10, 14, 18])
        ax.set_ylim(0, 1.05)
        style(ax)
    fig.supxlabel("Approximation degree d (the last point is the exact QFT)", fontsize=10)
    fig.supylabel("Normalised fidelity", fontsize=10)
    fig.suptitle("Task A under H2-like noise. Dashed line: exact QFT. Orange dot: optimal degree d*", fontsize=11)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_dstar(table: pd.DataFrame, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 4.6), layout="constrained")
    n = table["n"].to_numpy()
    pfa = np.array([d_pfa(v, H2_EPS) for v in n])
    ax.plot(n, pfa, color=ORANGE, linewidth=2)
    ax.plot(n, [d_basili(v) for v in n], color=AQUA, linewidth=2)
    bars = [table["d_star"] - table["d_lo"], table["d_hi"] - table["d_star"]]
    ax.errorbar(n, table["d_star"], yerr=np.clip(bars, 0, None), color=BLUE, linewidth=2,
                marker="o", markersize=8, elinewidth=1.5, capsize=3)  # fmt: skip
    ends = [
        (pfa[-1], "⌊log₂(2π/ε)⌋ (PFA-TQFT)"),
        (np.floor(np.log2(n[-1])), "⌊log₂ n⌋ (Basili et al.)"),
        (table["d_star"].iloc[-1], "measured d*, 95% CI"),
    ]
    for y, label in ends:
        ax.annotate(label, (n[-1], y), xytext=(10, 0), textcoords="offset points",
                    va="center", color=INK, fontsize=9, annotation_clip=False)  # fmt: skip
    ax.set_xticks(n)
    ax.set_yticks(range(2, 15, 2))
    ax.set_ylim(1, 14)
    style(ax, "Register size n (qubits)", "Degree d")
    ax.set_title("Optimal degree at ε₂q = 10⁻³, SPAM = 10⁻³ (local simulation)",
                 fontsize=11, loc="left")  # fmt: skip
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_crossover(gains: pd.DataFrame, stars: pd.DataFrame, path: Path) -> None:
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.6), layout="constrained")
    for n, color in zip((8, 12, 16, 20), RAMP):
        g = gains[(gains["n"] == n) & (gains["spam"] == 1e-3)]
        y = 100 * g["gain"]
        bars = [y - 100 * g["gain_lo"], 100 * g["gain_hi"] - y]
        left.errorbar(g["eps2q"], y, yerr=np.clip(bars, 0, None), color=color, linewidth=2,
                      marker="o", markersize=5, elinewidth=1.2)  # fmt: skip
        left.annotate(f"n = {n}", (g["eps2q"].iloc[-1], y.iloc[-1]), xytext=(8, 0),
                      textcoords="offset points", va="center", fontsize=9, color=INK)  # fmt: skip
    for x, label, side in ((H2_EPS, "H2-like\n(ε = 10⁻³)", "right"), (PFA_EPS, "PFA-TQFT\nthreshold", "right")):
        left.axvline(x, color=MUTED, linewidth=1, linestyle="--")
        left.annotate(label, (x, 0.97), xycoords=("data", "axes fraction"), xytext=(-4, 0),
                      textcoords="offset points", ha=side, va="top", fontsize=9, color=MUTED)  # fmt: skip
    left.axhline(0, color=MUTED, linewidth=1)
    left.set_xscale("log")
    left.set_xlim(8e-5, 1.7e-2)
    style(left, "Two-qubit error ε₂q", "Gain over the exact QFT (points)")
    left.set_title("Gain from the best truncation (SPAM = 10⁻³)", fontsize=11, loc="left")

    floor, top = gains["eps2q"].min(), gains["eps2q"].max()
    names = ["0", "10⁻³", "10⁻²"]
    for i, ((_, s), color) in enumerate(zip(stars.groupby("spam"), (BLUE, ORANGE, AQUA))):
        n = s["n"] + 0.35 * (i - 1)
        y, lo, hi = (s[c].clip(floor, top) for c in ("eps_star", "eps_lo", "eps_hi"))
        inside = (s["eps_star"] > 0) & np.isfinite(s["eps_star"])
        right.vlines(n, lo, hi, color=color, linewidth=1.5)
        right.plot(n[inside], y[inside], "o", color=color, markersize=7, label=f"SPAM {names[i]}")
        low, high = s["eps_star"] == 0, np.isinf(s["eps_star"])
        right.plot(n[low], y[low], "v", color=color, markersize=7)
        right.plot(n[high], y[high], "^", color=color, markersize=7)
    right.axhline(H2_EPS, color=MUTED, linewidth=1, linestyle="--")
    right.annotate("H2-like (ε = 10⁻³)", (1, H2_EPS), xycoords=("axes fraction", "data"), xytext=(0, 3),
                   textcoords="offset points", ha="right", fontsize=9, color=MUTED)  # fmt: skip
    right.set_yscale("log")
    right.set_ylim(floor / 1.4, top * 1.4)
    right.set_xticks(sorted(stars["n"].unique()))
    style(right, "Register size n (qubits)", "Crossover error ε*")
    right.set_title("Triangles: ε* is outside the simulated range", fontsize=11, loc="left")
    right.legend(frameon=False, fontsize=9, loc="upper right", bbox_to_anchor=(1, 0.95))
    fig.savefig(path, dpi=200)
    plt.close(fig)


NOISE_KINDS = {
    "sweep": ("random errors", BLUE),
    "coherent_plus": ("over-rotation +", ORANGE),
    "coherent_minus": ("over-rotation −", AQUA),
}


def coherent_table(df: pd.DataFrame) -> pd.DataFrame:
    """d* and gain for each kind of two-qubit error at the same average infidelity."""
    parts = []
    for (eps, tag), group in df.groupby(["eps2q", "noise_tag"]):
        part = dstar_table(group, NOISE_KINDS[tag][0].replace("−", "-"))
        part.insert(1, "eps2q", eps)
        parts.append(part)
    return pd.concat(parts).sort_values(["eps2q", "n"], kind="stable")


def plot_coherent(df: pd.DataFrame, path: Path) -> None:
    curves = df.groupby(["eps2q", "n", "noise_tag", "d"])["F_norm"].mean()
    sizes, errors = (8, 12, 20), (1e-3, 1e-2)
    fig, axes = plt.subplots(2, 3, figsize=(9.5, 6), sharey=True, layout="constrained")
    for row, eps, name in zip(axes, errors, ("10⁻³", "10⁻²")):
        for ax, n in zip(row, sizes):
            for tag, (label, color) in NOISE_KINDS.items():
                c = curves.loc[(eps, n, tag)]
                ax.plot(c.index, c, color=color, linewidth=2, label=label)
                ax.plot(c.idxmax(), c.max(), "o", color=color, markersize=8,
                        markeredgecolor="white", markeredgewidth=1.5)  # fmt: skip
            ax.set_title(f"n = {n}, ε₂q = {name}", fontsize=10, color=INK, loc="left")
            ax.set_ylim(0, 1.05)
            ax.xaxis.get_major_locator().set_params(integer=True)
            style(ax)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, ncols=3, loc="outside upper center")
    fig.supxlabel("Approximation degree d (dots mark d*; the last point is the exact QFT)",
                  fontsize=10)  # fmt: skip
    fig.supylabel("Normalised fidelity", fontsize=10)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    results, figures = ROOT / "results", ROOT / "figures"
    protocol = pd.read_csv(results / "local_taskA.csv").query("noise_tag == 'h2like'")
    sweep = pd.read_csv(results / "local_sweep_eps.csv")
    at_h2 = sweep[np.isclose(sweep["eps2q"], H2_EPS) & np.isclose(sweep["spam"], 1e-3)]

    precise = dstar_table(at_h2, "local sweep: 20 inputs x 100000 shots")
    table = pd.concat([dstar_table(protocol, "local protocol: 5 inputs x 1000 shots"), precise])
    table.to_csv(results / "dstar_table.csv", index=False, float_format="%.5f")
    curves = at_h2.groupby(["n", "d"], as_index=False)["F_norm"].mean()
    plot_curves(curves, precise, figures / "fig_fidelity_vs_d.png")
    plot_dstar(precise, figures / "fig_dstar_map.png")

    stars, gains = crossover_table(sweep)
    plot_crossover(gains, stars, figures / "fig_crossover.png")
    eps = np.sort(sweep["eps2q"].unique())
    for c in ("eps_star", "eps_lo", "eps_hi"):
        stars[c] = [off_grid(v, eps) for v in stars[c]]
    stars.to_csv(results / "crossover_table.csv", index=False)

    coherent = pd.read_csv(results / "local_coherent.csv")
    random = sweep[np.isclose(sweep["spam"], 1e-3) & sweep["eps2q"].isin(coherent["eps2q"])]
    both = pd.concat([random, coherent])
    kinds = coherent_table(both)
    kinds.to_csv(results / "coherent_table.csv", index=False, float_format="%.5f")
    plot_coherent(both, figures / "fig_coherent.png")

    print(table.round(4).to_string(index=False))
    print(stars.to_string(index=False))
    print(kinds.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
