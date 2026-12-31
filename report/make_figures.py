"""Figures of the final report, drawn from committed results. Runs no simulation.

    python report/make_figures.py

Writes figures/report_circuit.pdf, report_dstar.pdf and report_loss.pdf.
"""

import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.circuits import _rotations  # noqa: E402
from src.dstar_rules import H2_B, d_basili, d_model_angle  # noqa: E402

BLUE, ORANGE, GREEN, INK, GREY = "#257de0", "#f47230", "#009e7e", "#1a1a1a", "#8a8a8a"
SHADES = {8: "#a9cdf5", 12: "#6fabeb", 16: "#257de0", 20: "#0b3c78"}
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "legend.fontsize": 8, "pdf.fonttype": 42,
})  # fmt: skip


def circuit(n: int = 5, d: int = 3) -> None:
    """Gate order from src/circuits.py. Rotations with k > d are drawn as dropped."""
    fig, ax = plt.subplots(figsize=(6.2, 1.75))
    x = 0.0

    def hadamard(q: int, x: float) -> None:
        ax.text(x, q, "H", ha="center", va="center", fontsize=9, zorder=4,
                bbox={"boxstyle": "square,pad=0.28", "fc": "white", "ec": INK, "lw": 0.9})

    for k, control, target in _rotations(n, n):
        x += 1
        if k is None:
            hadamard(target, x)
            continue
        colour, dash = (BLUE, "-") if k <= d else (GREY, (0, (2, 2)))
        ax.plot([x, x], [control, target], color=colour, ls=dash, lw=1.2, zorder=2)
        ax.plot(x, control, "o", ms=4, color=colour, zorder=3)
        ax.text(x, target, f"$R_{k}$", ha="center", va="center", fontsize=8, zorder=4, color=colour,
                bbox={"boxstyle": "square,pad=0.2", "fc": "white", "ec": colour, "ls": dash, "lw": 0.9})
    for q in range(n):
        ax.plot([0.2, x + 0.8], [q, q], color=INK, lw=0.7, zorder=1)
        ax.text(0, q, f"$q_{q}$", ha="right", va="center")
    ax.set(xlim=(-0.5, x + 1), ylim=(-0.6, n - 0.4))
    ax.axis("off")
    fig.savefig(ROOT / "figures/report_circuit.pdf", bbox_inches="tight", pad_inches=0.02)


def dstar() -> None:
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.3, 2.45), width_ratios=[1, 1.15])
    s = pd.read_csv(ROOT / "results/local_sweep_eps.csv", usecols=["n", "d", "eps2q", "spam", "F_norm"])
    s = s[np.isclose(s.eps2q, 1e-3) & np.isclose(s.spam, 1e-3)]
    for n, colour in SHADES.items():
        mean = s[s.n == n].groupby("d").F_norm.mean()
        left.plot(mean.index, mean, color=colour, lw=1.4, label=f"$n={n}$")
        left.plot(mean.idxmax(), mean.max(), "o", color=ORANGE, ms=5, mec="white", mew=0.6, zorder=5)
    left.set(xlabel="Degree $d$", ylabel="Normalised fidelity", ylim=(0.5, 1), xticks=range(2, 21, 3))
    left.legend(loc="lower right")
    left.set_title("(a) Uniform error, $10^{-3}$", loc="left", fontsize=9)

    cells = pd.read_csv(ROOT / "results/angle_cells.csv").query("b == @H2_B")
    grid = np.geomspace(1e-4, 1.82e-2, 800)
    right.plot(grid, np.log2(2 * np.pi / grid), color=ORANGE, lw=1.3, ls=":", label=r"PFA-TQFT")
    right.step(grid, [d_model_angle(20, e, H2_B) for e in grid], color=INK, lw=1.1, label="our rule")
    for n in (12, 16, 20):
        c = cells[cells.n == n]
        right.plot(c.eps2q, c.d_cont, "o", ms=3, color=SHADES[n], label=f"simulated, $n={n}$")
    right.axhline(d_basili(20), color=GREEN, lw=1.3, ls="--", label=r"$\lfloor\log_2 20\rfloor$")
    right.set(xscale="log", xlabel=r"Two-qubit error $\varepsilon$", ylabel="Optimal degree $d^*$", ylim=(3, 18.5), yticks=range(4, 17, 2))
    right.legend(loc="upper right", ncol=2, columnspacing=1, handlelength=1.5, borderaxespad=0)
    right.set_title("(b) Error by angle, $b=0.241$", loc="left", fontsize=9)
    fig.tight_layout(pad=0.3, w_pad=1.5)
    fig.savefig(ROOT / "figures/report_dstar.pdf")


def loss() -> None:
    h = pd.read_csv(ROOT / "results/heuristic_cells.csv").query("group == 'A, angle'")
    lines = {"basili": (GREEN, "--", r"$\lfloor\log_2 n\rfloor$"), "pfa": (ORANGE, ":", "PFA-TQFT"),
             "exact": (GREY, "-.", "exact QFT"), "model": (INK, "-", "our rule")}  # fmt: skip
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 1.8), sharey=True)
    for ax, n, tag in zip(axes, (12, 20), "ab"):
        for policy, (colour, dash, label) in lines.items():
            c = h[(h.n == n) & (h.policy == policy)].sort_values("eps2q")
            ax.fill_between(c.eps2q, c.lost_lo, c.lost_hi, color=colour, alpha=0.15, lw=0)
            ax.plot(c.eps2q, c.lost, color=colour, ls=dash, lw=1.4, label=label)
        ax.set(xscale="log", xlabel=r"Two-qubit error $\varepsilon$")
        ax.set_title(f"({tag}) $n={n}$", loc="left", fontsize=9)
    axes[0].set_ylabel("Accuracy lost (points)")
    axes[1].legend(loc="upper right", ncol=2, columnspacing=1)
    fig.tight_layout(pad=0.3, w_pad=1.2)
    fig.savefig(ROOT / "figures/report_loss.pdf")


if __name__ == "__main__":
    circuit()
    dstar()
    loss()
