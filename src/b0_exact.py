"""The b = 0 case of task 4.4, where the sampled sweep was inconclusive. Task A only.

    python src/b0_exact.py diag     post-hoc slopes from results/angle_sweep.csv, no simulation
    python src/b0_exact.py power    why more sampling does not help: slope interval against shots
    python src/b0_exact.py exact    slope, jumps and d* without shot noise (about a minute)

"exact" computes the success probability with src/exact_task_a.py for the 20 inputs of task 4.4,
at its errors and around the jumps d = 8 to 12. It is a calculation made after the sweep was
seen, not a blind test. It checks the approximations in the closed form (every error spoils the
shot, small angles, average input), under the noise law that the model assumes.

The slope fit is that of task 4.4 (src/angle_sweep.py). Cells where the closed form gives d* = n
are "capped". Intervals of "exact" resample the inputs; there is no shot noise.
"""

from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python src/b0_exact.py" finds the src package

import src.angle_sweep as an  # noqa: E402
from src.analysis import crossing, interval  # noqa: E402
from src.circuits import aqft_qiskit  # noqa: E402
from src.dstar_model import no_error_probability, task_a_success  # noqa: E402
from src.dstar_rules import d_model_angle, eps_jump  # noqa: E402
from src.exact_task_a import exact_success  # noqa: E402
from src.predict_bc import write_once  # noqa: E402
from src.slope_test import fit, vertex  # noqa: E402
from src.tasks import task_a_inputs  # noqa: E402

B, DEGREES = 0, (8, 9, 10, 11, 12)
SIZES, POWER_SEED = (16, 20), 2027  # for "power" only
INPUTS, SHOTS, N_DRAWS, SEED = an.INPUTS, an.SHOTS, 1000, 2026


def eps_grid() -> np.ndarray:
    return np.unique([float(f"{eps_jump(d, B) * f:.6g}") for d in DEGREES for f in an.FACTORS])


def curves(sizes, eps: np.ndarray, seed: int) -> dict:
    """{n: the model's success[eps, d, input]}."""
    out = {}
    for n in sizes:
        degrees = range(2, n + 1)
        s0 = np.array([[task_a_success(n, d, x) for x in task_a_inputs(n, INPUTS, seed)] for d in degrees])
        w = np.array([[no_error_probability(aqft_qiskit(n, d), e, B) for d in degrees] for e in eps])
        out[n] = w[:, :, None] * s0
    return out


def vertices(mean: dict, keep: dict) -> np.ndarray:
    """Continuous d* of the kept cells. mean[n] is [..., eps, d]."""
    return np.concatenate(
        [vertex(np.arange(2, n + 1), m)[..., keep[n]] for n, m in mean.items()], axis=-1
    )


def slope_fit(mean: dict, draws: dict, eps: np.ndarray, keep: dict) -> dict:
    """Fit d* = a + s log2(1/eps) + c log2(n), with intervals from the draws."""
    ns = np.concatenate([np.full(keep[n].sum(), n) for n in mean])
    es = np.concatenate([eps[keep[n]] for n in mean])
    d = vertices(mean, keep)
    used = np.isfinite(d)
    est = fit(ns[used], es[used], d[used])
    coef = np.array([fit(ns[used], es[used], v[used]) for v in vertices(draws, keep)])
    row = {"cells": int(used.sum())}
    for k, name in ((1, "s"), (2, "c")):
        lo, hi = interval(coef[:, k])
        row |= {name: est[k], f"{name}_lo": lo, f"{name}_hi": hi}
    return row


def shot_noise(p: dict, shots: int) -> dict:
    """{n: draws of the mean success[draw, eps, d]} with shot noise added to the model's curves."""
    rng = np.random.default_rng(SEED)
    return {n: np.stack([(rng.binomial(shots, v) / shots).mean(-1) for _ in range(N_DRAWS)])
            for n, v in p.items()}  # fmt: skip


def resample(p: dict) -> dict:
    """{n: draws of the mean success[draw, eps, d]} with the inputs resampled, as in task 4.4."""
    rng = np.random.default_rng(SEED)
    picks = {n: rng.integers(0, INPUTS, size=(N_DRAWS, INPUTS)) for n in p}
    return {n: np.moveaxis(v[:, :, picks[n]].mean(-1), -1, 0) for n, v in p.items()}


def uncapped(sizes, eps: np.ndarray) -> dict:
    return {n: np.array([d_model_angle(n, e, B) < n for e in eps]) for n in sizes}


def diag(cfg: dict) -> pd.DataFrame:
    """Post-hoc: the b = 0 slope of task 4.4 with some cells left out."""
    eps, everything = an.eps_values(B), pd.read_csv(an.SWEEP)
    data = {n: v for (b, n), v in an.cubes(everything, cfg).items() if b == B}
    model = curves(an.SIZES, eps, cfg["seed"])
    mean, draws = {n: v.mean(-1) for n, v in data.items()}, resample(data)
    clean, noisy = {n: v.mean(-1) for n, v in model.items()}, shot_noise(model, SHOTS)
    free, rows = uncapped(an.SIZES, eps), []
    for name, keep in {
        "all cells (as in task 4.4)": {n: np.ones(len(eps), bool) for n in an.SIZES},
        "without capped cells": free,
        "without n = 12": {n: free[n] & (n > 12) for n in an.SIZES},
        "without capped cells, eps >= 0.01": {n: free[n] & (eps >= 0.01) for n in an.SIZES},
        "without capped cells, eps < 0.01": {n: free[n] & (eps < 0.01) for n in an.SIZES},
    }.items():
        kept = {n: k for n, k in keep.items() if k.any()}
        pick = lambda m: {n: m[n] for n in kept}  # noqa: E731
        expected = slope_fit(pick(clean), pick(noisy), eps, kept)
        rows.append({
            "status": "post-hoc", "selection": name, **slope_fit(pick(mean), pick(draws), eps, kept),
            "s_model_curves": expected["s"], "s_model_noise_lo": expected["s_lo"],
            "s_model_noise_hi": expected["s_hi"],
        })  # fmt: skip
    return pd.DataFrame(rows)


def power(p: dict, eps: np.ndarray) -> pd.DataFrame:
    keep, mean, rows = uncapped(SIZES, eps), {n: v.mean(-1) for n, v in p.items()}, []
    for shots in (10**5, 10**6, 10**7, 10**8, 10**9):
        r = slope_fit(mean, shot_noise(p, shots), eps, keep)
        rows.append({"shots": shots, "s_model_curves": r["s"], "s_noise_lo": r["s_lo"],
                     "s_noise_hi": r["s_hi"]})  # fmt: skip
    return pd.DataFrame(rows)


def near_jump(eps: np.ndarray, d: int) -> np.ndarray:
    return np.isclose(eps[:, None], [eps_jump(d, B) * f for f in an.FACTORS], rtol=1e-5, atol=0).any(1)


def exact_curves(n: int, eps: np.ndarray, seed: int, eps1q: float) -> np.ndarray:
    """success[eps, d, input], computed exactly."""
    return np.stack([[exact_success(n, d, x, eps, eps1q, B) for x in task_a_inputs(n, INPUTS, seed)]
                     for d in range(2, n + 1)]).transpose(2, 0, 1)  # fmt: skip


def exact(cfg: dict) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """(slopes, jumps, d* per cell)."""
    eps = np.unique(np.concatenate([an.eps_values(B), eps_grid()]))
    args = [(n, eps, cfg["seed"], cfg["h2_noise"]["eps1q"]) for n in an.SIZES]
    with ProcessPoolExecutor(len(args)) as pool:
        data = dict(zip(an.SIZES, pool.map(exact_curves, *zip(*args))))
    model = curves(an.SIZES, eps, cfg["seed"])
    free, slopes, jumps, cells = uncapped(an.SIZES, eps), [], [], []
    picks = {
        "all uncapped cells": free,
        "cells of task 4.4, uncapped": {n: free[n] & np.isin(eps, an.eps_values(B)) for n in free},
        "uncapped, eps >= 0.01": {n: free[n] & (eps >= 0.01) for n in free},
        "uncapped, eps < 0.01": {n: free[n] & (eps < 0.01) for n in free},
    }
    for source, p in (("exact", data), ("model curves", model)):
        mean, draws = {n: v.mean(-1) for n, v in p.items()}, resample(p)
        slopes += [{"source": source, "selection": name, **slope_fit(mean, draws, eps, keep)}
                   for name, keep in picks.items()]  # fmt: skip
    mean, draws = {n: v.mean(-1) for n, v in data.items()}, resample(data)
    for n in an.SIZES:
        for d in (k for k in (6, 7, *DEGREES) if k < n - 1):
            near = near_jump(eps, d)
            gain = np.vstack([(m[..., near, d - 2] - m[..., near, d - 1]).reshape(-1, near.sum())
                              for m in (mean[n], draws[n])])  # fmt: skip
            v = np.array([crossing(eps[near], g) for g in gain])
            lo, hi = np.quantile(v[1:], [0.025, 0.975], method="nearest")
            jumps.append({"n": n, "d": d, "formula": eps_jump(d, B), "exact": v[0], "lo": lo, "hi": hi,
                          "ratio": v[0] / eps_jump(d, B)})  # fmt: skip
        for i, e in enumerate(eps):
            cells.append({"n": n, "eps2q": e, "capped": not free[n][i],
                          "d_star": 2 + int(mean[n][i].argmax()), "d_formula": d_model_angle(n, e, B),
                          "d_model_curves": 2 + int(model[n].mean(-1)[i].argmax())})  # fmt: skip
    return pd.DataFrame(slopes), pd.DataFrame(jumps), pd.DataFrame(cells)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["diag", "power", "exact"])
    args = ap.parse_args(argv)
    cfg = yaml.safe_load((ROOT / "config/experiment.yaml").read_text())
    if args.what == "power":
        print(power(curves(SIZES, eps_grid(), POWER_SEED), eps_grid()).to_string(index=False))
        return
    if args.what == "diag":
        tables = {"diag_b0_slope": diag(cfg).round(4)}
    else:
        tables = dict(zip(("exact_b0_slope", "exact_b0_jumps", "exact_b0_cells"), exact(cfg)))
    for name, table in tables.items():
        table = pd.read_csv(StringIO(table.to_csv(index=False, float_format="%.6g")))
        print(table.to_string(index=False), end="\n\n")
        path = ROOT / f"results/{name}.csv"
        if path.exists():
            write_once(table, path)  # only compares, and stops if they differ
        else:
            table.to_csv(path, index=False)


if __name__ == "__main__":
    main()
