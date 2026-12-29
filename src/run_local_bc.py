"""Local Task B and Task C sweeps on qiskit-aer (task 3.5).

    python src/run_local_bc.py taskB     Draper adder, success probability
    python src/run_local_bc.py taskC     phase estimation, TVD to the ideal distribution
    python src/run_local_bc.py taskB --strong    angle-dependent noise, 20 inputs x 10,000 shots

Every degree d, every input, noiseless and with the H2-like noise model at two
two-qubit error rates, 1e-3 (H2) and 1e-2 (where truncation clearly matters). The
other noise parameters come from h2_noise in config/experiment.yaml.

Task B uses 2n qubits, so it runs n in n_values with 2n <= 20. Task C uses n + 1
qubits and runs n in n_values up to tasks_bc_max_n. Inputs come from task_b_inputs and
task_c_inputs, inputs_per_n of each. Results go to results/local_taskB.csv and
results/local_taskC.csv with the columns of results_schema.RESULT_COLUMNS. Runs are
restart-safe: rows already in the output file are skipped. Use --n to run fewer sizes.

--strong is the blind test of task 4.5: the sizes, inputs and errors in STRONG, with the gate
error of noise.add_angle_noise on every cp, including Task B's additions and Task C's controlled
powers. It writes results/strong_taskB.csv and results/strong_taskC.csv, without noiseless rows.

These use Aer, not the fast Task A sampler, which does not apply to B and C. --workers runs
several at once; set OMP_NUM_THREADS=1 with it, or every worker uses all cores. For Task B at
n = 8, "--method matrix_product_state" is about 20 times faster than the state vector and gave
identical counts for the same seeds (28 of 28 rows checked). The method is not in the run_id.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import yaml
from qiskit_aer import AerSimulator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python src/run_local_bc.py" finds the src package

from src.circuits import rotation_count  # noqa: E402
from src.dstar_rules import H2_B, H2_P2  # noqa: E402
from src.metrics import (  # noqa: E402
    bootstrap_ci,
    normalised_fidelity,
    probs,
    success_probability,
    tvd,
)
from src.noise import add_angle_noise, h2_like_noise  # noqa: E402
from src.results_schema import (  # noqa: E402
    RESULT_COLUMNS,
    append_row,
    git_commit,
    make_run_id,
    now,
    read_rows,
)
from src.tasks import task_b, task_b_inputs, task_c, task_c_inputs  # noqa: E402

BC_EPS2Q = (1e-3, 1e-2)  # H2 level, and ten times worse
MAX_AER_QUBITS = 20
STRONG = {
    "sizes": {"B": (4, 6, 8), "C": (6, 8, 10)}, "eps2q": (H2_P2, 1e-2), "b": H2_B,
    "inputs": 20, "shots": 10_000,
}  # fmt: skip


def sizes(cfg: dict, task: str) -> list[int]:
    if task == "B":
        return [n for n in cfg["n_values"] if 2 * n <= MAX_AER_QUBITS]
    return [n for n in cfg["n_values"] if n <= cfg["tasks_bc_max_n"]]


def noise_settings(cfg: dict) -> list[tuple[str, dict]]:
    off = {"eps1q": 0.0, "eps2q": 0.0, "spam": 0.0}
    h2 = cfg["h2_noise"]
    return [("noiseless", off)] + [
        ("h2like", {"eps1q": h2["eps1q"], "eps2q": eps2q, "spam": h2["spam"]})
        for eps2q in BC_EPS2Q
    ]


def sweep_grid(cfg: dict, task: str, n_values: list[int]) -> list[dict]:
    """Every run of the Task B or Task C sweep, each with its run_id."""
    k, runs = cfg["inputs_per_n"], []
    for n in n_values:
        if task == "B":
            inputs = [f"{a}+{b}" for a, b in task_b_inputs(n, k, cfg["seed"])]
        else:
            inputs = [repr(phi) for phi in task_c_inputs(n, k, cfg["seed"])]
        for inp in inputs:
            for d in range(cfg["d_min"], n + 1):
                for tag, noise in noise_settings(cfg):
                    run = {
                        "platform": "local_aer", "task": task, "n": n, "d": d, "input": inp,
                        "noise_tag": tag, "shots": cfg["shots"], "seed": cfg["seed"], **noise,
                    }  # fmt: skip
                    runs.append({**run, "run_id": make_run_id(**run)})
    return runs


def strong_grid(cfg: dict, task: str) -> list[dict]:
    """The runs of the blind test with angle-dependent noise (task 4.5)."""
    k, seed, h2 = STRONG["inputs"], cfg["seed"], cfg["h2_noise"]
    runs = []
    for n in STRONG["sizes"][task]:
        if task == "B":
            inputs = [f"{a}+{b}" for a, b in task_b_inputs(n, k, seed)]
        else:
            inputs = [repr(phi) for phi in task_c_inputs(n, k, seed)]
        for inp in inputs:
            for d in range(cfg["d_min"], n + 1):
                for eps2q in STRONG["eps2q"]:
                    run = {
                        "platform": "local_aer", "task": task, "n": n, "d": d, "input": inp,
                        "noise_tag": f"angle_b{STRONG['b']:g}", "shots": STRONG["shots"],
                        "seed": seed, "eps1q": h2["eps1q"], "eps2q": eps2q, "spam": h2["spam"],
                        "b": STRONG["b"],
                    }  # fmt: skip
                    runs.append({**run, "run_id": make_run_id(**run)})
    return runs


def simulate(run: dict, commit: str, method: str = "automatic") -> dict:
    """Run one grid point on Aer and return its results row."""
    n, d, task = run["n"], run["d"], run["task"]
    noise = {k: run[k] for k in ("eps1q", "eps2q", "spam")}
    if task == "B":
        a, b = (int(v) for v in run["input"].split("+"))
        qc, target = task_b(n, d, a, b)
        ideal = {target: 1.0}
        n_cp, qubits = 2 * rotation_count(n, d) + n * (n + 1) // 2, 2 * n
    else:
        qc, ideal = task_c(n, d, float(run["input"]))
        target = max(ideal, key=ideal.get)
        n_cp, qubits = rotation_count(n, d) + n, n + 1

    if "b" in run:  # the two-qubit noise goes into the circuit
        qc = add_angle_noise(qc, noise["eps2q"], run["b"])
        noise["eps2q"] = 0.0
    model = h2_like_noise(**noise) if any(noise.values()) else None
    sim = AerSimulator(method=method, noise_model=model)
    start = time.perf_counter()
    raw = sim.run(qc, shots=run["shots"], seed_simulator=int(run["run_id"], 16) % 2**31)
    counts = {k.replace(" ", ""): v for k, v in raw.result().get_counts().items()}
    wall = time.perf_counter() - start

    out = probs(counts)
    if task == "B":  # the interval is for the success probability
        hits = counts.get(target, 0)
        split = {target: hits, "other": run["shots"] - hits}
        lo, hi = bootstrap_ci(split, partial(success_probability, target=target), seed=run["seed"])
    else:  # the interval is for the TVD, the Task C score
        lo, hi = bootstrap_ci(counts, lambda c: tvd(ideal, probs(c)), seed=run["seed"])
    return {
        **{k: v for k, v in run.items() if k not in ("eps1q", "b")},
        "success": out.get(target, 0.0),
        "F_norm": normalised_fidelity(ideal, out, n),
        "tvd": tvd(ideal, out),
        "ci_lo": lo, "ci_hi": hi, "n_cp_logical": n_cp,
        "wall_s": round(wall, 4), "mem_bytes": 16 * 2**qubits,
        "counts_json": json.dumps(counts, sort_keys=True),
        "timestamp": now(), "git_commit": commit,
    }  # fmt: skip


def run_sweep(runs: list[dict], out: Path, workers: int = 1, method: str = "automatic") -> int:
    """Run what is not in out yet, appending one row per run. Returns how many ran."""
    done = {r["run_id"] for r in read_rows(out)}
    todo = [r for r in runs if r["run_id"] not in done]
    print(f"{out.name}: {len(runs) - len(todo)} done, {len(todo)} to run")
    commit, start = git_commit(), time.perf_counter()
    work = partial(simulate, commit=commit, method=method)
    pool = ProcessPoolExecutor(workers) if workers > 1 else None
    try:
        for i, row in enumerate(pool.map(work, todo) if pool else map(work, todo), 1):
            append_row(out, RESULT_COLUMNS, row)
            if i % 25 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)} in {time.perf_counter() - start:.0f} s", flush=True)
    finally:
        if pool:
            pool.shutdown(cancel_futures=True)
    return len(todo)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["taskB", "taskC"])
    ap.add_argument("--n", type=int, nargs="+", help="only these register sizes")
    ap.add_argument("--strong", action="store_true", help="blind test with angle noise (task 4.5)")
    ap.add_argument("--workers", type=int, default=1, help="runs at the same time")
    ap.add_argument("--method", default="automatic", help="Aer simulation method")
    ap.add_argument("--config", type=Path, default=ROOT / "config/experiment.yaml")
    ap.add_argument("--results-dir", type=Path, default=ROOT / "results")
    args = ap.parse_args(argv)
    cfg = yaml.safe_load(args.config.read_text())

    task = args.what[-1]
    if args.strong:
        if args.n:
            ap.error("--strong has fixed sizes")
        if not (args.results_dir / "dstar_angle_predictions_BC.csv").exists():
            ap.error("write and commit the predictions first: python src/angle_test_bc.py predict")
        out = args.results_dir / f"strong_task{task}.csv"
        run_sweep(strong_grid(cfg, task), out, args.workers, args.method)
        return
    n_values = args.n or sizes(cfg, task)
    run_sweep(sweep_grid(cfg, task, n_values), args.results_dir / f"local_task{task}.csv", args.workers, args.method)


if __name__ == "__main__":
    main()