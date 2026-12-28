"""Local Task A runs. Nothing here contacts a platform.

    python src/run_local.py taskA    every (n, d), noiseless and H2-like  (task 3.3)
    python src/run_local.py eps      two-qubit error x SPAM sweep         (task 3.4)
    python src/run_local.py coherent over-rotation instead of random errors (task 3.6)
    python src/run_local.py jobs     the jobs in config/emulator_jobs.csv on Aer

taskA, eps and coherent use the sampler in src/fast_task_a.py. "taskA --engine aer" runs the same
grid on qiskit-aer as a check, into its own file (slow above n = 16, so use --n).

The grid comes from config/experiment.yaml. Runs are restart-safe: rows already in the
output file are skipped. Each run has its own seed, so results do not depend on the
order or the number of workers.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
import yaml
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python src/run_local.py" finds the src package

from src.circuits import rotation_count  # noqa: E402
from src.fast_task_a import counts_from_samples, sample_task_a  # noqa: E402
from src.metrics import (  # noqa: E402
    bootstrap_ci,
    normalised_fidelity,
    probs,
    success_probability,
    tvd,
)
from src.noise import add_angle_noise, h2_like_noise  # noqa: E402
from src.results_schema import (  # noqa: E402
    QBRAID_COLUMNS,
    RESULT_COLUMNS,
    append_row,
    git_commit,
    make_run_id,
    now,
    read_rows,
)
from src.tasks import task_a, task_a_inputs  # noqa: E402

KEEP_COUNTS = {"noiseless", "h2like"}  # noise tags whose full counts are stored
JOB_COLUMNS = ["run_id", "device", "task", "n", "d", "x", "shots"]


def load_jobs(path: Path) -> list[dict]:
    """Read the emulator job list. Only Task A is supported."""
    jobs = []
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            job = {k: row[k].strip() for k in JOB_COLUMNS}
            job.update({k: int(job[k]) for k in ("n", "d", "x", "shots")})
            if job["task"] != "A":
                raise ValueError(f"unsupported task {job['task']!r} in {path.name}")
            job["d"] = min(job["d"], job["n"])
            jobs.append(job)
    ids = [j["run_id"] for j in jobs]
    if len(set(ids)) != len(ids):
        raise ValueError(f"duplicate run_id in {path.name}")
    return jobs


def result_row(job: dict, platform: str, device: str, counts: dict, **extra) -> dict:
    """Build a row. Raises if the counts keys are not n-bit strings."""
    n, d, x = job["n"], job["d"], job["x"]
    counts = {k.replace(" ", ""): int(v) for k, v in counts.items()}
    if not counts or any(len(k) != n for k in counts):
        raise ValueError(f"expected {n}-bit counts, got keys {list(counts)[:3]}")
    shots = sum(counts.values())
    if shots != job["shots"]:
        print(f"warning: {job['run_id']} returned {shots} of {job['shots']} shots")
    return {
        "run_id": job["run_id"], "platform": platform, "device": device,
        "n": n, "d": d, "x": x, "shots": shots,
        "success": counts.get(format(x, f"0{n}b"), 0) / shots,
        "counts_json": json.dumps(counts, sort_keys=True),
        "n_cp_logical": rotation_count(n, d),
        "timestamp": now(), "git_commit": git_commit(), **extra,
    }  # fmt: skip


def run_aer(
    job: dict, seed: int, noise: NoiseModel | None = None, angle: tuple[float, float] | None = None
) -> tuple[dict, float]:
    """Run one job and return (counts, seconds). The circuit is not transpiled.

    angle = (eps2q, b) adds the angle-dependent two-qubit noise of add_angle_noise.
    """
    qc, _ = task_a(job["n"], job["d"], job["x"])
    if angle:
        qc = add_angle_noise(qc, *angle)
    sim = AerSimulator(noise_model=noise) if noise else AerSimulator()
    start = time.perf_counter()
    counts = sim.run(qc, shots=job["shots"], seed_simulator=seed).result().get_counts()
    return counts, time.perf_counter() - start


def sweep_grid(cfg: dict, what: str, engine: str, n_values: list[int]) -> list[dict]:
    """Every run of one sweep, each with its run_id and own seed."""
    if what == "taskA":
        shots, k = cfg["shots"], cfg["inputs_per_n"]
        off = {"eps1q": 0.0, "eps2q": 0.0, "spam": 0.0}
        noises = [("noiseless", off), ("h2like", cfg["h2_noise"])]
    elif what == "coherent":
        # Same inputs, shots, 1-qubit noise and SPAM as the eps sweep rows it is compared
        # with. Only the kind of two-qubit error differs.
        shots, k = cfg["sweep_shots"], cfg["sweep_inputs_per_n"]
        noises = [
            (tag, {**cfg["h2_noise"], "eps2q": eps2q, "over_rotation": sign})
            for eps2q in cfg["coherent_eps2q"]
            for tag, sign in (("coherent_plus", 1), ("coherent_minus", -1))
        ]
    else:
        shots, k = cfg["sweep_shots"], cfg["sweep_inputs_per_n"]
        noises = [
            ("sweep", {"eps1q": cfg["h2_noise"]["eps1q"], "eps2q": eps2q, "spam": spam})
            for eps2q in cfg["eps2q_sweep"]
            for spam in cfg["spam_sweep"]
        ]
    runs = []
    for n in n_values:
        for x in task_a_inputs(n, k, cfg["seed"]):
            for d in range(cfg["d_min"], n + 1):
                for tag, noise in noises:
                    run = {
                        "platform": f"local_{engine}", "task": "A", "n": n, "d": d,
                        "input": x, "noise_tag": tag, "shots": shots, "seed": cfg["seed"],
                        **noise,
                    }  # fmt: skip
                    runs.append({**run, "run_id": make_run_id(**run)})
    return runs


def simulate(run: dict, commit: str) -> dict:
    """Run one grid point and return its results row."""
    n, d, x = run["n"], run["d"], run["input"]
    target = format(x, f"0{n}b")
    seed = int(run["run_id"], 16)  # unique per run; the config seed is hashed into it
    noise = {k: run[k] for k in ("eps1q", "eps2q", "spam", "over_rotation", "b") if k in run}
    start = time.perf_counter()
    if run["platform"] == "local_aer":
        angle = None
        if "b" in noise:
            angle = (noise.pop("eps2q"), noise.pop("b"))
            noise["eps2q"] = 0.0
        model = h2_like_noise(**noise) if any(noise.values()) else None
        counts, _ = run_aer({**run, "x": x}, seed % 2**31, model, angle)
    else:
        samples = sample_task_a(n, d, x, run["shots"], np.random.default_rng(seed), **noise)
        counts = counts_from_samples(samples, n)
    wall = time.perf_counter() - start

    hits = counts.get(target, 0)
    split = {target: hits, "other": run["shots"] - hits}  # all the CI depends on
    lo, hi = bootstrap_ci(split, partial(success_probability, target=target), seed=run["seed"])
    ideal, out = {target: 1.0}, probs(counts)
    return {
        **{k: v for k, v in run.items() if k not in ("eps1q", "over_rotation", "b")},
        "success": hits / run["shots"],
        "F_norm": normalised_fidelity(ideal, out, n), "tvd": tvd(ideal, out),
        "ci_lo": lo, "ci_hi": hi, "n_cp_logical": rotation_count(n, d),
        "wall_s": round(wall, 4),
        # Not stored for the larger sweeps: they would take gigabytes, and every metric of a
        # known-answer task follows from the success probability.
        "counts_json": (
            json.dumps(counts, sort_keys=True) if run["noise_tag"] in KEEP_COUNTS else ""
        ),
        "timestamp": now(), "git_commit": commit,
    }  # fmt: skip


def run_sweep(runs: list[dict], out: Path, workers: int) -> None:
    done = {r["run_id"] for r in read_rows(out)}
    todo = [r for r in runs if r["run_id"] not in done]
    print(f"{out.name}: {len(runs) - len(todo)} done, {len(todo)} to run")
    start, work = time.perf_counter(), partial(simulate, commit=git_commit())
    with ProcessPoolExecutor(workers) as pool:
        for i, row in enumerate(pool.map(work, todo, chunksize=8 if workers > 1 else 1), 1):
            append_row(out, RESULT_COLUMNS, row)
            if i % 1000 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)} in {time.perf_counter() - start:.0f} s", flush=True)


def run_jobs(jobs: list[dict], seed: int, out: Path) -> None:
    """Run the emulator job list on Aer, so each emulator row has a local partner."""
    done = {(r["run_id"], r["device"]) for r in read_rows(out)}
    for job in jobs:
        for device, noise in (("aer-noiseless", None), ("aer-h2like", h2_like_noise())):
            if (job["run_id"], device) in done:
                print(f"skip {job['run_id']} on {device}: already done")
                continue
            counts, seconds = run_aer(job, seed, noise)
            row = result_row(job, "local", device, counts, wall_time_s=round(seconds, 3))
            append_row(out, QBRAID_COLUMNS, row)
            print(f"{job['run_id']} on {device}: success={row['success']:.3f}")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["taskA", "eps", "coherent", "jobs"])
    ap.add_argument("--engine", choices=["fast", "aer"], default="fast")
    ap.add_argument("--n", type=int, nargs="+", help="only these register sizes")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--config", type=Path, default=ROOT / "config/experiment.yaml")
    ap.add_argument("--jobs", type=Path, default=ROOT / "config/emulator_jobs.csv")
    ap.add_argument("--results-dir", type=Path, default=ROOT / "results")
    args = ap.parse_args(argv)
    cfg = yaml.safe_load(args.config.read_text())

    if args.what == "jobs":
        run_jobs(load_jobs(args.jobs), cfg["seed"], args.results_dir / "local_jobs.csv")
        return
    if args.engine == "aer" and args.what != "taskA":
        ap.error("this sweep would take days on Aer; use --engine fast")
    names = {"taskA": "local_taskA", "eps": "local_sweep_eps", "coherent": "local_coherent"}
    name = names[args.what]
    if args.engine == "aer":
        name, args.workers = "aer_check_taskA", 1  # Aer already uses every core
    runs = sweep_grid(cfg, args.what, args.engine, args.n or cfg["n_values"])
    run_sweep(runs, args.results_dir / f"{name}.csv", args.workers)


if __name__ == "__main__":
    main()
