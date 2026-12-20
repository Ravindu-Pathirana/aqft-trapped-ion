"""Local twin of the qBraid runs: the same jobs on qiskit-aer.

    python src/run_local.py

Each job in config/emulator_jobs.csv runs twice, told apart by the device column:

    aer-noiseless   no noise
    aer-h2like      a simple H2-like noise model (see src/noise.py)

Rows go to results/local_taskA.csv with platform="local" and the job's run_id, so
they can be lined up with emulator rows but are never pooled with them.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import yaml
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python src/run_local.py" finds the src package

from src.circuits import rotation_count  # noqa: E402
from src.noise import h2_like_noise  # noqa: E402
from src.results_schema import (  # noqa: E402
    QBRAID_COLUMNS,
    append_row,
    git_commit,
    now,
    read_rows,
)
from src.tasks import task_a  # noqa: E402

JOB_COLUMNS = ["run_id", "device", "task", "n", "d", "x", "shots"]


def load_jobs(path: Path) -> list[dict]:
    """Read the job list. Only Task A exists so far."""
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


def run_aer(job: dict, seed: int, noise: NoiseModel | None = None) -> tuple[dict, float]:
    """Run one job and return (counts, seconds). The circuit is not transpiled."""
    qc, _ = task_a(job["n"], job["d"], job["x"])
    sim = AerSimulator(noise_model=noise) if noise else AerSimulator()
    start = time.perf_counter()
    counts = sim.run(qc, shots=job["shots"], seed_simulator=seed).result().get_counts()
    return counts, time.perf_counter() - start


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", type=Path, default=ROOT / "config/experiment.yaml")
    ap.add_argument("--jobs", type=Path, default=ROOT / "config/emulator_jobs.csv")
    ap.add_argument("--results-dir", type=Path, default=ROOT / "results")
    args = ap.parse_args(argv)

    seed = yaml.safe_load(args.config.read_text())["seed"]
    out = args.results_dir / "local_taskA.csv"
    done = {(r["run_id"], r["device"]) for r in read_rows(out)}
    for job in load_jobs(args.jobs):
        for device, noise in (("aer-noiseless", None), ("aer-h2like", h2_like_noise())):
            if (job["run_id"], device) in done:
                print(f"skip {job['run_id']} on {device}: already done")
                continue
            counts, seconds = run_aer(job, seed, noise)
            row = result_row(job, "local", device, counts, wall_time_s=round(seconds, 3))
            append_row(out, QBRAID_COLUMNS, row)
            print(f"{job['run_id']} on {device}: success={row['success']:.3f}")


if __name__ == "__main__":
    main()
