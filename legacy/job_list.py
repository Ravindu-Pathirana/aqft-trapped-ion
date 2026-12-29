"""The emulator job list, and its runs on local Aer. NOT USED IN THE FINAL STUDY.

    python legacy/job_list.py     run legacy/emulator_jobs.csv on Aer, into results/local_jobs.csv
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python legacy/job_list.py" finds the src package

from src.circuits import rotation_count  # noqa: E402
from src.noise import h2_like_noise  # noqa: E402
from src.results_schema import append_row, git_commit, now, read_rows  # noqa: E402
from src.run_local import run_aer  # noqa: E402

JOB_COLUMNS = ["run_id", "device", "task", "n", "d", "x", "shots"]
QBRAID_COLUMNS = [
    "run_id", "platform", "device", "n", "d", "x", "shots", "success", "counts_json",
    "n_cp_logical", "n_rzz_compiled", "depth_compiled", "wall_time_s", "job_id",
    "timestamp", "git_commit",
]  # fmt: skip


def load_jobs(path: Path) -> list[dict]:
    """Read the old emulator job list (unused). Only Task A is supported."""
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


def run_jobs(jobs: list[dict], seed: int, out: Path) -> None:
    """Run the old emulator job list on Aer. Unused in the final study."""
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


if __name__ == "__main__":
    seed = yaml.safe_load((ROOT / "config/experiment.yaml").read_text())["seed"]
    run_jobs(load_jobs(ROOT / "legacy/emulator_jobs.csv"), seed, ROOT / "results/local_jobs.csv")
