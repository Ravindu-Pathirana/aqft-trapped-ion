"""One results-row format for every platform, so local and emulator CSVs line up.

Platforms are told apart by the platform column and must not be pooled.
n_cp_logical comes from the Qiskit circuit; n_2q_compiled and depth_compiled come
from the platform and stay empty if it does not report them.
"""

from __future__ import annotations

import csv
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

RESULT_COLUMNS = [
    "run_id", "platform", "task", "n", "d", "input", "noise_tag", "eps2q", "spam",
    "shots", "seed", "success", "F_norm", "tvd", "ci_lo", "ci_hi",
    "n_cp_logical", "n_2q_compiled", "depth_compiled", "wall_s", "mem_bytes",
    "counts_json", "timestamp", "git_commit",
]  # fmt: skip

# Rows written by src/run_qbraid.py and src/run_local.py.
QBRAID_COLUMNS = [
    "run_id", "platform", "device", "n", "d", "x", "shots", "success", "counts_json",
    "n_cp_logical", "n_rzz_compiled", "depth_compiled", "wall_time_s", "job_id",
    "timestamp", "git_commit",
]  # fmt: skip


def make_run_id(**config) -> str:
    """Deterministic ID for a configuration, used to skip completed runs."""
    return hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()[:16]


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def git_commit() -> str:
    """Current commit, with '-dirty' if tracked files have uncommitted changes."""
    root = Path(__file__).resolve().parents[1]
    out = subprocess.run(
        ["git", "describe", "--always", "--dirty", "--abbrev=40", "--exclude=*"],
        cwd=root, capture_output=True, text=True,
    )  # fmt: skip
    return out.stdout.strip()


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def append_row(path: Path, columns: list[str], row: dict) -> None:
    """Append one row, writing the header first if the file is new."""
    unknown = set(row) - set(columns)
    if unknown:
        raise ValueError(f"unknown columns: {sorted(unknown)}")
    path.parent.mkdir(parents=True, exist_ok=True)
    new = not path.exists()
    with path.open("a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, restval="")
        if new:
            writer.writeheader()
        writer.writerow(row)
