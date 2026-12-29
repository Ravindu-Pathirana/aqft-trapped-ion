"""Run Task A (Guppy) on the AQORA emulator, or locally on Selene with --dry-run.

NOT USED IN THE FINAL STUDY. The emulator route was dropped on 27 December 2026 (see
notes/scope_change.md). Kept for the record: do not submit jobs with it.

    python legacy/run_emulator.py --dry-run         local, noiseless, uses no quota
    python legacy/run_emulator.py                   submit pending runs, wait, fetch
    python legacy/run_emulator.py --no-wait         submit and fetch what is ready
    python legacy/run_emulator.py --retry-failed    also resubmit failed runs

Safe to re-run: completed runs are skipped, and submitted jobs are fetched
rather than submitted again. results/aqora_jobs_log.csv is append-only; the last row
for a run_id is its current status:

    SUBMITTING  about to submit; seen on restart only if the script died mid-call
    SUBMITTED   the job_id is known, results are pending
    COMPLETED   results are written
    FAILED      rejected, errored or cancelled; needs --retry-failed
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from itertools import groupby
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python legacy/run_emulator.py" finds the src package

from src.circuits import aqft_qiskit  # noqa: E402
from legacy.guppy_circuits import guppy_counts, make_task_a  # noqa: E402
from src.results_schema import (  # noqa: E402
    RESULT_COLUMNS,
    append_row,
    git_commit,
    make_run_id,
    now,
    read_rows,
)

LOG_COLUMNS = [
    "timestamp", "run_id", "batch", "n", "d", "x",
    "job_name", "job_id", "status", "cost", "message",
]  # fmt: skip
DEAD_STATUSES = {"ERROR", "CANCELLED", "TERMINATED", "DEPLETED"}


def load_runs(cfg: dict, jobs_csv: Path, platform: str) -> list[dict]:
    """Read the job list and attach a run_id to each row."""
    if platform == "aqora":
        device = cfg["aqora"]["device_name"]
        noise_tag = "device_noise" if cfg["aqora"]["noise"] else "noiseless"
    else:
        device, noise_tag = "selene", "noiseless"
    runs, seen = [], set()
    with jobs_csv.open(newline="") as f:
        for row in csv.DictReader(f):
            run = {k: int(row[k]) for k in ("n", "d", "x")}
            run["d"] = min(run["d"], run["n"])
            run["run_id"] = make_run_id(
                platform=platform, device=device, noise_tag=noise_tag, task="A",
                shots=cfg["shots"], seed=cfg["seed"],
                n=run["n"], d=run["d"], x=run["x"],
            )  # fmt: skip
            if run["run_id"] in seen:
                raise ValueError(f"duplicate job in {jobs_csv.name}: {row}")
            seen.add(run["run_id"])
            run.update(batch=row["batch"], noise_tag=noise_tag)
            runs.append(run)
    return runs


def program_name(run: dict) -> str:
    return f"A_n{run['n']}_d{run['d']}_x{run['x']}"


def result_row(run: dict, cfg: dict, platform: str, counts: dict, **extra) -> dict:
    """Build a results row. F_norm, tvd and the CI stay empty until src/metrics.py
    exists (task 2.6); they can be recomputed from counts_json."""
    n, d, x = run["n"], run["d"], run["x"]
    shots = sum(counts.values())
    if shots != cfg["shots"]:
        print(f"warning: {program_name(run)} returned {shots} of {cfg['shots']} shots")
    return {
        "run_id": run["run_id"], "platform": platform, "task": "A",
        "n": n, "d": d, "input": x, "noise_tag": run["noise_tag"],
        "shots": shots, "seed": cfg["seed"],
        "success": counts.get(format(x, f"0{n}b"), 0) / shots,
        "n_cp_logical": aqft_qiskit(n, d, inverse=True).count_ops().get("cp", 0),
        "mem_bytes": 16 * 2**n, "counts_json": json.dumps(counts, sort_keys=True),
        "timestamp": now(), "git_commit": git_commit(), **extra,
    }  # fmt: skip


def dry_run(runs: list[dict], cfg: dict, results_csv: Path) -> None:
    """Run the same Guppy programs on local noiseless Selene."""
    done = {r["run_id"] for r in read_rows(results_csv)}
    for run in runs:
        if run["run_id"] in done:
            print(f"skip {program_name(run)}: already in {results_csv.name}")
            continue
        program = make_task_a(run["n"], run["d"], run["x"])
        program.compile()  # the package that would be uploaded
        start = time.perf_counter()
        res = (
            program.emulator(n_qubits=run["n"])
            .with_shots(cfg["shots"])
            .with_seed(cfg["seed"])
            .with_metrics()
            .run()
        )
        row = result_row(
            run, cfg, "selene_local", guppy_counts(res, run["n"]),
            wall_s=round(time.perf_counter() - start, 3),
            n_2q_compiled=res.metrics()[0]["user_program"]["rzz_count"],
        )  # fmt: skip
        append_row(results_csv, RESULT_COLUMNS, row)
        print(
            f"{program_name(run)}: success={row['success']:.3f} "
            f"logical_2q={row['n_cp_logical']} compiled_2q={row['n_2q_compiled']}"
        )


def build_backend_config(acfg: dict):
    """Backend config from legacy/aqora.yaml."""
    from qnexus.models import (
        HeliosConfig, HeliosEmulatorConfig, NoErrorModel, QuantinuumConfig,
    )  # fmt: skip

    cls, device, noise = acfg["config_class"], acfg["device_name"], acfg["noise"]
    if not cls or not device:
        raise SystemExit(
            "Not submitting: set aqora.config_class and aqora.device_name in "
            "legacy/aqora.yaml (confirm both in the AQORA docs), or use --dry-run."
        )
    if not isinstance(noise, bool):
        raise SystemExit("aqora.noise must be true or false")
    if cls == "QuantinuumConfig":
        # TODO confirm in AQORA docs: class, device name and noise flag
        return QuantinuumConfig(device_name=device, noisy_simulation=noise)
    if cls == "HeliosConfig":
        # TODO confirm in AQORA docs: class, device name and noise flag
        emulator = (
            HeliosEmulatorConfig()
            if noise
            else HeliosEmulatorConfig(error_model=NoErrorModel())
        )
        return HeliosConfig(system_name=device, emulator_config=emulator)
    raise SystemExit(f"Unknown aqora.config_class: {cls!r}")


class Campaign:
    """Submit, track and fetch emulator jobs."""

    def __init__(self, runs, cfg, results_csv: Path, log_csv: Path):
        self.runs, self.cfg = runs, cfg
        self.results_csv, self.log_csv = results_csv, log_csv
        self.backend = build_backend_config(cfg["aqora"])  # fails before any network use
        import qnexus as qnx

        self.qnx = qnx
        self.project = qnx.projects.get_or_create(name=cfg["aqora"]["project"])

    def log(self, run: dict, status: str, **extra) -> None:
        row = {k: run[k] for k in ("run_id", "batch", "n", "d", "x")}
        append_row(
            self.log_csv, LOG_COLUMNS, {"timestamp": now(), "status": status, **row, **extra}
        )

    def latest(self) -> dict[str, dict]:
        return {r["run_id"]: r for r in read_rows(self.log_csv)}

    def done(self) -> set[str]:
        return {r["run_id"] for r in read_rows(self.results_csv)}

    def submit_pending(self, retry_failed: bool) -> None:
        done, latest = self.done(), self.latest()
        unsure = [
            r for r in self.runs
            if r["run_id"] not in done
            and latest.get(r["run_id"], {}).get("status") == "SUBMITTING"
        ]  # fmt: skip
        if unsure:
            name = latest[unsure[0]["run_id"]]["job_name"]
            raise SystemExit(
                f"Job {name!r} may or may not have been submitted. Look for it on the "
                f"platform, then add a row to {self.log_csv} for each of its run_ids: "
                "SUBMITTED with the job_id if it exists, or FAILED if it does not."
            )

        allowed = {None, "FAILED"} if retry_failed else {None}
        todo = [
            r for r in self.runs
            if r["run_id"] not in done
            and latest.get(r["run_id"], {}).get("status") in allowed
        ]  # fmt: skip
        failed = [
            r for r in self.runs
            if r["run_id"] not in done
            and latest.get(r["run_id"], {}).get("status") == "FAILED"
        ]  # fmt: skip
        if failed and not retry_failed:
            print(f"{len(failed)} failed run(s) not resubmitted; use --retry-failed")

        for batch, group in groupby(sorted(todo, key=lambda r: r["batch"]), lambda r: r["batch"]):
            self.submit_batch(batch, list(group))

    def submit_batch(self, batch: str, runs: list[dict]) -> None:
        qnx = self.qnx
        refs = [
            qnx.hugr.upload(
                hugr_package=make_task_a(r["n"], r["d"], r["x"]).compile(),
                name=program_name(r),
                project=self.project,
            )
            for r in runs
        ]
        job_name = f"taskA_batch{batch}_{now()}"
        for r in runs:
            self.log(r, "SUBMITTING", job_name=job_name)
        try:
            job = qnx.start_execute_job(
                programs=refs,
                n_shots=[self.cfg["shots"]] * len(refs),
                backend_config=self.backend,
                name=job_name,
                project=self.project,
                # TODO confirm in AQORA docs: is n_qubits needed or allowed here?
                n_qubits=[r["n"] for r in runs],
            )
        except qnx.exceptions.ResourceCreateFailed as err:  # rejected: nothing is running
            for r in runs:
                self.log(r, "FAILED", job_name=job_name, message=str(err))
            raise
        for r in runs:
            self.log(r, "SUBMITTED", job_name=job_name, job_id=str(job.id))
        print(f"submitted batch {batch}: {len(runs)} circuit(s), job {job.id}")

    def fetch(self, wait: bool) -> None:
        done, latest = self.done(), self.latest()
        jobs: dict[str, list[dict]] = {}
        for r in self.runs:
            entry = latest.get(r["run_id"])
            if r["run_id"] not in done and entry and entry["status"] == "SUBMITTED":
                jobs.setdefault(entry["job_id"], []).append(r)
        for job_id, runs in jobs.items():
            self.fetch_job(job_id, runs, wait)

    def fetch_job(self, job_id: str, runs: list[dict], wait: bool) -> None:
        qnx = self.qnx
        job = qnx.jobs.get(id=job_id)
        if wait:
            try:
                qnx.jobs.wait_for(job)
            except qnx.exceptions.JobError as err:
                print(f"job {job_id}: {err}")
        status = qnx.jobs.status(job).status.value
        if status in DEAD_STATUSES:
            for r in runs:
                self.log(r, "FAILED", job_id=job_id, message=status)
            print(f"job {job_id}: {status}")
            return
        if status != "COMPLETED":
            print(f"job {job_id}: {status}, run again later to fetch")
            return

        # Match results to runs by program name, not by position.
        by_name = {program_name(r): r for r in runs}
        for ref in qnx.jobs.results(job):
            res = ref.download_result()
            run = by_name.pop(ref.get_input().annotations.name, None)
            if run is None:
                continue
            # H-series devices may return pytket-style results, which guppy_counts
            # rejects. The job stays SUBMITTED, so it can be fetched again for free.
            row = result_row(run, self.cfg, "aqora", guppy_counts(res, run["n"]))
            append_row(self.results_csv, RESULT_COLUMNS, row)
            cost = "" if ref.cost is None else ref.cost
            self.log(run, "COMPLETED", job_id=job_id, cost=cost)
            print(f"{program_name(run)}: success={row['success']:.3f} cost={cost}")
        if by_name:
            print(f"job {job_id}: no result returned for {sorted(by_name)}")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dry-run", action="store_true", help="run on local Selene, submit nothing")
    ap.add_argument("--no-wait", action="store_true", help="do not wait for queued jobs")
    ap.add_argument("--retry-failed", action="store_true", help="resubmit failed runs")
    ap.add_argument("--config", type=Path, default=ROOT / "config/experiment.yaml")
    ap.add_argument("--jobs", type=Path, default=ROOT / "legacy/aqora_jobs.csv")
    ap.add_argument("--results-dir", type=Path, default=ROOT / "results")
    args = ap.parse_args(argv)

    cfg = yaml.safe_load((ROOT / "legacy/aqora.yaml").read_text())
    cfg |= yaml.safe_load(args.config.read_text())
    if args.dry_run:
        runs = load_runs(cfg, args.jobs, "selene_local")
        dry_run(runs, cfg, args.results_dir / "dry_run_taskA.csv")
        return
    noise = "noisy" if cfg["aqora"]["noise"] else "ideal"
    campaign = Campaign(
        load_runs(cfg, args.jobs, "aqora"),
        cfg,
        args.results_dir / f"emu_taskA_{noise}.csv",
        args.results_dir / "aqora_jobs_log.csv",
    )
    campaign.submit_pending(args.retry_failed)
    campaign.fetch(wait=not args.no_wait)


if __name__ == "__main__":
    main()
