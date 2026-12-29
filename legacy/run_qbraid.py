"""Run Task A (Qiskit circuits) on emulators through qBraid.

NOT USED IN THE FINAL STUDY. The emulator route was dropped on 27 December 2026 (see
notes/scope_change.md). Kept for the record: do not submit jobs with it.

    python legacy/run_qbraid.py --dry-run         run the jobs on local Aer, contact nothing
    python legacy/run_qbraid.py                   submit new jobs (asks first), wait, save
    python legacy/run_qbraid.py --fetch           save finished jobs, submit nothing
    python legacy/run_qbraid.py --retry-failed    also resubmit failed jobs

Only free simulators are used: if a device's price is unknown or above 0, nothing
is submitted. Safe to re-run: results/jobs_log.csv is append-only, and the last row
for a run_id is its current status:

    SUBMITTING  sent, but no job id came back, so it may or may not exist on qBraid
    SUBMITTED   the job id is known, results are pending
    COMPLETED   the result is in results/emu_taskA.csv
    FAILED      rejected, errored or cancelled; needs --retry-failed
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from collections import Counter
from pathlib import Path

import yaml
from dotenv import load_dotenv

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python legacy/run_qbraid.py" finds the src package

from legacy.job_list import JOB_COLUMNS, QBRAID_COLUMNS, load_jobs, result_row  # noqa: E402
from src.results_schema import append_row, now, read_rows  # noqa: E402
from src.run_local import run_aer  # noqa: E402
from src.tasks import task_a  # noqa: E402

LOG_COLUMNS = ["timestamp", *JOB_COLUMNS, "job_id", "status", "cost", "message"]
# The only option qBraid supports for Quantinuum, and the same for every Quantinuum
# job. 'seed' is silently ignored, so emulator shot noise is not reproducible.
QUANTINUUM_OPTIONS = {"optimisation_level": 1}
NO_ACCESS = "Quantinuum access not enabled yet. Email contact@qbraid.com."


def runtime_options(device_id: str) -> dict:
    """Options for a device. Others, such as qir-sv, reject optimisation_level."""
    return dict(QUANTINUUM_OPTIONS) if device_id.startswith("quantinuum:") else {}


def get_provider():
    """QbraidProvider using the key in .env."""
    from qbraid.runtime import QbraidProvider

    load_dotenv(ROOT / ".env")
    key = os.environ.get("QBRAID_API_KEY")
    if not key:
        raise SystemExit("QBRAID_API_KEY is missing: add it to .env")
    return QbraidProvider(api_key=key)


def why_not_free(client, device_id: str, shots: int) -> str | None:
    """Reason a job may cost credits, or None if it is confirmed free.

    Real QPUs are refused even at a listed price of 0: some partner QPUs show 0
    although they may be billed elsewhere.
    """
    device = client.get_device(device_id)
    price = device.pricing
    if device.deviceType != "SIMULATOR":
        return "not a simulator"
    if device.pricingModel != "fixed" or price is None:
        return "price unknown"
    if any((price.perTask, price.perShot, price.perMinute)):
        return (
            f"price is {price.perTask}/task, {price.perShot}/shot, {price.perMinute}/min credits"
        )
    quote = client.estimate_cost(device_id, shots=shots)
    if not quote.pricingAvailable or quote.estimatedCost is None:
        return "no cost estimate available"
    if quote.estimatedCost != 0:
        return f"estimated cost is {quote.estimatedCost} credits"
    return None


def check_devices(client, jobs: list[dict]) -> None:
    """Stop unless every device exists, is available to us and is free."""
    from qbraid_core.services.runtime import QuantumRuntimeServiceRequestError

    for device_id in sorted({j["device"] for j in jobs}):
        shots = max(j["shots"] for j in jobs if j["device"] == device_id)
        try:
            reason = why_not_free(client, device_id, shots)
        except QuantumRuntimeServiceRequestError as err:
            hint = f" {NO_ACCESS}" if device_id.startswith("quantinuum:") else ""
            raise SystemExit(f"Not submitting: {device_id} is unavailable ({err}).{hint}") from err
        if reason:
            raise SystemExit(f"Not submitting: {device_id}: {reason}. Ask before spending credits.")


def compiled_stats(qasm: str) -> tuple[int, int]:
    """(RZZ count, depth) of a compiled OpenQASM program.

    Depth counts gates and measurements, not barriers. Raises ValueError if the
    program is not flat QASM whose only two-qubit gate is RZZ.
    """
    text = re.sub(r"//[^\n]*|/\*.*?\*/", "", qasm, flags=re.S)
    text = re.sub(r"\b(gate|opaque)\b[^{;]*(\{[^}]*\}|;)", "", text)
    if "{" in text:
        raise ValueError("program has control flow")
    skip = {"openqasm", "include", "qreg", "creg", "qubit", "bit", "barrier"}
    sizes = {m[0]: int(m[1]) for m in re.findall(r"\bqreg\s+(\w+)\[(\d+)\]", text)}
    sizes |= {m[1]: int(m[0]) for m in re.findall(r"\bqubit\[(\d+)\]\s*(\w+)", text)}
    if not sizes:
        raise ValueError("no qubit register found")
    n_rzz, level = 0, Counter()
    for stmt in (s.strip() for s in text.split(";")):
        name = re.match(r"\w*", stmt)[0].lower()
        if not stmt or name in skip:
            continue
        qubits = [(r, int(i)) for r, i in re.findall(r"(\w+)\[(\d+)\]", stmt) if r in sizes]
        if not qubits:
            raise ValueError(f"cannot parse {stmt[:40]!r}")
        if len(qubits) > 1:
            if name != "rzz":
                raise ValueError(f"unexpected multi-qubit gate {name!r}")
            n_rzz += 1
        layer = 1 + max(level[q] for q in qubits)
        level.update({q: layer - level[q] for q in qubits})
    return n_rzz, max(level.values(), default=0)


def read_compiled(job) -> tuple[dict, str]:
    """(columns, reason they are blank). Never raises: these columns are optional."""
    try:
        program = job.compiled_program()
        if program is None:
            return {}, "no compiled program reported"
        n_rzz, depth = compiled_stats(program.data)
        return {"n_rzz_compiled": n_rzz, "depth_compiled": depth}, ""
    except Exception as err:  # noqa: BLE001
        return {}, f"compiled program not parsed: {type(err).__name__}: {err}"


class Runner:
    def __init__(self, provider, jobs: list[dict], results_dir: Path):
        self.provider, self.jobs = provider, jobs
        self.results_csv = results_dir / "emu_taskA.csv"
        self.log_csv = results_dir / "jobs_log.csv"
        self.latest = {r["run_id"]: r for r in read_rows(self.log_csv)}
        self.done = {r["run_id"] for r in read_rows(self.results_csv)}
        for job in jobs:  # a reused run_id would silently skip the new settings
            old = self.latest.get(job["run_id"])
            if old and any(str(job[k]) != old[k] for k in JOB_COLUMNS):
                raise SystemExit(f"{job['run_id']} was already used with other settings")

    def log(self, job: dict, status: str, **extra) -> None:
        row = {"timestamp": now(), **job, "status": status, **extra}
        append_row(self.log_csv, LOG_COLUMNS, row)
        self.latest[job["run_id"]] = {k: str(v) for k, v in row.items()}

    def with_status(self, *statuses) -> list[dict]:
        """Jobs without a result whose last logged status is one of these."""
        return [
            j for j in self.jobs
            if j["run_id"] not in self.done
            and self.latest.get(j["run_id"], {}).get("status") in statuses
        ]  # fmt: skip

    def submit(self, job: dict) -> None:
        """Submit one circuit on its own: qBraid rejects as_batch=True here."""
        from qbraid_core.services.runtime import QuantumRuntimeServiceRequestError

        run_id = job["run_id"]
        try:  # nothing is sent yet, so any error here means the job does not exist
            circuit, _ = task_a(job["n"], job["d"], job["x"])
            device = self.provider.get_device(job["device"])
            program = device.apply_runtime_profile(circuit)  # to QASM
        except Exception as err:  # noqa: BLE001
            self.log(job, "FAILED", message=f"not sent: {err}")
            print(f"{run_id}: FAILED before sending: {err}")
            return
        self.log(job, "SUBMITTING")
        try:
            remote = device.submit(
                program,
                shots=job["shots"],
                name=run_id,
                runtime_options=runtime_options(job["device"]),
            )
        except Exception as err:  # noqa: BLE001
            code = getattr(err, "status_code", None)
            rejected = isinstance(err, QuantumRuntimeServiceRequestError) and (
                code is not None and 400 <= code < 500 and code != 408
            )
            if rejected:
                self.log(job, "FAILED", message=str(err))
                print(f"{run_id}: rejected: {err}")
            else:  # the server may have created the job before the error
                self.log(job, "SUBMITTING", message=str(err))
                print(f"{run_id}: no job id came back: {err}")
            return
        self.log(job, "SUBMITTED", job_id=remote.id)
        print(f"{run_id}: submitted as {remote.id}")

    def collect(self, job: dict, timeout: int) -> None:
        """Save one job's result. On an error it stays SUBMITTED, for --fetch later."""
        from qbraid.runtime import JobStatus, QbraidJob

        run_id, job_id = job["run_id"], self.latest[job["run_id"]]["job_id"]
        try:
            remote = QbraidJob(job_id, client=self.provider.client)
            try:
                remote.wait_for_final_state(timeout=timeout)
            except TimeoutError:
                print(f"{run_id}: still {remote.status().name}, use --fetch later")
                return
            status = remote.status()
            if status != JobStatus.COMPLETED:
                message = f"{status.name}: {status.status_message}"
                self.log(job, "FAILED", job_id=job_id, message=message)
                print(f"{run_id}: {message}")
                return
            result = remote.result()
            compiled, why_blank = read_compiled(remote)
            ms = result.details["time_stamps"].executionDuration
            row = result_row(
                job, "qbraid", job["device"], result.data.get_counts(), **compiled,
                wall_time_s="" if ms is None else ms / 1000, job_id=job_id,
            )  # fmt: skip
            cost = result.details["cost"]
        except Exception as err:  # noqa: BLE001
            print(f"{run_id}: could not fetch: {type(err).__name__}: {err}")
            return
        append_row(self.results_csv, QBRAID_COLUMNS, row)
        self.done.add(run_id)
        self.log(job, "COMPLETED", job_id=job_id, cost=cost, message=why_blank)
        print(f"{run_id}: success={row['success']:.3f} cost={cost}")
        if cost:
            print(f"WARNING: {run_id} cost {cost} credits although the price was listed as 0")


def describe(jobs: list[dict]) -> str:
    devices = ", ".join(sorted({j["device"] for j in jobs}))
    return f"{len(jobs)} job(s), {sum(j['shots'] for j in jobs)} shots in total, on: {devices}"


def dry_run(jobs: list[dict], seed: int) -> None:
    print(f"DRY RUN, nothing is sent. Would submit {describe(jobs)}")
    for job in jobs:
        counts, _ = run_aer(job, seed)
        row = result_row(job, "local", "aer-noiseless", counts)
        print(
            f"{job['run_id']}: shots={job['shots']} options={runtime_options(job['device'])} "
            f"cp_gates={row['n_cp_logical']} local_success={row['success']:.3f}"
        )


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--dry-run", action="store_true", help="run on local Aer only")
    mode.add_argument("--fetch", action="store_true", help="save finished jobs, submit nothing")
    mode.add_argument("--retry-failed", action="store_true", help="also resubmit failed jobs")
    ap.add_argument("--timeout", type=int, default=600, help="seconds to wait per job")
    ap.add_argument("--config", type=Path, default=ROOT / "config/experiment.yaml")
    ap.add_argument("--jobs", type=Path, default=ROOT / "legacy/emulator_jobs.csv")
    ap.add_argument("--results-dir", type=Path, default=ROOT / "results")
    args = ap.parse_args(argv)

    jobs = load_jobs(args.jobs)
    if args.dry_run:
        dry_run(jobs, yaml.safe_load(args.config.read_text())["seed"])
        return

    provider = get_provider()
    runner = Runner(provider, jobs, args.results_dir)
    if not args.fetch:
        todo = runner.with_status(None, *(["FAILED"] if args.retry_failed else []))
        if todo:
            check_devices(provider.client, todo)
            print(f"About to submit {describe(todo)}")
            if input("Submit? (y/n) ").strip().lower() != "y":
                print("Nothing submitted.")
                return
            for job in todo:
                runner.submit(job)
        else:
            print("No new jobs to submit.")
    for job in runner.with_status("SUBMITTED"):
        runner.collect(job, 0 if args.fetch else args.timeout)

    for job in runner.with_status("SUBMITTING"):
        print(
            f"{job['run_id']}: may or may not exist on qBraid. Look for a job with this name in "
            f"your qBraid account, then add a row to {runner.log_csv.name}: SUBMITTED with its "
            "job_id, or FAILED if it is not there."
        )
    if failed := runner.with_status("FAILED"):
        print(f"{len(failed)} failed job(s); see {runner.log_csv.name}, or use --retry-failed")


if __name__ == "__main__":
    main()
