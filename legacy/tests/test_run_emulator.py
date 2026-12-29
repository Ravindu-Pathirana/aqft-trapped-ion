"""Submission and resume logic, against a fake qnexus. Nothing is submitted."""

from types import SimpleNamespace as NS

import pytest
import yaml

for package in ("guppylang", "selene_sim", "qnexus"):
    pytest.importorskip(package, reason="unused emulator route")

import legacy.run_emulator as emu
from legacy.guppy_circuits import make_task_a
from src.results_schema import read_rows


class FakeNexus:
    """Holds jobs in memory and runs the programs on local Selene."""

    class exceptions:
        class JobError(Exception): ...

        class ResourceCreateFailed(Exception): ...

    def __init__(self):
        self.store, self.status, self.crash = {}, "COMPLETED", None
        self.projects = NS(get_or_create=lambda name: name)
        self.hugr = NS(upload=lambda hugr_package, name, project: name)
        self.jobs = NS(
            get=lambda id: NS(id=id),
            wait_for=lambda job: None,
            status=lambda job: NS(status=NS(value=self.status)),
            results=self.results,
        )

    def start_execute_job(self, programs, n_shots, **kw):
        if self.crash:
            raise self.crash
        job_id = f"job{len(self.store)}"
        self.store[job_id] = list(zip(programs, n_shots))
        return NS(id=job_id)

    def results(self, job):
        out = []
        for name, shots in reversed(self.store[job.id]):  # order must not matter
            n, d, x = (int(part[1:]) for part in name.split("_")[1:])
            res = make_task_a(n, d, x).emulator(n_qubits=n).with_shots(shots).run()
            out.append(
                NS(
                    cost=1.5,
                    download_result=lambda res=res: res,
                    get_input=lambda name=name: NS(annotations=NS(name=name)),
                )
            )
        return out


@pytest.fixture
def env(tmp_path, monkeypatch):
    import sys

    cfg = {
        "seed": 2026, "shots": 50,
        "aqora": {"project": "p", "config_class": "X", "device_name": "fake", "noise": True},
    }  # fmt: skip
    (tmp_path / "c.yaml").write_text(yaml.safe_dump(cfg))
    (tmp_path / "jobs.csv").write_text("batch,n,d,x\n1,3,3,5\n1,3,2,6\n2,4,4,13\n")
    fake = FakeNexus()
    monkeypatch.setitem(sys.modules, "qnexus", fake)
    monkeypatch.setattr(emu, "build_backend_config", lambda acfg: None)

    def run(*flags):
        paths = ["--config", tmp_path / "c.yaml", "--jobs", tmp_path / "jobs.csv"]
        emu.main([*map(str, paths), "--results-dir", str(tmp_path), *flags])
        return read_rows(tmp_path / "emu_taskA_noisy.csv")

    return NS(run=run, nexus=fake)


def test_submits_one_job_per_batch_and_skips_completed(env):
    rows = env.run()
    assert len(env.nexus.store) == 2
    assert {(r["n"], r["d"], r["input"]) for r in rows} == {
        ("3", "3", "5"), ("3", "2", "6"), ("4", "4", "13"),
    }  # fmt: skip
    assert all(r["platform"] == "aqora" for r in rows)
    assert all(float(r["success"]) == 1.0 for r in rows if r["d"] == r["n"])
    assert len(env.run()) == 3 and len(env.nexus.store) == 2  # nothing resubmitted


def test_pending_jobs_are_fetched_not_resubmitted(env):
    env.nexus.status = "QUEUED"
    assert env.run("--no-wait") == []
    env.nexus.status = "COMPLETED"
    assert len(env.run()) == 3 and len(env.nexus.store) == 2


def test_failed_jobs_need_retry_flag(env):
    env.nexus.status = "ERROR"
    env.run()
    env.nexus.status = "COMPLETED"
    assert env.run() == [] and len(env.nexus.store) == 2
    assert len(env.run("--retry-failed")) == 3 and len(env.nexus.store) == 4


def test_ambiguous_submission_stops_instead_of_resubmitting(env):
    env.nexus.crash = ConnectionError("lost connection")
    with pytest.raises(ConnectionError):
        env.run()
    env.nexus.crash = None
    with pytest.raises(SystemExit, match="may or may not"):
        env.run()
    assert env.nexus.store == {}


@pytest.mark.parametrize("cls", ["QuantinuumConfig", "HeliosConfig"])
@pytest.mark.parametrize("noise", [True, False])
def test_backend_config_builds(cls, noise):
    cfg = emu.build_backend_config(
        {"config_class": cls, "device_name": "placeholder", "noise": noise}
    )
    assert type(cfg).__name__ == cls


def test_unconfirmed_config_refuses_to_submit():
    with pytest.raises(SystemExit, match="Not submitting"):
        emu.build_backend_config({"config_class": None, "device_name": None, "noise": True})
