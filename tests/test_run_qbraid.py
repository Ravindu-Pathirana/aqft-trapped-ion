"""qBraid runner and local twin, against a fake provider. Nothing is submitted."""

from types import SimpleNamespace as NS

import pytest
from qbraid.runtime import JobStatus
from qbraid_core.services.runtime import QuantumRuntimeServiceRequestError as ApiError

import src.run_qbraid as rq
from src.noise import h2_like_noise
from src.results_schema import read_rows
from src.run_local import load_jobs, run_aer

H2 = "quantinuum:quantinuum:sim:h2-1le"
QASM = 'OPENQASM 2.0; include "hqslib1.inc"; qreg q[2]; creg c[2]; '


def device_info(**kw):
    price = NS(perTask=0, perShot=0, perMinute=0)
    return NS(**{"deviceType": "SIMULATOR", "pricingModel": "fixed", "pricing": price, **kw})


class FakeQbraid:
    """Provider, client and device in one. Jobs return the expected answer."""

    def __init__(self):
        self.info, self.quote = device_info(), 0
        self.sent, self.crash, self.state = [], None, JobStatus.COMPLETED
        self.client = self

    def get_device(self, device_id):
        if isinstance(self.info, Exception):
            raise self.info
        self.info.apply_runtime_profile = lambda circuit: circuit
        self.info.submit = self.submit
        return self.info

    def estimate_cost(self, device_id, shots):
        return NS(pricingAvailable=self.quote is not None, estimatedCost=self.quote)

    def submit(self, program, shots, name, runtime_options):
        if self.crash:
            raise self.crash
        self.sent.append((name, shots, runtime_options))
        return NS(id=f"job{len(self.sent)}")

    def job(self, job_id, client):
        name, shots, _ = self.sent[int(job_id[3:]) - 1]

        def wait(timeout):
            if self.state is JobStatus.RUNNING:
                raise TimeoutError

        details = {"time_stamps": NS(executionDuration=1500), "cost": 0}
        result = NS(details=details, data=NS(get_counts=lambda: {"101": shots}))
        return NS(
            wait_for_final_state=wait,
            status=lambda: self.state,
            result=lambda: result,
            compiled_program=lambda: NS(data=QASM + "rzz(0.5*pi) q[0],q[1];"),
        )


@pytest.fixture
def env(tmp_path, monkeypatch):
    fake = FakeQbraid()
    jobs = tmp_path / "jobs.csv"
    jobs.write_text(f"run_id,device,task,n,d,x,shots\na,{H2},A,3,3,5,50\nb,{H2},A,3,2,5,50\n")
    monkeypatch.setattr(rq, "get_provider", lambda: fake)
    monkeypatch.setattr("qbraid.runtime.QbraidJob", fake.job)

    def run(*flags, answer="y"):
        monkeypatch.setattr("builtins.input", lambda prompt: answer)
        rq.main(["--jobs", str(jobs), "--results-dir", str(tmp_path), *flags])
        return read_rows(tmp_path / "emu_taskA.csv")

    return NS(run=run, fake=fake, jobs=jobs, log=tmp_path / "jobs_log.csv")


def test_submits_saves_and_skips_completed(env):
    rows = env.run()
    assert [(r["run_id"], r["platform"], r["success"]) for r in rows] == [
        ("a", "qbraid", "1.0"), ("b", "qbraid", "1.0"),
    ]  # fmt: skip
    assert rows[0]["n_rzz_compiled"] == "1" and rows[0]["wall_time_s"] == "1.5"
    assert all(options == {"optimisation_level": 1} for _, _, options in env.fake.sent)
    assert len(env.run()) == 2 and len(env.fake.sent) == 2


def test_answering_no_submits_nothing(env):
    assert env.run(answer="n") == [] and env.fake.sent == [] and not env.log.exists()


@pytest.mark.parametrize(
    "info, quote",
    [
        (device_info(pricing=None), 0),
        (device_info(pricingModel="dynamic"), 0),
        (device_info(pricing=NS(perTask=0, perShot=0.1, perMinute=0)), 0),
        (device_info(deviceType="QPU"), 0),
        (device_info(), None),
        (device_info(), 3),
        (ApiError("Device not found."), 0),
    ],
)
def test_refuses_unless_confirmed_free(env, info, quote):
    env.fake.info, env.fake.quote = info, quote
    with pytest.raises(SystemExit, match="Not submitting"):
        env.run()
    assert env.fake.sent == []


def test_fetch_collects_without_submitting(env):
    assert env.run("--fetch") == [] and env.fake.sent == []
    env.fake.state = JobStatus.RUNNING
    assert env.run() == []
    assert {r["status"] for r in read_rows(env.log)} == {"SUBMITTING", "SUBMITTED"}
    env.fake.state = JobStatus.COMPLETED
    assert len(env.run("--fetch")) == 2 and len(env.fake.sent) == 2


def test_failed_jobs_are_logged_and_need_retry_flag(env):
    env.fake.state = JobStatus.FAILED
    assert env.run() == []
    assert [r["status"] for r in read_rows(env.log)][-2:] == ["FAILED", "FAILED"]
    env.fake.state = JobStatus.COMPLETED
    assert env.run() == [] and len(env.fake.sent) == 2
    assert len(env.run("--retry-failed")) == 2


def test_lost_reply_is_never_resubmitted(env, capsys):
    env.fake.crash = ConnectionError("lost connection")
    env.run()
    env.fake.crash = None
    env.run("--retry-failed")
    assert env.fake.sent == [] and "may or may not exist" in capsys.readouterr().out


def test_reused_run_id_with_new_settings_is_refused(env):
    env.run()
    env.jobs.write_text(env.jobs.read_text().replace("3,3,5,50", "3,3,5,99"))
    with pytest.raises(SystemExit, match="other settings"):
        env.run()


def test_compiled_stats():
    body = "gate foo a,b { cx a,b; } U1q(0.5,0) q[0]; barrier q[0],q[1]; rzz(0.1) q[0],q[1];"
    assert rq.compiled_stats(QASM + body + "measure q[0] -> c[0]; // end") == (1, 3)
    qasm3 = "OPENQASM 3.0; qubit[2] q; bit[2] c; rzz(0.1) q[0], q[1]; c[0] = measure q[0];"
    assert rq.compiled_stats(qasm3) == (1, 2)
    for bad in (QASM + "cx q[0],q[1];", "not a program"):
        with pytest.raises(ValueError):
            rq.compiled_stats(bad)


def test_unreadable_compiled_program_leaves_columns_blank():
    columns, why = rq.read_compiled(NS(compiled_program=lambda: None))
    assert columns == {} and why


def test_h2_like_noise_applies_to_every_cp():
    job = {"n": 8, "d": 8, "x": 5, "shots": 20000}
    counts, _ = run_aer(job, 2026, h2_like_noise())
    # 28 cp at 1e-3 and 8 readouts at 1e-3, plus tiny single-qubit terms. Some errors
    # leave the answer unchanged, so this bounds the success from both sides.
    assert 0.955 < counts["00000101"] / 20000 < 0.99


def test_example_job_list_loads():
    jobs = load_jobs(rq.ROOT / "config/emulator_jobs.csv")
    assert {(j["n"], j["d"]) for j in jobs} == {(4, 2), (4, 3), (4, 4), (8, 2), (8, 3), (8, 8)}
