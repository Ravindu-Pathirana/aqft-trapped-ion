import json

import numpy as np
import pytest
import yaml
from qiskit.circuit.library import RZZGate
from qiskit.quantum_info import Operator, average_gate_fidelity
from qiskit_aer.noise import depolarizing_error

import src.run_local as rl
from src.fast_task_a import counts_from_samples, sample_task_a
from src.metrics import normalised_fidelity, probs
from src.noise import depolarizing_lambda, h2_like_noise, over_rotation_angle
from src.results_schema import read_rows
from src.tasks import task_a_ideal_success


@pytest.mark.parametrize("dim, rate", [(2, 3e-5), (4, 1e-3)])
def test_lambda_gives_the_requested_infidelity(dim, rate):
    error = depolarizing_error(depolarizing_lambda(rate, dim), dim // 2)
    assert 1 - average_gate_fidelity(error.to_quantumchannel()) == pytest.approx(rate)


@pytest.mark.parametrize("rate", [1e-3, 1e-2])
def test_over_rotation_gives_the_requested_infidelity(rate):
    gate = Operator(RZZGate(over_rotation_angle(rate)))
    assert 1 - average_gate_fidelity(gate) == pytest.approx(rate)


@pytest.mark.parametrize("n, d, x", [(4, 2, 5), (6, 3, 37), (8, 8, 200), (10, 4, 777)])
def test_fast_sampler_is_exact_without_noise(n, d, x):
    shots = 200_000
    hits = np.mean(sample_task_a(n, d, x, shots, np.random.default_rng(1)) == x)
    p = task_a_ideal_success(n, d, x)
    assert abs(hits - p) < 5 * np.sqrt(p * (1 - p) / shots) + 1e-9


@pytest.mark.parametrize("over_rotation", [0, 1, -1])
@pytest.mark.parametrize("d", [2, 4])
def test_fast_sampler_matches_aer_on_every_outcome(d, over_rotation):
    """Error rates are far above H2's, so every error path is exercised."""
    n, x, shots = 4, 13, 200_000
    noise = {"eps1q": 0.04, "eps2q": 0.08, "spam": 0.03, "over_rotation": over_rotation}
    samples = sample_task_a(n, d, x, shots, np.random.default_rng(1), **noise)
    fast = counts_from_samples(samples, n)
    job = {"n": n, "d": d, "x": x, "shots": shots}
    aer, _ = rl.run_aer(job, 1, h2_like_noise(**noise))
    for key in (format(i, f"0{n}b") for i in range(2**n)):
        a, b = fast.get(key, 0), aer.get(key, 0)
        assert abs(a - b) < 5 * np.sqrt(a + b + 1), key


def test_noisy_success_near_simple_estimate():
    """(1 - eps2q)^C(n,n) (1 - spam)^n, the sanity check of task 3.2."""
    samples = sample_task_a(
        8, 8, 5, 100_000, np.random.default_rng(1), eps1q=3e-5, eps2q=1e-3, spam=1e-3
    )
    assert np.mean(samples == 5) == pytest.approx(0.999**28 * 0.999**8, rel=0.02)


def test_sweep_is_complete_reproducible_and_restart_safe(tmp_path):
    cfg = yaml.safe_load((rl.ROOT / "config/experiment.yaml").read_text())
    cfg["sweep_shots"] = 200
    (tmp_path / "c.yaml").write_text(yaml.safe_dump(cfg))

    def run(what, folder):
        flags = ["--config", tmp_path / "c.yaml", "--results-dir", tmp_path / folder]
        rl.main([what, "--n", "4", "--workers", "1", *map(str, flags)])

    run("taskA", "a")
    out = tmp_path / "a" / "local_taskA.csv"
    rows = read_rows(out)
    assert len(rows) == 3 * 5 * 2 == len({r["run_id"] for r in rows})
    assert all(float(r["success"]) == 1 for r in rows if r["d"] == "4" and r["eps2q"] == "0.0")

    lines = out.read_text().splitlines(keepends=True)
    out.write_text("".join(lines[:-7]))  # as if the run had been interrupted
    run("taskA", "a")
    again = read_rows(out)
    assert [r["counts_json"] for r in again] == [r["counts_json"] for r in rows]

    row = again[0]
    counts = json.loads(row["counts_json"])
    target = format(int(row["input"]), "04b")
    f = normalised_fidelity({target: 1.0}, probs(counts), 4)
    assert float(row["F_norm"]) == pytest.approx(f)

    run("eps", "a")
    assert len(read_rows(tmp_path / "a" / "local_sweep_eps.csv")) == 3 * 16 * 15


def test_h2_like_noise_applies_to_every_cp():
    job = {"n": 8, "d": 8, "x": 5, "shots": 20000}
    counts, _ = rl.run_aer(job, 2026, h2_like_noise())
    # 28 cp at 1e-3 and 8 readouts at 1e-3, plus tiny single-qubit terms. Some errors
    # leave the answer unchanged, so this bounds the success from both sides.
    assert 0.955 < counts["00000101"] / 20000 < 0.99
