import numpy as np
import pytest
from qiskit.quantum_info import hellinger_fidelity as qiskit_fidelity

from src.metrics import (
    bootstrap_ci,
    hellinger_fidelity,
    normalised_fidelity,
    probs,
    success_probability,
    tvd,
)


def test_equal_and_disjoint_distributions():
    p = {"00": 0.25, "01": 0.75}
    assert hellinger_fidelity(p, p) == pytest.approx(1) and tvd(p, p) == 0
    assert hellinger_fidelity(p, {"11": 1.0}) == 0 and tvd(p, {"11": 1.0}) == 1


def test_matches_qiskit():
    a, b = {"00": 10, "01": 70, "11": 20}, {"00": 30, "01": 50, "10": 20}
    assert hellinger_fidelity(probs(a), probs(b)) == pytest.approx(qiskit_fidelity(a, b))


def test_normalised_fidelity_scale():
    ideal = {"000": 1.0}
    uniform = {format(i, "03b"): 1 / 8 for i in range(8)}
    assert normalised_fidelity(ideal, ideal, 3) == pytest.approx(1)
    assert normalised_fidelity(ideal, uniform, 3) == pytest.approx(0)
    with pytest.raises(ValueError):
        normalised_fidelity(uniform, ideal, 3)


def test_known_answer_metrics_follow_from_success():
    counts = {"01": 80, "11": 20}
    assert success_probability(counts, "01") == 0.8
    assert tvd({"01": 1.0}, probs(counts)) == pytest.approx(0.2)
    assert hellinger_fidelity({"01": 1.0}, probs(counts)) == pytest.approx(0.8)


def test_bootstrap_matches_binomial_error():
    lo, hi = bootstrap_ci({"1": 800, "0": 200}, lambda c: success_probability(c, "1"))
    sigma = np.sqrt(0.8 * 0.2 / 1000)
    assert lo == pytest.approx(0.8 - 1.96 * sigma, abs=0.004)
    assert hi == pytest.approx(0.8 + 1.96 * sigma, abs=0.004)


def test_empty_counts_are_rejected():
    with pytest.raises(ValueError):
        probs({})
