"""Accuracy metrics shared by every task and platform.

Counts and distributions are dicts keyed by bitstring.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np


def probs(counts: dict[str, int]) -> dict[str, float]:
    total = sum(counts.values())
    if total <= 0:
        raise ValueError("counts are empty")
    return {k: v / total for k, v in counts.items()}


def success_probability(counts: dict[str, int], target: str) -> float:
    return probs(counts).get(target, 0.0)


def hellinger_fidelity(p: dict[str, float], q: dict[str, float]) -> float:
    """(sum of sqrt(p q))^2: 1 for equal distributions, 0 for disjoint ones."""
    return float(sum(np.sqrt(v * q.get(k, 0.0)) for k, v in p.items()) ** 2)


def normalised_fidelity(p_ideal: dict[str, float], p_out: dict[str, float], n_bits: int) -> float:
    """Hellinger fidelity rescaled so uniform random output scores 0 (QED-C).

    Not clipped at 0, so averages over runs stay unbiased. Undefined when the ideal
    distribution is itself uniform.
    """
    f_uniform = sum(np.sqrt(v / 2**n_bits) for v in p_ideal.values()) ** 2
    if np.isclose(f_uniform, 1.0):
        raise ValueError("the ideal distribution is uniform")
    return float((hellinger_fidelity(p_ideal, p_out) - f_uniform) / (1 - f_uniform))


def tvd(p: dict[str, float], q: dict[str, float]) -> float:
    """Total variation distance: 0 for equal distributions, 1 for disjoint ones."""
    return 0.5 * float(sum(abs(p.get(k, 0.0) - q.get(k, 0.0)) for k in set(p) | set(q)))


def bootstrap_ci(
    counts: dict[str, int],
    metric: Callable[[dict[str, int]], float],
    n_boot: int = 1000,
    seed: int = 2026,
    alpha: float = 0.05,
) -> tuple[float, float]:
    """Percentile interval for metric(counts), from resampling the shots.

    It covers shot noise only, not the spread between inputs. If every shot gave the
    same outcome, the interval has zero width.
    """
    rng = np.random.default_rng(seed)
    keys, shots = list(counts), sum(counts.values())
    draws = rng.multinomial(shots, np.array(list(counts.values())) / shots, size=n_boot)
    values = [metric(dict(zip(keys, row.tolist()))) for row in draws]
    lo, hi = np.quantile(values, [alpha / 2, 1 - alpha / 2])
    return float(lo), float(hi)
