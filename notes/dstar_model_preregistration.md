# d* model: out-of-sample test on Tasks B and C (written before the comparison)

Written 2026-12-27, before `results/local_taskB.csv` and `results/local_taskC.csv` were compared with the model (task 4.2).

## Disclosure

- The model was built and checked on Task A only (`results/local_sweep_eps.csv`, task 4.1).
- Its one choice informed by data, alpha = 1 (every two-qubit error spoils the shot), was set on Task A.
- The d* values for Tasks B and C in `results/task_dependence.csv` had already been seen, so this test is not fully blind. To limit that, nothing in the model is changed for B or C: no parameter, no extra term. The fully blind test is task 4.5.

## Model (fixed)

For a degree d, with G(d) the number of two-qubit `cp` gates in the actual circuit and w(d) = (1 - eps2q)^G(d) the chance that no two-qubit error happens:

- Task B (success): predicted success = S0(d) * w(d), where S0 is the exact noiseless success.
- Task C (TVD): predicted output = w(d) * P_d + (1 - w(d)) * uniform, where P_d is the exact noiseless distribution of AQFT_d; predicted TVD is measured against the exact QFT distribution.

The predicted d* is the best degree under this score. One-qubit errors and SPAM are left out, as for Task A. Code: `python src/dstar_model.py predict` writes `results/dstar_model_predictions_BC.csv`.

## Closed-form expectations (interpretation, not the test)

- Task C: the same as Task A, d* = ceil(1/2 log2(pi^2 / (4 eps))), at most n. eps = 1e-3 gives 6, eps = 1e-2 gives 4.
- Task B: the adder has two transforms, so the noise cost of each extra degree doubles, and the truncation errors of the forward and inverse transforms partly cancel (phase error m(a+b) - m(b) has zero mean), which halves the truncation cost. Together these predict d*_B = ceil(1/2 log2(pi^2 / (16 eps))) = (Task A value) - 1. eps = 1e-3 gives 5, eps = 1e-2 gives 3.

## Pass criteria (fixed now)

For each task separately, over all (n, eps2q) cells in the data:

1. The model's d* lies inside the measured 95% bootstrap interval in at least 80% of cells.
2. The model's mean |d*_model - d*_measured| is smaller than that of both Basili (floor(log2 n)) and PFA (floor(log2(2 pi / eps))).
3. Task B only: the closed form (Task A value - 1) lies inside the interval in at least 80% of cells.

Caveat: these runs use 5 inputs x 1000 shots, so the intervals are wide and criterion 1 is lenient. The exact-match rate is reported alongside it. A stronger test needs more inputs and shots (task 4.5).

## Addendum, 30 December 2026: status of this test

Task 4.2 is an **out-of-sample consistency check (predictions written after the data existed)**, not a blind test or a preregistration of the runs. The B and C data were committed on 23 December (`29b4f0a`), and this note and its predictions on 27 December (`9d2bd8a`). What was fixed in advance is the comparison, not the data.

The blind test is task 4.5: predictions committed on 29 December at 00:55 (`673af1e`), results at 10:02 (`85a59d3`), UTC+5:30. It has a limit of its own: d* under uniform noise was already known at similar errors. The text above is unchanged.
