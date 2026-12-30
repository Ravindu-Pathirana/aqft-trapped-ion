# Threshold sweep and strong B/C test, written before running (tasks 4.4 and 4.5)

The model is the one in `notes/dstar_model_preregistration.md`, unchanged. The rules are in `src/dstar_rules.py`.

## What was already known

- Task A was measured at 1e-4, 3e-4, 1e-3, 3e-3 and 1e-2 (`results/local_sweep_eps.csv`). The errors in the threshold grid are new, but the 20 inputs per n are the same.
- Tasks B and C were measured with 5 inputs x 1000 shots at the same n and eps2q as the strong test. Those d* values were seen, so the strong test is not fully blind. Its inputs and shots are new, apart from any input that both draws happen to share.

## Threshold sweep (task 4.4)

Predictions: `results/threshold_predictions.csv`. Code: `src/threshold_sweep.py`.

- Closed form: d* switches from k+1 to k at eps_k = pi^2 / (4 * 4^k).
- The model's own curves, for the inputs used: `eps_flip_curves`. Averaged over many inputs, the truncation gain per gate is about 0.88 of the closed form's, which would put the flip about 12% below eps_k. With our 20 inputs, the choice of inputs matters as much: the predicted flip is 19 to 25% below eps_k at n = 12, but 3 to 8% above it at n = 16 and 1 to 3% above it at n = 20. These per-n values are the prediction, not the 12%.
- Measured flip: where the mean success of degree k overtakes that of k+1, interpolated in log(eps). We report whether eps_k and `eps_flip_curves` lie inside the 95% bootstrap interval, for every (k, n) and for the geometric mean over n.
- Noise: `h2_like_noise` with SPAM = 0 and the usual one-qubit error of 3e-5.

## Strong B/C test (task 4.5)

Predictions: `results/dstar_model_predictions_BC_strong.csv`. Code: `src/strong_test.py`. 20 inputs x 10,000 shots, Task B n = 4, 6, 8, Task C n = 6, 8, 10, eps2q = 1e-3 and 1e-2: 6 cells per task.

The criteria are those of the first test, for each task separately:

1. The model's d* (`d_model`) lies inside the measured 95% interval in at least 80% of cells. With 6 cells this means at least 5.
2. The model's mean |d* error| is smaller than that of both Basili (floor(log2 n)) and PFA (floor(log2(2 pi / eps))).
3. Task B only: the closed form (`d_closed`) lies inside the interval in at least 80% of cells.

The exact-match rate and mean |error| are reported for all three rules.

## Addendum, 29 December 2026: superseded before running

Neither test above was run. The main model changed to an angle-dependent two-qubit error, so `src/angle_sweep.py` replaces the threshold sweep (its b = 1 case covers the same jumps) and `src/angle_test_bc.py` replaces the strong B/C test. The text above is unchanged.

## Addendum, 30 December 2026: files moved

The code and predictions are now in `legacy/`, unchanged in content apart from paths in the code: `legacy/threshold_sweep.py`, `legacy/strong_test.py`, `legacy/results/threshold_predictions.csv` and `legacy/results/dstar_model_predictions_BC_strong.csv`. The paths in the text above are the original ones.
