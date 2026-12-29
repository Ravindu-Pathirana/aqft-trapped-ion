# Which published rule predicts d*? (task 5.2)

Made on 29 December 2026 with `python src/heuristics.py`, from sweeps that already existed. All data are H2-like local simulation.

## Verdict

**Neither published rule predicts d\* over this range.** They fail in opposite directions, and the cost is very different:

- **floor(log2 n) (Basili et al.) truncates too much.** It is 2 to 3 degrees too low and loses 14 to 23 points of accuracy on average.
- **floor(log2(2 pi / eps)) (PFA-TQFT) truncates too little.** It loses 0.4 to 3.6 points on average, but keeps gates that do not help. When n is small it equals the exact QFT.
- **Our model** loses less than 0.02 points on average and at most 0.29 in any setting.

If only the two published rules were available, PFA-TQFT would be the safer choice at H2-like error.

## Table

From `results/heuristic_error.csv`. "Lost" is the score at the measured d\* minus the score at the rule's degree, in points, averaged over the settings. "Extra gates" are controlled rotations compared with d\*.

| Data | Rule | Exact | In 95% interval | Mean abs. error | Lost (95% interval) | Largest loss | Extra gates |
|---|---|---|---|---|---|---|---|
| A, uniform | log2 n | 6/135 | 9/135 | 2.60 | 19.41 (17.78 to 21.28) | 42.95 | -19.1 |
| A, uniform | PFA-TQFT | 25/135 | 30/135 | 4.02 | 3.58 (3.48 to 3.68) | 18.49 | +26.4 |
| A, uniform | our model | 125/135 | 134/135 | 0.07 | 0.00 (-0.02 to 0.03) | 0.14 | -0.2 |
| A, uniform | exact QFT | 25/135 | 30/135 | 6.29 | 5.07 (4.97 to 5.17) | 32.32 | +34.9 |
| A, angle | log2 n | 0/78 | 0/78 | 2.91 | 17.03 (15.07 to 19.03) | 30.63 | -31.6 |
| A, angle | PFA-TQFT | 0/78 | 0/78 | 4.40 | 1.91 (1.84 to 1.99) | 7.54 | +33.3 |
| A, angle | our model | 71/78 | 77/78 | 0.09 | 0.01 (-0.00 to 0.01) | 0.29 | +0.2 |
| A, angle | exact QFT | 0/78 | 0/78 | 9.42 | 3.95 (3.87 to 4.02) | 21.20 | +54.8 |
| B, angle | log2 n | 0/6 | 0/6 | 2.33 | 14.36 (11.17 to 17.60) | 27.89 | -13.3 |
| B, angle | PFA-TQFT | 3/6 | 4/6 | 1.33 | 0.55 (0.43 to 0.68) | 2.61 | +5.3 |
| B, angle | our model | 6/6 | 6/6 | 0.00 | 0.00 (0.00 to 0.00) | 0.00 | +0.0 |
| B, angle | exact QFT | 3/6 | 4/6 | 1.33 | 0.55 (0.43 to 0.68) | 2.61 | +5.3 |
| C, angle | log2 n | 0/6 | 0/6 | 3.33 | 23.25 (20.10 to 26.12) | 38.48 | -13.3 |
| C, angle | PFA-TQFT | 1/6 | 4/6 | 1.83 | 0.41 (0.34 to 0.49) | 1.65 | +4.2 |
| C, angle | our model | 5/6 | 6/6 | 0.17 | 0.02 (-0.03 to 0.06) | 0.11 | -0.5 |
| C, angle | exact QFT | 1/6 | 4/6 | 2.00 | 0.44 (0.36 to 0.53) | 1.81 | +4.3 |

"A, uniform" is n = 4 to 20, five errors from 1e-4 to 1e-2 and three SPAM levels. The other groups use b = 0.241: Task A at n = 12, 16, 20 without SPAM, and the blind test on Tasks B (n = 4, 6, 8) and C (n = 6, 8, 10).

## At H2-like error

Task A, b = 0.241, eps = 1.22e-3, the simulated value closest to 1.28e-3. d\* is 7 at every size.

| n | Basili: d, lost, gates | PFA: d, lost, gates | Exact QFT: lost, gates |
|---|---|---|---|
| 12 | 3, 29.2, -30 | 12, 0.4, +15 | 0.4, +15 |
| 16 | 4, 13.2, -33 | 12, 0.8, +35 | 1.1, +45 |
| 20 | 4, 16.1, -45 | 12, 1.3, +55 | 2.3, +91 |

## Why they fail

- **log2 n does not depend on the noise.** Its loss is truncation error, so better gates do not remove it: at n = 20 it loses 18 points at eps = 1e-4 and 4 points at 1.8e-2.
- **log2 n does work at high error and large n.** With uniform error 1e-2 it equals d\* at n = 18 and 20, and is close at n = 16. That is near the 1% error Basili et al. used as a reference. It beats PFA-TQFT under uniform error from 3e-3 at n = 16 to 20 and at 1e-2 for n = 12, and with b = 0.241 only at 1.8e-2 for n = 16 and 20.
- **PFA-TQFT compares an angle with a probability.** The average loss is quadratic in the omitted angle, so the rule keeps rotations for too long (`notes/novelty_check.md`). Its loss grows with both n and eps.

## Limits

- **Fairness:** the rules were made for other goals. Basili et al. count how often the most frequent output is correct, on IBM-like noise. PFA-TQFT minimises a bound on phase estimation error. We test how well they transfer to our metrics and noise, not whether they are right in their own setting.
- log2 n is rounded down, as in all our tables. Rounding up gives 4 at n = 12 and 5 at n = 20, still below the measured 7 at H2-like error.
- The uniform model was derived after the "A, uniform" sweep was seen, so that group is not an independent test of our model. For the published rules it is a fair test. Predictions for the other groups were committed before the runs.
- Settings with the same n share inputs, and d\* is picked from the same data, so "lost" is too large by about the shot noise.
- At n = 4 and 6 the limit d <= n makes PFA-TQFT and the exact QFT equal, and often correct. The Task B and C averages therefore flatter PFA-TQFT.
- b = 0.241 and p2 = 1.28e-3 are the H2 emulator defaults of June 2024 (`notes/platform.md`).
