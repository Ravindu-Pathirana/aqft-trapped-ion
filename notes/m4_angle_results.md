# d* with an angle-dependent two-qubit error (tasks 4.3 to 4.5)

Run on 29 December 2026. All results are local simulations with our own noise model, not the H2 emulator.

## Summary

- With the H2 offset b = 0.241, d* rises by 0.516 per doubling of 1/eps (95% interval 0.499 to 0.542). That agrees with the model's 1/2 and rejects PFA's 1.
- In the blind test on Tasks B and C, the angle-dependent model gave the measured d* exactly in 11 of 12 cells and lay inside the 95% interval in all 12. It passed every criterion.
- The b = 0 case did not confirm its prediction: the slope is 0.689 (0.516 to 0.975), not about 1. It is inconclusive, because the success curves are too flat there.

## Model

Gate error of R_k: eps_k = eps (b + 2 (1 - b) 2^-k), with b = przz_b. The degree is the smallest d in 2..n-1 with pi^2 / (c 4^d) <= eps_(d+1), else n. c = 4 for Tasks A and C, 16 for Task B. b = 1 is the earlier uniform model. The data sheet values (b = 0.241, p2 = 1.28e-3) were checked afterwards: see `notes/platform.md`.

Errors where d* switches from d + 1 to d (`results/eps_jump_table.csv`):

| b | d | eps_jump_A_C | eps_jump_B |
|---|---|---|---|
| 1 | 4 | 0.009638 | 0.00241 |
| 1 | 5 | 0.00241 | 0.0006024 |
| 1 | 6 | 0.0006024 | 0.0001506 |
| 1 | 7 | 0.0001506 | 3.765e-05 |
| 1 | 8 | 3.765e-05 | 9.412e-06 |
| 0.241 | 4 | 0.03342 | 0.008354 |
| 0.241 | 5 | 0.009102 | 0.002276 |
| 0.241 | 6 | 0.002382 | 0.0005956 |
| 0.241 | 7 | 0.0006099 | 0.0001525 |
| 0.241 | 8 | 0.0001543 | 3.858e-05 |
| 0.05 | 4 | 0.08812 | 0.02203 |
| 0.05 | 5 | 0.03024 | 0.007559 |
| 0.05 | 6 | 0.00929 | 0.002322 |
| 0.05 | 7 | 0.002623 | 0.0006557 |
| 0.05 | 8 | 0.000701 | 0.0001752 |
| 0 | 4 | 0.1542 | 0.03855 |
| 0 | 5 | 0.07711 | 0.01928 |
| 0 | 6 | 0.03855 | 0.009638 |
| 0 | 7 | 0.01928 | 0.004819 |
| 0 | 8 | 0.009638 | 0.00241 |

## Predictions were committed before the runs

| File | Commit | Committed | Runs made with |
|---|---|---|---|
| `results/dstar_angle_predictions.csv` (4.4) | `09d1aca7511689953c0ff002130968393acec1a0` | 29 Dec, 00:53 | `09d1aca` |
| `results/dstar_angle_predictions_BC.csv` (4.5) | `673af1eb096c66bb97a0424ae573e26da2673013` | 29 Dec, 00:55 | `6c9fb43`, `4d0a7ae` |

The 4.5 runs started at 01:11 and their results were committed at 10:02 (`85a59d3`). Times are UTC+5:30.

Task 4.5 is the blind test. The earlier check on Tasks B and C (task 4.2) is only an out-of-sample consistency check: its data were committed on 23 December (`29b4f0a`) and its predictions on 27 December (`9d2bd8a`), after the data existed.

The model code (4.3) is commit `3cfb98ef46bb7fc64c650f3f7c53d4fe21cd65d1`.

## Task 4.4: slope and jumps, Task A

80,100 runs: b = 1, 0.241, 0.05, 0; n = 12, 16, 20; every d; 20 inputs x 100,000 shots; no SPAM. Fit: d* = a + s log2(1/eps) + c log2(n), with d* the vertex of the parabola around the peak. Intervals are 95%, from 1000 resamples of the inputs. The `model_curves` columns are the same fit on the model's own success curves.

| b | cells | s_expected | s | s_lo | s_hi | c | c_lo | c_hi | s_model_curves | c_model_curves |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 72 | 0.5 | 0.5052 | 0.4934 | 0.5139 | 0.2253 | -0.03004 | 0.5168 | 0.501 | 0.2328 |
| 0.241 | 78 | 0.5 | 0.5157 | 0.4986 | 0.5419 | 0.2636 | -0.03733 | 0.5702 | 0.5088 | 0.2542 |
| 0.05 | 75 |  | 0.588 | 0.5349 | 0.6567 | 0.233 | -0.05014 | 0.5502 | 0.5377 | 0.2913 |
| 0 | 39 | 1 | 0.6889 | 0.5157 | 0.9748 | 3.147 | 1.482 | 5.373 | 0.943 | 0.6229 |

- **c:** the closed form says 0, and 0 is inside the interval for b = 1, 0.241 and 0.05. But the estimates are 0.23 to 0.26 and the intervals are wide, and the model's own curves also give 0.23 to 0.29. So a weak dependence on n is not excluded.
- **b = 0:** s = 1 is outside the interval, and c = 0 is too. Beyond d of about 10 the success changes by 1e-5 to 3e-4 between degrees, against shot noise of 3e-5 to 3.5e-4, so shot noise often picks the best degree. A check made after seeing the result puts the same shot noise on the model's own curves: the slope then ranges from 0.60 to 1.07 and c from 0.92 to 4.35. The measured slope is inside that range and the measured c is too. This neither confirms nor rejects the model at b = 0.

Measured jumps against the formula. `measured` interpolates the first crossing, `line` is the root of a straight-line fit, and both were fixed before the run. `lo` = 0 or `hi` = inf means the interval runs off the simulated grid.

| b | d | n | eps_jump | measured | lo | hi | line | line_lo | line_hi | model_curves | ratio | line_ratio | formula_in_ci | curves_in_ci |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5 | 12 | 0.00241 | 0.001945 | 0.001659 | 0.00238 | 0.001961 | 0.001575 | 0.00244 | 0.001945 | 0.8074 | 0.8137 | no | yes |
| 1 | 5 | 16 | 0.00241 | 0.002567 | 0.002132 | 0.003071 | 0.002612 | 0.002127 | 0.003099 | 0.002606 | 1.065 | 1.084 | yes | yes |
| 1 | 5 | 20 | 0.00241 | 0.002443 | 0.002045 | 0.002978 | 0.002491 | 0.002033 | 0.002992 | 0.002468 | 1.014 | 1.034 | yes | yes |
| 1 | 5 | all | 0.00241 | 0.002302 | 0.002066 | 0.002562 | 0.002336 | 0.002075 | 0.0026 | 0.002322 | 0.9553 | 0.9696 | yes | yes |
| 1 | 6 | 12 | 0.0006024 | 0.0005159 | 0.0003696 | 0.0005686 | 0.0004817 | 0.000372 | 0.0005997 | 0.0004833 | 0.8564 | 0.7996 | no | yes |
| 1 | 6 | 16 | 0.0006024 | 0.000653 | 0.0004954 | 0.000732 | 0.0006309 | 0.0005092 | 0.0007509 | 0.0006311 | 1.084 | 1.047 | yes | yes |
| 1 | 6 | 20 | 0.0006024 | 0.0006026 | 0.0004992 | 0.0007855 | 0.0006256 | 0.0005043 | 0.0007549 | 0.0006157 | 1 | 1.038 | yes | yes |
| 1 | 6 | all | 0.0006024 | 0.0005877 | 0.0005075 | 0.0006533 | 0.000575 | 0.000502 | 0.0006456 | 0.0005727 | 0.9756 | 0.9545 | yes | yes |
| 1 | 7 | 12 | 0.0001506 | 0.0001197 | 0 | 0.0001385 | 0.000112 | 7.234e-05 | 0.0001428 | 0.0001121 | 0.7947 | 0.7437 | no | yes |
| 1 | 7 | 16 | 0.0001506 | 0.000187 | 9.941e-05 | 0.0002033 | 0.0001592 | 0.0001262 | 0.000188 | 0.0001549 | 1.241 | 1.057 | yes | yes |
| 1 | 7 | 20 | 0.0001506 | 0.000158 | 0.0001127 | 0.0001754 | 0.0001505 | 0.0001188 | 0.0001857 | 0.0001531 | 1.049 | 0.9993 | yes | yes |
| 1 | 7 | all | 0.0001506 | 0.0001524 | 0 | 0.0001634 | 0.000139 | 0.0001149 | 0.0001576 | 0.0001385 | 1.012 | 0.9228 | yes | yes |
| 0.241 | 5 | 12 | 0.009102 | 0.007381 | 0.005564 | 0.009052 | 0.007215 | 0.005745 | 0.008963 | 0.007352 | 0.8109 | 0.7926 | no | yes |
| 0.241 | 5 | 16 | 0.009102 | 0.009854 | 0.008298 | 0.01194 | 0.009919 | 0.008128 | 0.01183 | 0.00985 | 1.083 | 1.09 | yes | yes |
| 0.241 | 5 | 20 | 0.009102 | 0.009226 | 0.007548 | 0.01092 | 0.009341 | 0.007622 | 0.01127 | 0.009328 | 1.014 | 1.026 | yes | yes |
| 0.241 | 5 | all | 0.009102 | 0.008755 | 0.00769 | 0.00975 | 0.008744 | 0.007745 | 0.009733 | 0.008774 | 0.9618 | 0.9606 | yes | yes |
| 0.241 | 6 | 12 | 0.002382 | 0.002097 | 0.00156 | 0.002565 | 0.002009 | 0.001565 | 0.002431 | 0.001912 | 0.8802 | 0.8435 | yes | yes |
| 0.241 | 6 | 16 | 0.002382 | 0.002494 | 0.001901 | 0.00309 | 0.002541 | 0.002021 | 0.003045 | 0.002496 | 1.047 | 1.067 | yes | yes |
| 0.241 | 6 | 20 | 0.002382 | 0.002363 | 0.002094 | 0.003029 | 0.002466 | 0.00195 | 0.002996 | 0.002435 | 0.9918 | 1.035 | yes | yes |
| 0.241 | 6 | all | 0.002382 | 0.002312 | 0.002015 | 0.002621 | 0.002326 | 0.002028 | 0.002598 | 0.002265 | 0.9705 | 0.9766 | yes | yes |
| 0.241 | 7 | 12 | 0.0006099 | 0.0005725 | 0 | 0.000732 | 0.0005097 | 0.0004059 | 0.0006094 | 0.000454 | 0.9387 | 0.8357 | yes | yes |
| 0.241 | 7 | 16 | 0.0006099 | 0.0005796 | 0.0004947 | 0.0007599 | 0.0006305 | 0.0004832 | 0.00077 | 0.0006273 | 0.9504 | 1.034 | yes | yes |
| 0.241 | 7 | 20 | 0.0006099 | 0.0006246 | 0.0005368 | 0.000747 | 0.0006209 | 0.0004973 | 0.0007505 | 0.0006199 | 1.024 | 1.018 | yes | yes |
| 0.241 | 7 | all | 0.0006099 | 0.0005918 | 0 | 0.0006596 | 0.0005843 | 0.0005078 | 0.0006494 | 0.000561 | 0.9704 | 0.9581 | yes | yes |
| 0.05 | 5 | 12 | 0.03024 | 0.02453 | 0.01874 | 0.03028 | 0.02408 | 0.01936 | 0.02982 | 0.02445 | 0.8111 | 0.7965 | yes | yes |
| 0.05 | 5 | 16 | 0.03024 | 0.03345 | 0.02718 | 0.03854 | 0.03231 | 0.02686 | 0.03792 | 0.0328 | 1.106 | 1.068 | yes | yes |
| 0.05 | 5 | 20 | 0.03024 | 0.02948 | 0.02509 | 0.0371 | 0.03065 | 0.02543 | 0.03619 | 0.03103 | 0.9748 | 1.014 | yes | yes |
| 0.05 | 5 | all | 0.03024 | 0.02892 | 0.02572 | 0.03225 | 0.02878 | 0.02576 | 0.03193 | 0.02919 | 0.9563 | 0.9519 | yes | yes |
| 0.05 | 6 | 12 | 0.00929 | 0.00616 | 0.004754 | 0.009839 | 0.007502 | 0.005796 | 0.009125 | 0.007457 | 0.6631 | 0.8076 | yes | yes |
| 0.05 | 6 | 16 | 0.00929 | 0.009297 | 0.007183 | 0.01043 | 0.009278 | 0.007581 | 0.01089 | 0.00974 | 1.001 | 0.9987 | yes | yes |
| 0.05 | 6 | 20 | 0.00929 | 0.00936 | 0.007495 | 0.01176 | 0.009404 | 0.007442 | 0.01152 | 0.009501 | 1.008 | 1.012 | yes | yes |
| 0.05 | 6 | all | 0.00929 | 0.008123 | 0.006864 | 0.009855 | 0.008683 | 0.007597 | 0.009668 | 0.008837 | 0.8744 | 0.9346 | yes | yes |
| 0.05 | 7 | 12 | 0.002623 | 0.002432 | 0 | 0.002849 | 0.002159 | 0.001729 | 0.002537 | 0.001952 | 0.9274 | 0.823 | yes | yes |
| 0.05 | 7 | 16 | 0.002623 | 0.003172 | 0.00212 | 0.003472 | 0.002864 | 0.002407 | 0.003396 | 0.002698 | 1.21 | 1.092 | yes | yes |
| 0.05 | 7 | 20 | 0.002623 | 0.002543 | 0.002226 | 0.003141 | 0.002584 | 0.002143 | 0.00311 | 0.002666 | 0.9696 | 0.9852 | yes | yes |
| 0.05 | 7 | all | 0.002623 | 0.002697 | 0 | 0.002887 | 0.002519 | 0.002272 | 0.00279 | 0.002413 | 1.028 | 0.9603 | yes | yes |
| 0 | 5 | 12 | 0.07711 | inf | inf | inf |  |  |  |  | inf |  | no | no |
| 0 | 5 | 16 | 0.07711 | inf | inf | inf |  |  |  |  | inf |  | no | no |
| 0 | 5 | 20 | 0.07711 | inf | inf | inf |  |  |  |  | inf |  | no | no |
| 0 | 5 | all | 0.07711 | inf | inf | inf |  |  |  |  | inf |  | no | no |
| 0 | 6 | 12 | 0.03855 | 0.0305 | 0 | inf | 0.03589 | 0.02086 | 0.07605 | 0.031 | 0.7912 | 0.9308 | yes | yes |
| 0 | 6 | 16 | 0.03855 | 0.03865 | 0.02574 | inf | 0.03749 | 0.02777 | 0.05133 | 0.04053 | 1.002 | 0.9724 | yes | yes |
| 0 | 6 | 20 | 0.03855 | 0.03848 | 0.03079 | 0.0454 | 0.03746 | 0.0307 | 0.04527 | 0.03951 | 0.9982 | 0.9717 | yes | yes |
| 0 | 6 | all | 0.03855 | 0.03567 | 0 | inf | 0.03694 | 0.02988 | 0.0487 | 0.03675 | 0.9251 | 0.9581 | yes | yes |
| 0 | 7 | 12 | 0.01928 | 0.01754 | 0 | 0.01981 | 0.01594 | 0.003911 | 0.02828 | 0.01437 | 0.9099 | 0.8268 | yes | yes |
| 0 | 7 | 16 | 0.01928 | 0.01922 | 0.01564 | 0.03048 | 0.02585 | 0.02095 | 0.03399 | 0.01985 | 0.9969 | 1.341 | yes | yes |
| 0 | 7 | 20 | 0.01928 | 0.0155 | 0 | 0.03298 | 0.02218 | 0.01377 | 0.045 | 0.01961 | 0.8039 | 1.151 | yes | yes |
| 0 | 7 | all | 0.01928 | 0.01735 | 0 | 0.02221 | 0.02091 | 0.01546 | 0.03071 | 0.01775 | 0.9001 | 1.085 | yes | yes |

- For b = 0.241 the jumps averaged over n are 0.96, 0.97 and 0.97 of the formula for d = 5, 6, 7, and the formula is inside all three intervals. For d = 7 the lower limit is off the grid; the line estimate gives 0.96 with a closed interval.
- The predicted 12% shift was for an average over many inputs. With these 20 inputs, the model's curves put the n = 12 jumps lower and the n = 16 and 20 jumps slightly higher than the formula, and most measurements follow that.
- b = 0, d = 5 could not be measured, because the grid stops at eps = 0.05. The predictions said so.

### b = 0 without shot noise (added 30 December 2026)

This was done after the sweep was seen, so it is a calculation, not a blind test.

- **Why not more shots:** near the d = 12 jump the success of two neighbouring degrees differs by about 1e-6. A follow-up run at 20 inputs x 100,000 shots was designed and skipped: shot noise alone would spread its slope over 0.35 to 1.20 (`python src/b0_exact.py power`).
- **Method:** `src/exact_task_a.py` computes the Task A success exactly under the same noise model, with every number of errors. Against 14,080 runs of `results/angle_sweep.csv` (n = 12; b = 1, 0.241, 0) the difference divided by the shot noise has mean 0.01 and standard deviation 1.00.
- **Slope:** 0.948 (0.920 to 0.973) on the uncapped cells of task 4.4, and 0.946 (0.919 to 0.971) with the jumps d = 8 to 12 added. This rejects 1/2. It is close to the limit of 1 but does not include it. The model's own curves give 0.946 and 0.945.
- **Jumps:** for n = 16 and 20 and d = 6 to 11, the exact jump is 0.94 to 1.04 of pi^2 / (4 2^d). It is lower at n = 12: 0.80 at d = 6, 0.55 at d = 9. Two causes: a qubit with only m omitted rotations gains less from R_(d+1), by a factor 1 - 2^-m, and our 20 inputs. Averaged over many inputs the model curves give 0.84 and 0.71 at n = 12, and 0.81 to 0.93 at n = 16 and 20 for d = 6 to 11. So the close match at n = 16 and 20 is partly luck with the inputs.
- **n dependence:** c = 0.59 (0.07 to 1.21) on the cells of task 4.4, so at b = 0 a dependence on n is present at these sizes.
- **Post-hoc slopes of the sampled data** (`results/diag_b0_slope.csv`): 0.789 (0.567 to 1.248) without the capped cells. It moves between 0.5 and 2.0 with the cells chosen, so do not cite it as evidence.

The sampled b = 0 result above stays inconclusive. Files: `results/exact_b0_slope.csv`, `exact_b0_jumps.csv`, `exact_b0_cells.csv`; code: `python src/b0_exact.py exact`.

## Task 4.5: blind test on Tasks B and C, b = 0.241

20 inputs x 10,000 shots, one-qubit error 3e-5, SPAM 1e-3, noise by angle on every `cp`, including Task B's additions and Task C's controlled powers. Task C is scored by TVD.

| task | n | eps2q | d_star | d_lo | d_hi | angle | uniform | basili | pfa | score_d_star | score_exact |
|---|---|---|---|---|---|---|---|---|---|---|---|
| B | 4 | 0.00128 | 4 | 4 | 4 | 4 | 4 | 2 | 4 | 0.9821 | 0.9821 |
| B | 6 | 0.00128 | 6 | 5 | 6 | 6 | 5 | 2 | 6 | 0.9643 | 0.9643 |
| B | 8 | 0.00128 | 6 | 5 | 8 | 6 | 5 | 3 | 8 | 0.9463 | 0.9456 |
| B | 4 | 0.01 | 4 | 4 | 4 | 4 | 3 | 2 | 4 | 0.8892 | 0.8892 |
| B | 6 | 0.01 | 4 | 4 | 5 | 4 | 3 | 2 | 6 | 0.7974 | 0.7916 |
| B | 8 | 0.01 | 4 | 4 | 4 | 4 | 3 | 3 | 8 | 0.7114 | 0.6854 |
| C | 6 | 0.00128 | 6 | 5 | 6 | 6 | 6 | 2 | 6 | 0.02009 | 0.02009 |
| C | 8 | 0.00128 | 7 | 6 | 8 | 7 | 6 | 3 | 8 | 0.02997 | 0.0303 |
| C | 10 | 0.00128 | 7 | 6 | 10 | 7 | 6 | 3 | 10 | 0.03878 | 0.0402 |
| C | 6 | 0.01 | 5 | 5 | 6 | 5 | 4 | 2 | 6 | 0.09039 | 0.09113 |
| C | 8 | 0.01 | 6 | 5 | 6 | 5 | 4 | 3 | 8 | 0.1305 | 0.1362 |
| C | 10 | 0.01 | 5 | 5 | 6 | 5 | 4 | 3 | 9 | 0.1704 | 0.1885 |

| task | rule | cells | inside_ci | exact | mean_abs_err |
|---|---|---|---|---|---|
| B | angle | 6 | 1 | 1 | 0 |
| B | uniform | 6 | 0.5 | 0.1667 | 0.8333 |
| B | basili | 6 | 0 | 0 | 2.333 |
| B | pfa | 6 | 0.6667 | 0.5 | 1.333 |
| B | curves | 6 | 1 | 1 | 0 |
| B | closed | 6 | 1 | 1 | 0 |
| C | angle | 6 | 1 | 0.8333 | 0.1667 |
| C | uniform | 6 | 0.5 | 0.1667 | 1 |
| C | basili | 6 | 0 | 0 | 3.333 |
| C | pfa | 6 | 0.6667 | 0.1667 | 1.833 |
| C | curves | 6 | 1 | 0.8333 | 0.1667 |
| C | closed | 6 | 1 | 0.8333 | 0.1667 |

| Criterion, fixed before the run | Task B | Task C |
|---|---|---|
| 1. Inside the interval in at least 80% of cells | pass (6 of 6) | pass (6 of 6) |
| 2. Mean error below Basili and PFA | pass (0.00 against 2.33 and 1.33) | pass (0.17 against 3.33 and 1.83) |
| 3. Task B closed form inside the interval in at least 80% of cells | pass (6 of 6) | |

- **Angle against uniform model:** 11 of 12 exact against 2 of 12, and 12 of 12 inside the interval against 6 of 12. In the other 10 cells the uniform model is too low, by one degree in nine and by two in one (Task C, n = 8, eps = 1e-2).
- **The one miss:** Task C, n = 8, eps = 1e-2: measured 6, predicted 5, interval 5 to 6.
- Criterion 3 repeats criterion 1 for Task B, because the closed form is the model under test.

## Limits

- The simulation uses the same noise law that the model assumes. This tests the model's approximations, not whether H2 behaves this way.
- Not fully blind: d* of Tasks B and C under uniform noise was already known at similar errors.
- Some cells are easy: at n = 4 and 6 the cap d <= n limits what can go wrong. PFA is inside the interval in 67% of cells for this reason.
- Small sizes: B up to n = 8, C up to n = 10.

## How the runs were made

- 4.4 used the exact fast sampler, and 4.5 used Aer. One change after seeing the 4.4 data: off-grid interval limits are now written as inf. No estimate changed.
- The last 171 Task B runs (n = 8) used Aer's matrix-product-state method for speed. For 28 finished n = 8 rows, over every degree, it gave identical counts for the same seeds. This was checked before any score was looked at.
- The planned uniform-noise tests of 27 December (`notes/strong_tests_preregistration.md`) were replaced by these and never run.
