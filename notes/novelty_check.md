# Novelty check for the d* model (task 4.6)

Searched on 29 December 2026: Consensus (3 searches), web search, arXiv listing pages, and the reference lists of the closest papers. The arXiv API refused our queries (rate limit), so the arXiv listing was checked only through its search pages.

## Verdict

**The formula is not new enough to be the main claim.** Its two ingredients are published, and a general gate-pruning rule from 2026 reduces to it. What we can claim is the angle-dependent rule applied to the QFT degree, the adder constant, and the tests with predictions fixed in advance. One close paper is still unread (see below).

## What is already published

| Part of our model | Earlier work | How close |
|---|---|---|
| Noise gives the AQFT an optimal degree | Barenco et al. 1996; Basili et al. 2025 | Same idea, no formula for d*(eps) |
| Explicit optimal depth from the noise level | Bogdanov et al. 2022, arXiv:2201.03068, Sec. 4 | **Close.** k0 = log2(2 pi / e), with e the size of a random phase error, checked at e = 0.05 (n = 12) and e = 0.01 (n = 15). Error probability goes as e^2, so this already gives slope 1/2 for uniform error. No angle dependence, no task comparison, no intervals |
| Drop small rotations on trapped ions because they cost more than they give | Yale et al., arXiv:2411.01094 | Fixed threshold of 0.10 rad on random circuits. They say how to choose it needs more study. Only the relevant sections read |
| Truncation loss falls as 4^-d | Nam and Bluemel 2013, Eq. 96: pi^2/(12 ln 2) 4^-b per qubit | **Identical.** Their bandwidth is b = d - 1, so the loss is pi^2/3 4^-d per qubit, and one more degree recovers pi^2/4 4^-d, our term |
| Truncation can lose to gate noise | Nam and Bluemel 2013, Sec. VII | A remark, not worked out |
| Drop a rotation if omitting it costs less than running it | Escofet et al., arXiv:2601.13322 and 2610.00669 | **Reduces to our rule.** They compare cos^2(theta/2) with routing cost. With the cost of one native gate instead, the bound gives the same d* as `d_model_angle` in over 99.9% of 4000 errors from 1e-5 to 3e-2, for each of b = 1, 0.241, 0.05, 0 (n = 24) |
| Best degree does not grow with n | Agrawal et al. 2025 (noisy qudit adder); PFA-TQFT | Agrawal: numerical, truncates the addition step. They report no optimum when the QFT itself is banded; we find one, with a different noise model and score |
| Adder with transforms coarser than the addition | White et al. 2023, PRA 108, 052608 (read in full, arXiv v2) | **The circuit is theirs.** Task B is the limit of their "corrected" adder. The noise balance is not in the paper (see below) |
| H-series gate error falls with the angle | Quantinuum emulator documentation | We use their formula |

## What we did not find elsewhere

1. A rule for d* when the stochastic gate error has a constant part and a part linear in the angle, and the change of slope from 1/2 to 1 as b goes to 0. The slope 1/2 at b = 1 is not new (Bogdanov et al.). Our sampled b = 0 run was inconclusive. An exact calculation made afterwards gives a slope of 0.946 (0.919 to 0.971), so say "supported by an exact calculation", not "confirmed by a test".
2. The balance of truncation loss against gate error for the adder, c = 16. Claim only the balance: truncating the transforms more than the addition is White et al.'s design.
3. A test with predictions committed before the runs, on three tasks, against both published heuristics.
4. The reason PFA-TQFT is too high: its bound is linear in the omitted angle, the average loss is quadratic, and its rule compares an angle with a probability.

"Not found" means not found in this search. Write "to our knowledge".

## Must read before submission

**Nam and Bluemel, Phys. Rev. A 92, 042301 (2015).** Nam, Su and Maslov (2020) cite it as "a study of the optimal level of the approximation of the AQFT in the presence of certain errors". That is our question. We found no open copy and read only the abstract. The abstract covers defective gates and the adder. Get it through the university library, or from Nam's thesis (Wesleyan 2016, doi:10.14418/wes01.3.59). If it has a formula for the best bandwidth against error size, change claim 1.

Checked again on 29 December: still no open copy, and the thesis page refuses access. The abstract is about defective gates, and the 2014 paper it follows (PRA 89, 042337) uses static errors in the rotation angles. So claim 1 now names stochastic gate error with a constant and a linear part. That lowers the risk but does not remove it, because the abstract says the method works for any gate defect model.

Nam and Bluemel, Phys. Rev. A 88, 062310 (2013) and "Streamlining Shor's algorithm" (2013) remove small rotations inside Shor's arithmetic. We read only the abstracts, which describe removing gates, not balancing that against gate noise. Check them if the adder claim becomes important.

## White et al. 2023 against claim 2

Read in full on 29 December 2026 (arXiv:2110.00217v2, not the journal version). Their level N keeps angles down to pi/2^N, so **N = d - 1**.

| Adder | Average noiseless loss per qubit | Source |
|---|---|---|
| Transforms and addition both truncated | pi^2/2 4^-d | Their Eq. 18, small-angle limit, in our notation |
| Transforms truncated, addition exact (Task B) | pi^2/6 4^-d | Ours; not stated in the paper |

- **Same circuit (Sec. VI).** Their correction adds the rotation pi/2^(N+1) for each a_j = 1, then finer ones up to level N + l. These are the addition rotations that truncation removed. With all of them restored, the success formula equals our `task_b_success` to 1e-15 on 300 random cases.
- **Numerical check** (d = 6, n = 40 and 60, 1500 random pairs each; loss in units of pi^2 4^-d): 0.49 with no correction (theory 1/2), 0.25 with one level (theory 1/4, their L/2 to L/4), 0.17 with all levels (theory 1/6).
- **Their Eq. 42** covers n additions and n subtractions. Its first factor keeps falling as l grows, so it does not give our 1/6 in the limit. Do not cite it as the source of our constant.
- **No optimum under noise.** Sec. V treats random rotation-angle errors "under the assumption of no truncation". Truncation and gate error are never combined to find a best level, and there is no depolarising or angle-dependent gate error.
- **Result:** c = 16 stays, as a claim about the balance only. d* and all results are unchanged.

## Related-work table

It is in the report section (`report/dstar_model.tex`, Table "Earlier work closest to this model").

## Do not claim

- That we discovered the trade-off, the quadratic loss, the slope 1/2 for uniform error, or that the optimum hardly depends on n.
- That d* does not depend on n: the fit allows a weak dependence.
- Anything about H2 hardware or its emulator.
