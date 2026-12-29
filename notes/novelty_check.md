# Novelty check for the d* model (task 4.6)

Searched on 29 December 2026: Consensus (3 searches), web search, arXiv listing pages, and the reference lists of the closest papers. The arXiv API refused our queries (rate limit), so the arXiv listing was checked only through its search pages.

## Verdict

**The formula is not new enough to be the main claim.** Its two ingredients are published, and a general gate-pruning rule from 2026 reduces to it. What we can claim is the angle-dependent rule applied to the QFT degree, the adder constant, and the tests with predictions fixed in advance. One close paper is still unread (see below).

## What is already published

| Part of our model | Earlier work | How close |
|---|---|---|
| Noise gives the AQFT an optimal degree | Barenco et al. 1996; Basili et al. 2025 | Same idea, no formula for d*(eps) |
| Truncation loss falls as 4^-d | Nam and Bluemel 2013, Eq. 96: pi^2/(12 ln 2) 4^-b per qubit | **Identical.** Their bandwidth is b = d - 1, so the loss is pi^2/3 4^-d per qubit, and one more degree recovers pi^2/4 4^-d, our term |
| Truncation can lose to gate noise | Nam and Bluemel 2013, Sec. VII | A remark, not worked out |
| Drop a rotation if omitting it costs less than running it | Escofet et al., arXiv:2601.13322 and 2610.00669 | **Reduces to our rule.** They compare cos^2(theta/2) with routing cost. With the cost of one native gate instead, the bound gives the same d* as `d_model_angle` in over 99.9% of 4000 errors from 1e-5 to 3e-2, for each of b = 1, 0.241, 0.05, 0 (n = 24) |
| Best degree does not grow with n | Agrawal et al. 2025 (noisy qudit adder); PFA-TQFT | Agrawal: numerical, truncates the addition step. They report no optimum when the QFT itself is banded; we find one, with a different noise model and score |
| Truncation errors partly cancel in the adder | White et al. 2023, PRA 108, 052608 | They derive the average noiseless loss with transforms and additions truncated. We truncate only the transforms and balance the loss against gate error |
| H-series gate error falls with the angle | Quantinuum emulator documentation | We use their formula |

## What we did not find elsewhere

1. A rule for d* with an angle-dependent gate error, and the change of slope from 1/2 to 1 as b goes to 0. Our b = 0 run was inconclusive, so call this limit derived, not confirmed.
2. The noisy balance for the adder, c = 16, when only the transforms are truncated. The cancellation behind it is known (White et al.).
3. A test with predictions committed before the runs, on three tasks, against both published heuristics.
4. The reason PFA-TQFT is too high: its bound is linear in the omitted angle, the average loss is quadratic, and its rule compares an angle with a probability.

"Not found" means not found in this search. Write "to our knowledge".

## Must read before submission

**Nam and Bluemel, Phys. Rev. A 92, 042301 (2015).** Nam, Su and Maslov (2020) cite it as "a study of the optimal level of the approximation of the AQFT in the presence of certain errors". That is our question. We found no open copy and read only the abstract. The abstract covers defective gates and the adder. Get it through the university library, or from Nam's thesis (Wesleyan 2016, doi:10.14418/wes01.3.59). If it has a formula for the best bandwidth against error size, change claim 1.

White et al. 2023 was only searched, not read in full. Check its average-loss formula against claim 2.

## Do not claim

- That we discovered the trade-off, the quadratic loss, or that the optimum hardly depends on n.
- That d* does not depend on n: the fit allows a weak dependence.
- Anything about H2 hardware or its emulator.
