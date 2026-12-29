# Platform and error model

## No emulator was used

All experiments run locally, on our own laptops, with Qiskit, Qiskit Aer and our fast Task A sampler. AQORA, the Quantinuum H2 emulator and qBraid are not used. On 27 December 2026 the supervisor said that the emulator is not needed. We take published numbers from the H2 emulator data sheet, but no result comes from the emulator or from hardware. Our data are "H2-like local simulation".

This matters for the claims: the real H2 and its emulator also have memory, crosstalk, leakage and coherent errors, which our main model leaves out.

## Two-qubit error

The main model for d* uses an angle-dependent two-qubit error (decision of 29 December 2026). It follows the form given for the Quantinuum H2 emulator:

    error of RZZ(theta) = (przz_a * |theta| / pi + przz_b) * p2,    przz_power = 1

Values used in `src/dstar_rules.py`: przz_b = 0.241, p2 = 1.28e-3, and przz_a = 2 (1 - przz_b) = 1.518, so that RZZ(pi/2) has error p2.

## TODO: verify before the report

- [ ] Check przz_a, przz_b, przz_power and p2 against the data sheet, and write down its title, version and date here. The values above were given to us in the task description and have not been checked against the source.
- [x] przz_a = 2 (1 - przz_b): the page says the formula is normalised so that theta = pi/2 gives p2. With przz_power = 1 that is this relation. The page gives no numbers, so the values themselves are still unchecked.
- [x] What p2 measures: the public documentation calls it a **fault probability**, the "probability of a fault occurring during a 2-qubit gate" ([noise model page](https://docs.quantinuum.com/systems/user_guide/emulator_user_guide/noise_model.html), read 29 December 2026). Our code treats eps as an average gate infidelity r. For Pauli faults r = 4/5 of p2, so p2 = 1.28e-3 is r = 1.02e-3, and our runs at eps = 1.28e-3 have about 25% more noise than that. The predicted d* at n = 4 to 20 is the same for both values, for Tasks A, B and C. No result was changed.
- [ ] Check the sign of the angle. The same page gives separate constants for the two signs (przz_a, przz_b and przz_c, przz_d). We use one pair for both.
