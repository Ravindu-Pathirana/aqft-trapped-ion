# Platform and error model

## No emulator was used

All experiments run locally, on our own laptops, with Qiskit, Qiskit Aer and our fast Task A sampler. AQORA, the Quantinuum H2 emulator and qBraid are not used. On 27 December 2026 the supervisor said that the emulator is not needed. We take published numbers from the H2 emulator data sheet, but no result comes from the emulator or from hardware. Our data are "H2-like local simulation".

This matters for the claims: the real H2 and its emulator also have memory, crosstalk, leakage and coherent errors, which our main model leaves out.

## Two-qubit error

The main model for d* uses an angle-dependent two-qubit error (decision of 29 December 2026). It follows the form given for the Quantinuum H2 emulator:

    error of RZZ(theta) = (przz_a * |theta| / pi + przz_b) * p2,    przz_power = 1

Values used in `src/dstar_rules.py`: przz_b = 0.241, p2 = 1.28e-3, and przz_a = 2 (1 - przz_b) = 1.518, so that RZZ(pi/2) has error p2.

## Checked against the sources (29 December 2026)

Source: Quantinuum, *System Model H2 Emulator Product Data Sheet*, version 1.2, 4 June 2024, Table 1 ([PDF](https://assets.website-files.com/62b9d45fb3f64842a96c9686/665f5f1f753da03b53be9da8_Quantinuum%20H2%20Emulator%20Product%20Data%20Sheet%20v1.2%204Jun24.pdf)). Found by Himaya (PR 16) and read again for task 4.6. It is a 2024 version: say so when citing the numbers.

- [x] przz_a = 1.518, przz_b = 0.241, przz_power = 1.0, p2 = 1.28e-3. All equal to ours.
- [x] Independent check of b: benchmarking on H2 gives an infidelity of (2.9(2) theta/pi + 0.46(6)) x 10^-3 (Moses et al., PRX 13, 041052, Fig. 3). The constant part is 0.46 / 1.91 = 0.24 of the error at pi/2.
- [x] przz_a = 2 (1 - przz_b): the page says the formula is normalised so that theta = pi/2 gives p2. With przz_power = 1 that is this relation.
- [x] What p2 measures: the public documentation calls it a **fault probability**, the "probability of a fault occurring during a 2-qubit gate" ([noise model page](https://docs.quantinuum.com/systems/user_guide/emulator_user_guide/noise_model.html), read 29 December 2026). Our code treats eps as an average gate infidelity r. For Pauli faults r = 4/5 of p2, so p2 = 1.28e-3 is r = 1.02e-3, and our runs at eps = 1.28e-3 have about 25% more noise than that. The predicted d* at n = 4 to 20 is the same for both values, for Tasks A, B and C. No result was changed.
- [x] Sign of the angle: the constants for the two signs are equal in the data sheet (przz_c = 1.518, przz_d = 0.241), so one pair is right.
- **Not modelled:** the spontaneous emission part of p2 is the same at every angle. The sheet lists p2_emission_ratio = 0.48 but also says emission is about ten times rarer than the depolarising error, so its size is unclear. If 0.48 of p2 did not fall with the angle, b would act like 0.61 and the predicted d* would be one lower (n >= 8 for Tasks A and C, n >= 6 for Task B). At one tenth, nothing changes. The benchmarking fit above measures the total error and supports 0.24.
