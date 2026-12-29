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
- [ ] Check that przz_a = 2 (1 - przz_b) holds for the published values. We assume it.
- [ ] Check what p2 measures. We treat it as an average gate infidelity r and use a depolarizing parameter 4r/3. If p2 is the probability of a Pauli fault, r is 4/5 of it, and every eps here shifts by that factor.
