# Literature Notes (AQFT Trapped-Ion Benchmark)

## Papers - Himaya

### 1. Coppersmith (1994) — An Approximate Fourier Transform Useful in Quantum Factoring (IBM RC 19642; arXiv:quant-ph/0201067)
- **Noise model:** None. Pure mathematical truncation analysis (notes only that the rest of the system must stay coherent).
- **Metric optimized:** Phase error of each matrix entry vs. the exact transform: |ε| ≤ 2πn·2^(−m). Example: n = 500, m = 20 gives ≈ 3/1000.
- **Rule / value for $d$:** No general rule; m = 20 for n = 500 as an example. Error falls as 2^(−m) but grows linearly with n. Gate count ≈ n·m two-qubit operations instead of n(n−1)/2.
- **Method detail to copy:** Same convention as ours: m = 1 is Hadamards only, m = n is the full QFT (our d).
- **Our observation:** keeping 2πn·2^(−d) below ε needs d ≈ log₂(2πn/ε), close in form to the PFA rule ⌊log₂(2π/ε₂q)⌋.

### 2. Draper (2000) — Addition on a Quantum Computer (arXiv:quant-ph/0008033)
- **Noise model:** None of its own; no simulations. Cites Barenco et al. that under decoherence the AQFT "may in fact be more accurate than a full QFT".
- **Metric optimized:** None measured (construction paper). Addition is in Fourier space, implicitly mod 2^n; uses 2n qubits with no carry bits.
- **Rule / value for $d$:** Recommends the AQFT with cutoff "around log₂ n", depending on decoherence; approximate adder uses ~n log₂ n operations. So the log₂ n rule predates Basili.
- **Method detail to copy:** QFT on B, controlled phases from A onto B, inverse QFT on B.
- **Our deviation:** Draper truncates the addition rotations too; we keep them exact so that only the QFT/inverse-QFT degree d varies (Task B).

### 3. Basili et al. (2022 IPDPSW; extended 2025, J. Supercomputing 81:1465) — same study, arXiv:2112.09349
- **Noise model:** Qiskit (0.31) simulation with noise "reflecting" IBM superconducting devices, but no real device. Only 1q and 2q gate errors (reference 0.2% / 1.0%). No thermal relaxation, no measurement (SPAM) error, idealised all-to-all connectivity.
- **Metric optimized:** Success rate of QFT adder (n = 8) and multiplier (n = 4): % of ≥200 random instances (2048 shots each) whose most-frequent outputs are the correct ones.
- **Rule / value for $d$:** $d \approx \log_2 n$ is "a reasonable heuristic" (follows Barenco). But optimum varies with error rate and superposition order; depths 2–4 usually optimal, by small margins.
- **Method detail to copy:** Random operand sets, same set reused across the error sweep; error-rate sweep on 1q and 2q separately.
- **Differences from our study:** they use a yes/no "most frequent output" criterion, we use success probability / F_norm; they exclude SPAM, we sweep it; they never test trapped-ion-level errors (~10⁻³).
- **Depth convention:** Same as ours. Their rotation count at depth d is (2n−d)(d−1)/2, identical to our C(n,d), so depth 1 = Hadamards only and their log₂n rule maps directly onto our d. (Minor inconsistency: Table I footnotes call d = n−1 "equivalent to the full QFT", which disagrees with their own formula, where full = d = n.)

## Papers - Ravindu

### 4. Barenco et al. (1996) — Approximate Quantum Fourier Transform and Decoherence (PRA 54:139; read as arXiv:quant-ph/9601018)
- **Noise model:** Dephasing only. Each two-qubit gate adds a random Gaussian phase of width δ to its qubits. Single-qubit gates are noiseless; no SPAM error.
- **Metric optimized:** Quality factor Q: the probability of measuring an integer closest to a multiple of 2^L/r (periodicity estimation, as in Shor). Simulated with 1,000–2,000 noise realisations.
- **Rule / value for $d$:** Without noise, Q is almost flat for m > log₂L + 2. With noise the best m is below L and "near this lower bound". In their Fig. 6 (L = 16) the peak moves from about m = 6 at the weakest noise to about m = 4 at δ = 4/200 (our reading of the plot).
- **Method detail to copy:** Plot quality against degree, one curve per noise strength, and read off the peak. Our d* is defined the same way.
- **Degree convention:** Same as ours. Their gate count (2L−m)(m−1)/2 is our C(n,d).
- **Differences from our study:** They use dephasing and a different task; we use depolarising plus SPAM noise and Task A. The bound is log₂n **+ 2**, so it gives 6.3 at n = 20, not the 4.3 of the plain log₂n rule.

### 5. Balasubramaniam & Surendiran (2026) — PFA-TQFT (arXiv:2604.05456v1, preprint)
- **Noise model:** Depolarising at rate ε₂q per two-qubit gate. Single-qubit errors are neglected; coherent errors are left to future work (they expect a shift in d* of ±1–2).
- **Metric optimized:** Bound on the phase-estimation distribution, TVD ≤ π(m−d)/2^d, and RMSE of the estimated phase.
- **Rule / value for $d$:** d* = ⌊log₂(2π/ε₂q)⌋, independent of register size. Gives 12 at ε₂q = 10⁻³ (H2).
- **Where the rule comes from:** Keep a rotation while its **angle** 2π/2^d is at least ε₂q. This compares an angle with an error probability. It is not an exact minimum of their own error bound, which gives d = 11 for m = 16–30 at 10⁻³ (our calculation).
- **Method detail to copy:** Scoring phase estimation by TVD (Task C).
- **Crossover is not a circuit measurement:** The RMSE is a formula (their Eq. 5) with a noise constant calibrated at one point. Cite the crossover as a model prediction.
- **Inconsistencies in v1 (check for a newer version before citing numbers):**
  - Crossover is ≳ 2×10⁻³ in the abstract and ≳ 4×10⁻³ in the results. The proposal quotes 4×10⁻³.
  - IBM Eagle has d* = 10 in the text and 11 in Table 1.
  - The simplified gate-count formula in Theorem C.1 does not match its own sum: at m = 30, d = 11 it gives 255, while the sum, their table and our C(n,d) all give 245.

### 6. Lubinski et al. (2023) — Application-Oriented Performance Benchmarks (QED-C; IEEE TQE 4; read as arXiv:2110.03137v3)
- **Noise model:** Simulations use depolarising noise (1q 0.003, 2q 0.03) with all-to-all connectivity. Also run on real devices, including the trapped-ion Quantinuum H1.1 (2q fidelity 99.70%).
- **Metric optimized:** None; this is a benchmark suite. It defines the normalised fidelity F = max(F_raw, 0), with F_raw = (F_s − F_s,uniform)/(1 − F_s,uniform). Random output scores 0 and perfect output scores 1.
- **Rule / value for $d$:** None. Only the exact QFT is tested.
- **Method detail to copy:** Their **QFT(2)** benchmark is our Task A: prepare a Fourier state with single-qubit gates, apply the inverse QFT, expect x. They also recommend at least 1,000 shots and no discarding of bad circuits.
- **Trapped-ion detail:** On H1.1 a controlled phase can be one arbitrary-angle two-qubit gate instead of two CNOTs, which raised QFT fidelity. This supports counting one two-qubit gate per rotation in our noise model.
- **Our deviation:** We do not clip negative values to 0, so averages over runs stay unbiased (`src/metrics.py`). We add the degree d, which they do not vary.

### Added in the novelty check (task 4.6)
Details and how close each one is: `notes/novelty_check.md`.
- **Nam and Bluemel (2013)**, PRA 87, 032333: noiseless loss of the banded QFT, the same 4^-d term as ours. Their bandwidth is b = d - 1.
- **Agrawal et al. (2025)**, PRA 111, 032408: noise against banding in a QFT adder; the best order saturates with n.
- **Escofet et al. (2026)**, arXiv:2601.13322 and 2610.00669: drop a rotation when omitting it costs less than routing it.
- **Nam and Bluemel (2015)**, PRA 92, 042301: optimal AQFT level under certain errors. **Not read yet, no open copy found.**
- **White et al. (2023)**, PRA 108, 052608 (read as arXiv:2110.00217v2): average loss of a truncated Draper adder, and a design whose transforms are coarser than its addition. Our Task B is the limit of that design. Their level is N = d - 1. No balance against gate noise.
- **Bogdanov et al. (2022)**, arXiv:2201.03068: optimal AQFT depth k0 = log2(2 pi / e) for random phase errors of size e. PFA uses the same form with the error probability in place of e. Our rule for uniform error has the same slope 1/2 against error probability.
- **Yale et al. (2024)**, arXiv:2411.01094: trapped-ion compilation that drops gates below a fixed angle.

### What these papers mean for our result
- **Our measured d\* fits neither published rule** (local depolarising noise, Task A): d* = 6 at ε₂q = 10⁻³ for n = 8–20, where PFA gives 12 and log₂n gives 3–4.3. Like PFA, it depends on ε₂q and hardly on n.
- **Possible explanation (our derivation, not from a paper):** In Task A the success lost by dropping a rotation grows with the angle **squared**, not with the angle. Lowering the degree from d to d−1 costs about (2π/2^d)²/4 per qubit, and saves one gate, worth about ε₂q. Setting them equal gives **d\* ≈ ⌊log₂(π/√ε₂q)⌋**, capped at n.
- **Check against our sweep:** it equals the measured d* in 125 of 135 sweep settings (n, ε₂q, SPAM) and is never off by more than 1. The PFA rule, also capped at n, matches 25 of 135; log₂n (rounded) matches 12 of 135.
- **Caution:** We found this rule after seeing the sweep, so the sweep is not an independent test. It is derived only for Task A with depolarising noise. Tasks B and C are the real tests: see `notes/m4_angle_results.md`. The H2 emulator was not used.

---

## Citation & Contribution Reminders
- **Heuristic conflict:** Basili ($d \approx \log_2 n$) optimizes **arithmetic success rate**, whereas PFA-TQFT ($d^* = \lfloor \log_2(2\pi/\varepsilon_{2q}) \rfloor$) optimizes **QPE Total Variation Distance (TVD)**.
- **Citation warning:** The `11.4% / 1.8%` result belongs to **Coote et al. (2026)** — do **not** attribute it to Angrisani.