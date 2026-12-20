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
---

## Citation & Contribution Reminders
- **Heuristic conflict:** Basili ($d \approx \log_2 n$) optimizes **arithmetic success rate**, whereas PFA-TQFT ($d^* = \lfloor \log_2(2\pi/\varepsilon_{2q}) \rfloor$) optimizes **QPE Total Variation Distance (TVD)**.
- **Citation warning:** The `11.4% / 1.8%` result belongs to **Coote et al. (2026)** — do **not** attribute it to Angrisani.