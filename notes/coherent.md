# Coherent versus random two-qubit errors (tasks 3.6 and 5.6)

Local simulation of Task A, n = 4 to 20, 20 inputs, 100,000 shots. Both models have the same average two-qubit infidelity, single-qubit noise and SPAM. In the coherent model, every two-qubit gate is followed by the same small RZZ rotation, in one direction (+) or the other (-).

**Finding.** The optimal degree hardly depends on the kind of error. At an infidelity of 1e-3, d* is 5 or 6 for every n from 8 to 20 under coherent errors, and 6 under random errors. At 1e-2, it is 4 or 5 under both. Truncation still helps: at n = 20 and 1e-3, it gains 13 to 14 points with coherent errors and 8 points with random ones. The 95% intervals for that gain overlap (6 to 24 points against 7.8 to 8.2), so a larger gain is not established.

**Main difference.** Coherent errors depend strongly on the input x, because the direction of each phase error is set by the bits of x. Intervals over 20 inputs are therefore much wider than for random errors. With the 5 inputs of the standard protocol they would be wider still.

**Not covered.** Any mix of coherent and random errors, and Quantinuum's own noise model: the emulator was not used (`notes/scope_change.md`).

Data: `results/local_coherent.csv`, `results/coherent_table.csv`. Figure: `figures/fig_coherent.png`.
