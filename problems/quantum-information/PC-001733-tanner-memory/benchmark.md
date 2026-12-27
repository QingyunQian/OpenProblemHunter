# Comparison protocol

Exploratory finite-size memory test for PC-1733. The code parameters, edge schedules and single-fault checks were explored before the paired experiment. The rules below fix the paired workload, baseline, window and decoder before comparing circuit failure probabilities. No claim of a preregistered search or optimized baseline is made.

## Families and selection

Use the balanced small-quotient Tanner construction in [tanner.md](tanner.md) with the first nontrivial congruence image. Use the square toric hypergraph product of two cycle incidence matrices, for all odd side lengths $d\ge3$, starting at its first member. The instance choices on both sides use the smallest allowed parameter. Match their logical widths at the least common multiple using independent copies. The comparison window is these initial members only. This tests two specified implementations. Finite-size behavior of the full families is not inferred from the comparison.

## Work and failure metric

Start with an ideal encoded string of unknown signs in a common logical X or Z eigenbasis. Wait the same number of physical ticks, the least common multiple of the two full syndrome periods, executing whole periods back to back. Destructively measure all data in the chosen basis in one more tick. Compare the probability of **any** wrong sign or a declared failure in the entire register, for both bases, with a target of $10^{-3}$ per experiment. Use $p=10^{-6},3\cdot10^{-6},10^{-5},3\cdot10^{-5},10^{-4}$. These are memory and final readout experiments. State injection, encoding, non-Clifford operations and a universal gate workload are outside the test.

## Common hardware and decoder

Every data to ancilla pair may interact directly. There is no routing. Run all X checks in parallel, then all Z checks. Each sector takes a preparation tick, a sequence of disjoint CNOT layers, and one measurement tick. Reuse the ancillas in the next sector. Charge all occupied qubits through the final tick and all idles. Measurements and preparation each have independent flip probability $p$. Each idle and CNOT is followed independently with probability $p$ by a uniform nonidentity Pauli on its one or two wires. Classical processing is ideal and offline.

For a Z readout, use successive differences of the noisy Z checks, starting from zero syndrome, including the final syndrome of the measured string. A single physical fault has a signature in these differences and a data effect modulo X checks. Use a table obtained by enumerating single faults. Split the nonzero differences into maximal consecutive runs. Decode runs separately using the table, declaring failure on an unknown run. Add the corrections modulo two and read out the logical signs. Use the dual convention for X readout. Require a consistent table, including for the empty signature. Count zero, one and two faults exactly per independent block. Give bounds for the rest of the binomial tail, then combine independent blocks. Use the same rule for both sides.
