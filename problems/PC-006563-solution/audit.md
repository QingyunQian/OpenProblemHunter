# Audit of the oracle construction

**Why give a whole row to one bit?** It provides a perfectly successful move on a one. On a zero, the next uniform column is chosen only after the row, so even an omniscient prover has first-transition probability at most $`2p`$ conditional on the history still being at zero. Reaching a winning leaf requires a first transition.

**Decoding a contradiction between copies.** Consider an earlier raw conjunction requiring different values on two active leaves of the same top bit. Such a term is skipped when finding the next query group. It might become true after editing. Under the ideal assignment at least one of those literals is false. Pointing to a literal which differs restores one pending vertex on its path. No index of that preceding term is recorded. The argument for a term killed by a constant or a completed group uses the same invariant. Temporary zero inputs let us restore a parent without changing the still encoded child subtrees.

**Why the measure cost is small.** Even if a wide term prescribes many ones, only the high-multiplicity columns are forced to one at the current edit. Lower-multiplicity columns are passed down into new edits which pay their own row factors. Each prescribed zero with a recursive edit and each stored child column can be charged to that child once. Picking a new zero row costs no row-name bits since the encoded board identifies it. The original row is found on the current satisfied term.

**Finite check.** Run `python3 -B decode6563.py`. The [output](check.txt) records 1,500 seeded round trips on height-two synthetic projections with mixed signs, both heavy and light columns, and many premature terms. Terms are generated conditionally to stress recovery. Each case is decoded from the edited boards and the record given the formula, and the full original collection is compared. This checks a mechanism, not the asymptotic probability estimates. The proof also covers several new variables in a single term and arbitrary answers.

**Depth and side information.** A batch consumes a constant number of levels depending on the polynomial clock. Width stays $`W`$ throughout. In the hint argument the Fourier bound is for every restricted circuit. Fixing the other hints in a hybrid does not require a union bound over assignments to them. The ideal uniform hints are independent of the game, which is essential when applying the game estimate.

**Validity after diagonalization.** No claim of classical hardness is conditioned on the margin event. Instead the average error on unconditioned blocks exceeds the probability of any violation. Every chosen block and every default block has the simultaneous fixed-oracle margin. Diagonalization never changes an accessible bit after freezing a machine's test. There is no promise to be checked by the decider.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
