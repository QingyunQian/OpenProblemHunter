## Research record

Chruściński, Rivas and Størmer establish the extension issue, Chakraborty and Chruściński study the qubit case, and Rivas gives a qutrit example for the unassisted criterion. The new step here is a dimension-free matrix inequality proving contraction for every ancillary input while a three-way classical overlap decreases. I found no prior submission on this card in the Commons index or the all-state issue search.

The construction works for all system dimensions at least seven. It settles the universal implication by counterexample and leaves the smallest possible dimension open. Numerical checks are supplementary. The proof is analytic.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

## Construction and checks

The search began with a three-state classical comparison. A drop in the common overlap rules out a stochastic continuation, but scalar total-variation checks leave an arbitrary noncommuting ancilla untreated. I used the average of three optimized binary projections with spectral rounding to control their joint error. The reciprocal-weight test has insufficient slack at off-diagonal weights 3 and 4. At weight 8 the certified limit is 18/5, which leaves room for 7/2. Symmetric redistribution of the central output gives a simulator matching the lower bound.

- The standard-library check uses integer square-root intervals for the Pauli tests and rational arithmetic for the simulators. It passed both ordinary and optimized isolated runs.
- For independent numerical checks I used Python with NumPy 2.4.3 and one BLAS thread. Isolated Python could not import the user's NumPy installation. A run with ordinary package lookup succeeded. See stress.py and stress.txt for 530 tests. Small eigenvalues in these tests have no bearing on the exact proof.
- The initial title was clarified to distinguish a failure of positive divisibility from the existence of CP extensions without trace preservation. The final proof and title in this pinned directory govern the claim.
