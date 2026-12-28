# Proof checks

1. **Order of optimization.** Every use of a maximizing witness is at fixed $`S`$ before observing the sample. Only this order permits the relabeling challenge. The state output by search may depend on its sample. The walk-effect estimate (1) is used with a different, independent graph.
2. **Actual graph promise.** The block matching is auxiliary. A distinction based solely on a union of many disconnected blocks would leave a gap in the promise. Two loop endpoints in each connected block suffice to join the selected blocks while retaining a symmetric involution at every color. Edges joining the blocks remain invisible in polynomial query average because the endpoints are randomized conditional on the old graph.
3. **Pointwise mean sensitivity.** A norm hybrid alone would lose a square root of $`L`$. The amplitude projected onto the reference accepting branch has a second small factor supplied by the backward vectors. The variance estimate uses the positive direction only, since optimization is controlled by the witness at the higher endpoint.
4. **Worst-case advice.** A single pair of labels and a flag suffice. Under reversed order the transposition includes a random exchange in addition to the special one. Bounding that extra exchange uses a fixed input and the absolute probability bound. The order-prediction experiment hides its pairing from the observer except for the two challenge labels.
5. **Conditioned entropy.** Size conditioning can correlate all hidden bits. The chain rule charges its full cost and also the cost of any tail event on $`S`$. Conditional subadditivity needs no independence after conditioning. Public data contain the matching blocks, never the set of chosen names.
6. **All descriptions at once.** The moments can be taken of order greater than the bit length. The common table is legal, including at equality of a promised threshold, and acts exactly on a coherent query register. The proof does not try to approximate a discontinuous oracle by estimating answers on average.
7. **Exact-size coupling.** The binomial size is corrected by moves selected independently of assignments given the original sides. Uniform injections on the retained labels extend to uniform injections. The largest number of moved labels used in the estimate is $`N^{3/5}`$, below the free capacity of order $`N^{7/10}`$ per block. Insertion as well as deletion can change an answer.
8. **Scope of external graph bound.** The fresh-draw argument is self-contained apart from standard facts and the existence of expanders. For the extra same-draw assertion, the unconditioned experiment has $`M=(1+N^{-1/10})N`$, $`R=N^{1/5}<N^{1/4}`$ with even block size and integer divisibility as required. No decision query depends on the test graph after the common table is fixed.

## Checks for [the equal-block version](balanced.md)

* All labels have a slot. The two cyclic joins preserve the involution on every color, and only two vertices per block change their color-one responses. The probability estimate conditions on the full reference graph and uses cuts still independent of it.
* A graph hybrid with an exchange-dependent final test could invalidate the reverse-vector estimate. The search proof retains the original projector for that term and handles the projector times state change by a separate trace-norm bound.
* The auxiliary observer compares to the original target using one copy in a swap test. This charges another $`n`$ qubits in the entropy estimate. It does not grant the actual reduction access to the target.
* The identity upper bound on the advice density matrix works even if the optimum state depends on the selected blocks. Only the identity input to the channel is held independent in the mean bound.
* The union over descriptions is performed for a common, instance-independent decision table before choosing the hidden component. Simultaneous legality is imposed on that same choice. Off-promise answers need only be consistent, and every later stage retains the earlier table entries.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
