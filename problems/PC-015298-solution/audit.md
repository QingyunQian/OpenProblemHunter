# Checks on the separation

**Direction of the hybrid.** A witness chosen for a smaller subspace is independent of the additional directions conditionally on that subspace. No claim about the larger optimum being achieved by that witness is required. This gives only one direction of the estimate, used also to bound every mean below rank $`r`$.

**Polynomial scale.** The degree bound $`2Th`$ can substantially exceed $`w`$. We truncate the rank polynomial only after bounding its values on the entire ambient integer grid. The factor $`4D^2r/N`$ is exponentially small. Interpolation of the degree-$`w+1`$ truncation therefore loses at most $`(8e)^{w+1}`$, covered by the scalar filter error. Even when $`w=0`$, the choice $`L=1`$ works. The large-rank trace needs just one high eigenvalue and the small-rank trace uses an upper bound on all eigenvalues.

**Freezing and coherent calls.** The operator at a lookup is the exact unitary for a fixed full table on that address register. Each mean in the construction is computed using those fixed gates, independent of the projector to be sampled. No conclusion of independence is needed for the simultaneous concentration events. A witness at a higher level may depend on the chosen completion. The optimal acceptance is taken after freezing, so the argument accommodates this quantifier order.

**Promises.** The separation uses the standard requirement of correctness under every extension of the lower decision promises. An existentially helpful outside-promise oracle could transmit extra information. The result does not assume a particular tie-breaking convention for the gaps. Syntactic defaults can be the same for both ranks. Identical queries to a given oracle use one entry.

**Diagonalization.** The bound on the length of subqueries is essential. Every raw oracle block in the finite recursive dependency set is fixed before moving to the next length. The union over candidates uses uniformity and countability, while the quantitative bound for each candidate is independent of its other fixed gates. [The quantitative supplement](sharp.md) permits growing finite depth subject to explicit bounds on the full recursive closure.

**Counting instance.** The count intervals are $`[0.8r,1.2r]`$ and $`[1.6r,2.4r]`$. The controlled operation is supplied as an oracle block, so there is no inference of control of an unknown unitary from a black-box uncontrolled call.

**Averaging over ranks.** In the supplement the parameters $`x/N`$ of the independent basis-vector inclusions enter after multilinearization. Thus the normalized trace is bounded at all intermediate parameters, and the law at each conditional rank is Haar. Monotonicity with the extension penalty is used before this averaging to obtain a whole upper interval as well as the lower interval.

**Sharpness.** The query lower bound is for the maximum number of direct queries to the varied block in an individual entry, under the simultaneous witness and table-size bounds. The upper bound uses just the top verifier. The constant-gap comparison makes no assertion of optimality in a vanishing gap.

**Conditioning.** In the last section of [sharp.md](sharp.md), unpromised strings could depend on remote blocks of the oracle. The necessary event itself uses only the threshold choices and acceptance probabilities of fixed computations, so the conditioning step remains finite. All claims about almost-sure failure concern countably many uniform descriptions.

**Arithmetic check.** [rankcheck.py](rankcheck.py) verifies polynomial identities and constants in finite instances using integer and fraction arithmetic. The 16-dimensional test uses a fixed basis, two reflection calls, Hadamards and the spectral polynomial $`3x^2-2x^3`$. Its output cannot test an asymptotic or a probability-one claim.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
