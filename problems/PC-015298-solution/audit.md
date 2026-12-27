# Checks on the separation

**Direction of the hybrid.** A witness chosen for a smaller subspace is independent of the additional directions conditionally on that subspace. No claim about the larger optimum being achieved by that witness is required. This gives only one direction of the estimate, used also to bound every mean below rank $`r`$.

**Polynomial scale.** The degree bound $`2Th`$ can substantially exceed $`w`$. We truncate the rank polynomial only after bounding its values on the entire ambient integer grid. The factor $`4D^2r/N`$ is exponentially small. Interpolation of the degree-$`w+1`$ truncation therefore loses at most $`(8e)^{w+1}`$, covered by the scalar filter error. Even when $`w=0`$, the choice $`L=1`$ works. The large-rank trace needs just one high eigenvalue and the small-rank trace uses an upper bound on all eigenvalues.

**Freezing and coherent calls.** The operator at a lookup is the exact unitary for a fixed full table on that address register. Each mean in the construction is computed using those fixed gates, independent of the projector to be sampled. No conclusion of independence is needed for the simultaneous concentration events. A witness at a higher level may depend on the chosen completion. The optimal acceptance is taken after freezing, so the argument accommodates this quantifier order.

**Promises.** The separation uses the standard requirement of correctness under every extension of the lower decision promises. An existentially helpful outside-promise oracle could transmit extra information. The result does not assume a particular tie-breaking convention for the gaps. Syntactic defaults can be the same for both ranks. Identical queries to a given oracle use one entry.

**Diagonalization.** The bound on the length of subqueries is essential. Every raw oracle block in the finite recursive dependency set is fixed before moving to the next length. The union over candidates uses uniformity and countability, while the quantitative bound for each candidate is independent of its other fixed gates. No bound uniform over growing stack depths is claimed.

**Counting instance.** The count intervals are $`[0.8r,1.2r]`$ and $`[1.6r,2.4r]`$. The controlled operation is supplied as an oracle block, so there is no inference of control of an unknown unitary from a black-box uncontrolled call.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
