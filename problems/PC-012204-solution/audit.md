# Dependency and parameter checks

1. The two oracle parts have disjoint prefixes. Direct bits have strictly shorter dependencies. Every raw string defines a total oracle whether or not its hidden signs are valid. This gives meaning to the answer event before any sign is chosen.
2. The universal clock is part of the padding convention. Any $`2^{n^{O(1)}}`$ computation can be represented with $`2^t`$ steps for a polynomially bounded, computable $`t`$ including overhead. The nondeterministic descriptions use a different bound, $`t`$ steps, which is also sufficient by polynomial padding.
3. Transcript formulas include both answers, not just acceptance. Negative direct literals are dualized recursively. Writing $`2^t`$ query bits, or using adaptive queries, is allowed. Squaring in the direct address is what keeps the resulting depth logarithmic in $`t`$.
4. The log circuit size and negative log probability floor are both $`2^{O(t)}`$. The switch width has the same order as an upper bound. The inverse survival loss in the level-two estimate is at most $`2^{O(t\log t)}`$, dominated by the covariance factor $`2^{-t^3/2}`$. The floor is much smaller than the guaranteed old event mass $`4^{-j}`$. The validity loss is smaller still.
5. The reader samples a single uniformly random pair in each trial. Exponentially many pairs raise the concentration of the encoding without increasing the number of trials needed to read a valid row.
6. When changing one factor the other raw rows have exactly the same marginal law under the two product measures. Direct answers and computations can change and are always recomputed as Boolean functions of the new raw data. Previously fixed computational events have not been imposed by conditional sampling. Positive mass is maintained for their conjunction, and only finite satisfiability is used in the compactness step.
7. The compactness proof alone does not require computability. All readers and reductions to padded instances are uniform polynomial-time algorithms. No unrelativized collapse is claimed.
8. In [the effective construction](effective.md), past rows are constants. Validity is checked only on a candidate row. The low-depth circuit is used solely for the answer tests after substitution. The Gaussian law is never evaluated by the procedure.
9. A candidate maximizing the approximate probability loses at most twice the deterministic absolute error, with no dependence on the number of candidates. Fixing one whole row costs one factor of four in the maintained lower bound. The validity constraint was already paid for by conditioning in the comparison lemma.
10. In the new format, $`m_t=2Ct\lceil\log_2(t+2)\rceil`$ enables exact integer tests. An address names one sign, a stored row uses $`2^{m_t+5t+1}`$ bits and a stage at most $`2^t`$ new rows. The entire table needed for a query fits the stated space. The optional extra padding increases the physical query length without increasing the row size.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
