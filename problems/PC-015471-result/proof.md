# Exact sampling below a sharp gate-local identifiability threshold for concordant circuits

A polynomial bit-cost sampler when fewer than $`D/d`$ input labels on each gate are nonsingletons, and a growing-support lower bound in the matrix-entry model. Here $`D=d^k`$ for that gate.

The sufficient promise includes $`A<D/d`$ and does not require finding the degenerate sectors. A support-count test recovers the local axes, then threshold matching recovers an exact admissible permutation. The threshold is sharp for inferring axes from the gate and input axes alone when $`D/d`$ is even. Even at $`A=0`$, unrestricted matrix-entry access for growing support has an exponential worst case in $`k`$.

## Promises and result

Take an exactly efficiently sampleable distribution on input labels, with known product axes. Gates and input rank-one projectors admit entry approximations to $`b`$ bits in time polynomial in $`b`$ and the description size. Final measurements are local in specified efficiently computable bases. Assume the promised concordance, without a sector oracle. Set $`D=d^k`$ and $`m=D/d`$ for a particular gate. Put

```math
M=\sum_{i:m_i>1}m_i .
```

If $`M<m`$ at each step, there is an exact randomized sampler of expected cost polynomial in the description length, $`n,T`$ and $`\max D`$. The polynomial even allows varying $`d`$. It suffices that $`A<m`$, equivalently $`\beta<1/[d(D-1)]`$, since $`M\le A`$. This is a per-gate restriction. For three-qubit gates it includes one arbitrary doubleton among six singletons. One-site gates can always just rotate the axes without a promise.

## Why most input columns are reliable

Write the state before a gate as a sum of the input label projectors times their conditional operators on the complement. These operators can be unnormalized. In the output the local gate columns $`v_j=G|j\rangle`$ on its support are orthonormal. Each sector span is also spanned by a subset of the true output product basis. Indeed choose a single linear functional on the complement separating all distinct conditional operators, avoiding finitely many proper hyperplanes. The resulting operator on the support has those sector spans as its distinct eigenspaces and is diagonal in the output product basis. This is an existence argument and never evaluates that functional.

Consequently $`D-M`$ columns individually equal output product vectors up to phases. Call them reliable. The others lie in the span of the remaining $`M`$ output product labels. It is immaterial which diagonalizing basis on untouched sites was retained. At one site the partially contracted state operators on it, over all functionals on its complement, form a commuting Hermitian family for real expectations. Their joint eigenspaces are intrinsic. A different diagonalization merely permutes lines or rotates inside a subspace on which every such operator is scalar. These rotations leave the state unchanged and the multiset of conditional labels unchanged up to permutation. This also justifies retaining untouched bases and using a different allowed permutation at a later step.

## Axis recovery

At each touched site, call a local line frequent if more than $`m/2`$ columns lie in that line tensored with the rest. Any true axis appears $`m`$ times before allowing for the $`M`$ unreliable slots. At most one axis can lose at least $`m/2`$ slots. Thus at least $`d-1`$ axes are frequent.

Conversely, take a line $`f`$ distinct from every true axis. It has at least two nonzero coordinates in those axes. No reliable column can count for it. Expand the remaining columns in the true product basis. A column of form $`f\otimes w`$ can use only suffix labels (the other sites) for which **all** the required first coordinates are among the $`M`$ remaining labels. There are at most $`\lfloor M/2\rfloor`$ such suffix labels. Orthogonality excludes more than that many columns. Frequent lines therefore recover the axes, with a unique orthogonal complement if one is missing.

## Stable implementation without an eigenvalue separation promise

Here are details to avoid a hidden exact-real test. Use the Frobenius norm and let $`P_j=v_jv_j^\dagger`$. Suppose approximations have error at most $`e`$ in that norm, including rounding. For each column and each site take the partial trace and the line of its longest matrix column as a candidate. The partial-trace error is at most $`\sqrt D e`$. For a reliable column the exact reduced projector has some column of length at least $`1/\sqrt d`$. Elementary normalization therefore gives a candidate projector within $`8D e`$ of its true axis for $`e`$ sufficiently small. Projectors on nonzero rational vectors can use outer products divided by squared lengths. Discard a zero matrix.

Count column $`j`$ for candidate projector $`F=ff^\dagger`$ if

```math
\|[(I-F)\otimes I]\widetilde P_j\|_F\le \tau,\qquad \tau=16D e.
```

This matrix residual controls the **amplitude** outside the proposed line. It avoids a square-root loss per gate. Every reliable occurrence of the corresponding axis passes for its good candidate. Every passing column has true vector residual at most $`u=\tau+e`$.

To see soundness, suppose the sine distance $`a=\sqrt{1-\max_i|\langle i|f\rangle|^2}`$ to the nearest true axis exceeds $`4\sqrt D\,u`$. No reliable column passes. In a suffix block with only one remaining slot any allowed vector has squared residual at least $`a^2`$ times its squared norm there. Thus a passing column has total squared norm at most $`u^2/a^2`$ on all such blocks. The other blocks that can occur have at least two remaining slots, with at most $`M/2`$ such suffixes. The projection onto $`f`$ tensored with these latter suffixes captures at least $`1-u^2-u^2/a^2>1-1/(2D)`$ of each passing column for small $`e`$. Bessel's inequality precludes more than $`m/2`$ passes since

```math
(\lfloor m/2\rfloor+1)(1-1/(2D))>M/2 .
```

Therefore every accepted projector is within $`4\sqrt{2D}\,u`$ in Frobenius norm of a true line. Merge at distance $`1/2`$ when this error is below $`1/10`$. Different true lines are separated by $`\sqrt2`$. If one is missing, subtract the known projectors from the identity. This loses at most a factor $`d`$ in error.

Only a polynomial error multiplier occurs each step. For clarity, if entering local errors are at most $`\xi`$, tensor products of $`k`$ projectors incur at most $`2k\xi`$ by telescoping for $`k\xi\le1/2`$. Gate operator-norm error at most $`\xi`$ and arithmetic error at most $`\xi`$ permit $`e=16D\xi`$ after conjugation. The preceding estimates, including the missing line, are covered by a factor $`10^6D^6`$ per step. One may budget with $`D_{\max}`$ throughout and start $`O(T\log(2D_{\max}))`$ extra bits below the final desired error, keeping every intermediate matrix error below $`10^{-6}D_{\max}^{-6}`$. Squared norms and counts use rational comparisons on rounded matrices. Retain a fixed dyadic precision with guard bits for polynomially many scalar operations per step. The only normalization used for reliable candidates divides by a squared length bounded below by $`1/(4d)`$. Even an unreliable nonzero rounded vector has polynomial bit length and can be normalized as a rational projector before comparison.

## Recovering an exact permutation and sampling

Let $`R_z`$ be the output product projectors on the touched sites. The matrix $`T_{zj}=\mathrm{tr}(R_z P_j)`$ is doubly stochastic. Any positive entry connects labels in the same sector by the eigenspace argument. Estimate each entry to absolute error $`1/(4D^2)`$ by the preceding precision budget. Keep edges with estimate at least $`1/(2D^2)`$. Every retained entry is positive. If some set of columns has fewer neighboring rows than its cardinality, at least one unit of its true mass must lie outside those rows. Yet all discarded entries together carry at most $`3/4`$. Hall's theorem supplies a perfect matching by a polynomial bipartite matching algorithm. It is an exact valid permutation. Neither distinguishing exact zeros nor computing the joint input probabilities is necessary.

Sample an input label and perform the permutations on its touched coordinates. Inductively this gives exactly the correct label law because the weights at fixed outside label are constant within each matched sector. For the final local measurements use the conditional Born probabilities in the recovered lines. To sample exactly, draw uniform binary fractions and refine dyadic probability intervals as needed. Retain the coarse labeling and the matchings already chosen. Higher precision reruns can align the same true axes by nearest coarse line at each step, using the $`\sqrt2`$ separation. They need not choose new matchings. With $`b`$ bits of cumulative probability accuracy the chance of being within a constant times $`2^{-b}`$ of any of the local decision boundaries is $`O(nd\,2^{-b})`$. The geometric tail and polynomial refinement cost give polynomial expected time. A specified total variation precision can instead use a deterministic bit cap.

## Sharpness of the local information threshold

Suppose $`m`$ is even, $`d\ge2`$. Control on the $`m`$ suffix labels. On exactly half, apply a fixed nontrivial rotation of the first two levels at the first site, leaving the others unchanged. On the rest use identity. For a first input make the two affected labels equal in each rotated context and all other probabilities distinct from each other and from these pair weights. The output axes on the first two levels are forced to be the original ones by the unrotated contexts. For a second input put equalities only in the unrotated contexts. Now the rotated axes are forced. Both inputs are concordant before and after, both have $`M=A=m`$, and both use the same gate and the same incoming axes. Choose positive distinct weights for the specified classes and normalize. The incompatible axes show that no rule using only those local data can always choose a correct basis at equality. A sampler allowed to use the input distribution may still succeed.

## Growing support and the representation of a gate

For an unrestricted dense gate accessed by individual matrix entries, there is no polynomial in $`n,T,A_{\max}`$ alone even for a single permutation gate on $`k=n`$ sites. Give label zero probability at least $`15/16`$ by mixing a point mass with weight $`15/16`$ and the law of the maximum of two independent uniform labels with weight $`1/16`$. The latter has strictly increasing weights $`(2j+1)/D^2`$, so $`A=0`$. To obtain $`A=2`$ for $`D\ge4`$ one may instead average just the two weights at labels one and two by a random swap. Both inputs are exactly easy to sample.

For a uniformly random permutation matrix, fix a classical algorithm's coins. Until the first one is found, the algorithm follows its all-zero answer path. The probability of encountering a one in its first $`Q`$ queries is at most $`Q/D`$ by the union bound on this fixed path. On the no-hit path its guess equals the image of zero with unconditional probability at most $`1/D`$. Any sampler within total variation $`1/4`$ must output that image with probability at least $`11/16`$. Hence $`\Omega(D)`$ queries are necessary. Truncating at a constant multiple of the mean by Markov's inequality yields the same order for expected cost.

This is an input-access lower bound. It does not apply to a succinct permutation circuit or a column-sampling oracle. Conversely the positive result costs polynomial time in $`n,T`$ when $`D`$ is polynomial in $`n,T`$ and the per-gate promise holds. Resolving the general high-ambiguity problem for bounded support still requires a way around the missing contextual information, or a sampling hardness argument.

## Context and sources

Cable and Browne developed the LBF approach. Das et al. analyze LBF failure and basis ambiguity in arXiv:2510.03225. I use the singleton columns left intact even when LBF can fail, with Bessel's inequality for outlier rejection and a Hall margin for exact simulation. The entry-query obstruction specifies an input-size issue in interpreting Remark 3.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15471) · [arXiv 2510.03225](https://arxiv.org/abs/2510.03225) · [arXiv 1507.07196](https://arxiv.org/abs/1507.07196) · [arXiv 1006.4402](https://arxiv.org/abs/1006.4402)
