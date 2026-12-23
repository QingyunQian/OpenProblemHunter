# The exact overlap exponent with a coherent joint filter on either side

[PC-90045](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90045) · [Prior result #4843](https://github.com/OpenRSI-Foundation/physics-commons/issues/4843) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/843d6e5bff331b3c1cb1a919db848a4c46eea09d/problems/PC-090045-filter-exponent)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For heterogeneous antisymmetric inputs, one joint local filter opposite rank-two product filters has the same dilute-limit overlap exponent as the two-product result in #4843. A finite-size sandwich in terms of the tilted variance also holds. Even sublinear-in-C exceptional sites per leaf preserve the exponent. Unrestricted LOCC remains open.

## Argument

Use the setting of [#1279](https://github.com/OpenRSI-Foundation/physics-commons/issues/1279) with independent antisymmetric states in dimensions $d_i$. An admissible LOCC protocol has an intermediate complete instrument, refined to local Kraus leaves, each a joint map on one party and a product of rank-at-most-two maps on the other. Sides and bases can depend on the transcript. Subsequent LOCC is unrestricted. This allows entangling filters within one party and does not require the other party always be the same one. Let F be optimal average Bell overlap for m pairs. Put $p_i=1/(d_i-1)$, $C=\sum_i p_i$, $B=\sum_i X_i$ for independent Bernoulli variables of means $p_i$, and
$$
 Z=\min_{0\le s\le1}\mathbb E 2^{s(B-m)}.
$$
At a minimizing s let V be the variance of B for the tilted law proportional to $2^{sB}$. Then
$$
 \tfrac34\,2^{-2\sqrt V} Z\ \le\ \mathbb E\min(1,2^{B-m})\ \le F\le Z.
$$
Allowing at most b unrestricted product sites per leaf changes the upper bound to at most $2^b Z$.

### Upper estimate

Extend the coherent-side argument of [#5350](https://github.com/OpenRSI-Foundation/physics-commons/issues/5350) from a single fixed qutrit species. For $0<s\le1$ set $c=2^s-1$ and $r=2(1-2^{-s})/s$. Use the pure-vector homogeneous monotone $J(D)=(\operatorname{Tr}D^{1/(1+s)})^{1+s}$ on either reduced density D. Minimizing $\operatorname{Tr}D Q^{-s}$ over full-rank density matrices Q gives J by diagonalization and scalar minimization, with singular optima taken by limits. This proves concavity and hence average monotonicity under refined LOCC by using the other party's unchanged mean marginal at each step. The final overlap is bounded by $2^{-sm}J$ by Cauchy–Schwarz in Schmidt bases and the power mean inequality. Refinement includes local discards.

On a leaf with joint effect H and product-side effects $K_i$, diagonalize the latter using the same input basis on both sides. Decompose each antisymmetric state into vectors $(|ab\rangle-|ba\rangle)/\sqrt{d_i(d_i-1)}$ indexed by unordered pairs. For each vector product choose trial Q diagonal in the orthogonal product-side outputs on surviving orientations, with local probabilities proportional to $k_b^r$ for eigenvalues $k_b$ of K. Only the diagonal of H enters this bound. For a local orientation with joint index a, the multiplier on the diagonal apart from normalization is
$$
 k_b(1+(k_a/k_b)^r)^s\le k_b+c k_a\qquad(k_b>0).
$$
Indeed $(1+x^r)^s$ is below this line of intercept one and slope c by the derivative argument of #5350. For $s<1$ the derivative first rises then falls, attaining c at one on the falling side since $2^s<1+s$. Equality of functions at zero and one proves the bound. The case s one is immediate.

Sum over b distinct from a. There is at most one charge $c k_a$ when $k_a>0$. The bound is $\operatorname{Tr}K-k_a+c k_a$. Thus the leaf sum is bounded by contracting its effect with the tensor of
$$
 T_i=\frac{I-(1-c)\mathrm{Swap}}{d_i(d_i-1)}.
$$
These operators are positive and symmetric under party exchange. At an exceptional site choose uniform probabilities on the two orientations, paying at most $2^s$ times the same positive bound. Summing by completeness gives $2^{sb}\prod_i(1+c p_i)$, since each swap has trace $d_i$. Including the target factor and minimizing gives the claimed upper estimate. At zero use the trivial probability bound.

### Matching protocol and rate

Project one side on an unordered pair of levels using all pair projectors scaled as Kraus operators by $1/\sqrt{d_i-1}$. Test the selected plane on the other side. Success has probability $p_i$ and gives one Bell pair up to local basis. With B successes discard the surplus or pad missing pairs by product inputs to achieve the middle lower bound. Divide that bound by Z. It becomes the tilted mean of $2^{\min(0,B-m)-s(B-m)}$. At an interior optimizer the tilted mean of B is m, at zero it is at least m, and at one it is at most m. In each case on the event within $2\sqrt V$ of the mean this factor is at least $2^{-2\sqrt V}$. Apply Chebyshev, treating V zero deterministically.

Since $V\le2C$, as $C\to\infty$ the two log bounds agree up to $o(C)$ even with $b=o(C)$. In the dilute limit $\sum p_i^2=o(C)$, $m/C\to R>1$, uniform expansion gives the limit of $-\log F/C$ as $\max_{0\le s\le1}(sR\ln2-2^s+1)$. This equals $R\ln R-R+1$ through two and $R\ln2-1$ above two, now without the two-sided product requirement of [#4843](https://github.com/OpenRSI-Foundation/physics-commons/issues/4843). For fixed d the restricted distillation rate is exactly $1/(d-1)$ by the same upper estimate at small s and concentration of successes.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
