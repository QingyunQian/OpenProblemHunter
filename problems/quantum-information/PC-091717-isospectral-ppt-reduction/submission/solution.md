# PC-91717 · A quantitative reduction to nearby commuting isospectral targets with completely mixed marginals

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is entanglement cost under completely PPT-preserving operations additive for two different target states at vanishing error?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091717/)

**Partial result**

Any defect D>0 yields, for every even N, a commuting isospectral pair of trace distance at most 4/N with maximally mixed local marginals and defect at least 4D/N². Dimensions stay fixed as N grows. Consequently a uniform little-o quadratic bound near the diagonal on this restricted class in each dimension would prove full additivity.

This equivalence leaves the sign of the maximal defect open. It uses neither a catalyst nor a continuity assumption on entanglement cost. Trace distance in the bound means half the trace norm.

## Quantitative statement

Write $\Delta(x,y)=C(x)+C(y)-C(x\otimes y)$ and $d(x,y)=\|x-y\|_1/2$. In any dimensions with a defect $D=\Delta(\rho,\sigma)>0$, there are fixed enlarged local dimensions such that for every even $N\ge2$ one can find commuting isospectral states $x,y$ in those dimensions, both with completely mixed marginals, and
$$
0<d(x,y)\le4/N,\qquad \Delta(x,y)\ge4D/N^2\ge Dd(x,y)^2/4.
$$
One may use a common eigenbasis independent of $N$. Thus full additivity is equivalent to a uniform $o(d^2)$ upper bound on the defect within this class in each fixed dimension. Even testing this within each fixed common basis suffices.

## Flag law using global error

After local padding to common dimensions put $T(p)=p|0\rangle\langle0|\otimes\rho+(1-p)|1\rangle\langle1|\otimes\sigma$, with Alice holding the flag. Local padding, discarding a free ancilla and reading and communicating flags are LOCC and hence allowed. Define $f(p)=C(T(p))$. For rational $p=k/l$,
$$
f(p)=C(\rho^{\otimes k}\otimes\sigma^{\otimes(l-k)})/l .
$$
To prepare $m$ copies, generate the iid flags locally and communicate them. Make $\lceil(m+m^{2/3}c)/l\rceil$ copies of the indicated block, where $c$ exceeds the reciprocal of each positive flag probability. Except with probability tending to zero both counts suffice. Permute and discard, using a fallback on failure. This adds at most twice the failure probability in trace norm, with only one total block preparation error. Conversely to obtain $m$ blocks use $\lceil lm+c(lm)^{2/3}\rceil$ copies of the flagged state and sort by the communicated flags. The same binomial estimate and trace contraction give the reverse inequality with vanishing global error. Endpoints follow by grouping. The same proof for two independent flag lists, or sorting their combined counts in both directions, gives
$$
C(T(p)\otimes T(q))=2 f((p+q)/2)
$$
for rational $p,q$. In the second proof the total count variance is $O(m)$, all placements are classical, and the slack covers each positive required proportion. No additivity between unlike blocks is used.

## Discrete curvature

Let $f_i=f(i/N)$, $m=N/2$ and $e_i=f_{i-1}+f_{i+1}-2f_i$. By the preceding identities $e_i$ is the defect for the two adjacent-to-$i$ flags and is nonnegative. Telescoping gives
$$
D=f_0+f_N-2f_m=\sum_{i=1}^{N-1}\min(i,N-i)e_i .
$$
The weights sum to $N^2/4$. Choose an index with $e_i\ge4D/N^2$, and call the corresponding states $a,b$. They commute and have distance $2/N$ because their blocks are identical apart from the probabilities.

## Matching the spectra and marginals

In a fixed simultaneous eigenbasis let $\lambda_a,\lambda_b$ denote their diagonal lists in that order. Append on Alice's side the local diagonal ancilla $\lambda_b$ to $a$ and $\lambda_a$ to $b$. This preserves both individual and joint costs by local reversibility on the specified inputs. The lists of global eigenvalues are now permutations of each other. The resulting states commute and their distance is at most $4/N$ by the triangle inequality and equality of classical and quantum distances in the common basis.

For any state on the resulting spaces of dimensions $d_A,d_B$, choose independent uniform Weyl keys $i,j$ for Alice and Bob. Apply $W_i\otimes W_j$ and put the classical key $i$ on Bob's side and $j$ on Alice's. Averaging over $i$ at fixed $j$ gives the completely mixed Alice marginal including her key. The reverse holds on Bob's side. Each key block is a common unitary conjugation of the input with identical weight. Thus commutation, equality of spectra and distance are preserved. Classical communication and inverse rotations decode exactly. This is a free encoding and decoding even for products of the two targets. Keys and the ancilla dimension depend only on the original dimensions. The original block eigenbasis can be fixed at all flag probabilities including zero, proving the basis assertion.

This reduction exploits curvature of a flagged cost curve. The flags idea has antecedents in the LOCC monotonicity literature. The fixed-dimension simultaneous constraints and the quadratic defect estimate here use only the operational preparation definition.

## Prior work on this problem

None

## Sources

[Official statement for PC-91717](https://openrsi.foundation/openrsi-physics/commons/p/PC-091717/)

- [arXiv 2612.27193](https://arxiv.org/abs/2612.27193)
- [Flags and LOCC cost additivity](https://arxiv.org/abs/quant-ph/0702136)
