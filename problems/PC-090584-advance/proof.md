# A four-sign correction polytope for five synchronous binary questions

[PC-90584](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90584)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

Every five-projection table admits a finite-dimensional approximation up to a computable residual from a four-sign linear program on compressed operators. Zero residual proves membership in the closure. This covers a pivot commuting with all but one other projection and allows nonzero commutator overlaps even when no pair commutes. We do not settle the unrestricted equality.

## Argument

Use the pair-table formulation in [#4150](https://github.com/OpenRSI-Foundation/physics-commons/issues/4150) and the four-question equality of [Gao, Yu and Zhi](https://arxiv.org/abs/2612.09484). The extra data below are from a specified tracial realization, not just from the observed table.

Take a pivot P and write $D(X)=PXP+(1-P)X(1-P)$. Number the remaining projections from 1 to 4. Put $A_i=D(P_i)$, $C_i=P_i-A_i$, and choose any self-adjoint $H_i$ in the block algebra satisfying $0\le A_i\pm H_i\le1$. For instance $H_i=\min(A_i,1-A_i)$ by functional calculus. For $i<j$ set
$$
 G_{ij}=\tau(C_i C_j)=\tau([P,P_i]^*[P,P_j]),\qquad M_{ij}=\tau(H_i H_j).
$$
The identities follow by multiplying the two off-diagonal blocks. With $\mathcal C$ the convex hull of the eight distinct vectors $(s_i s_j)_{i<j}$, $s_i=\pm1$, the distance to the closure in maximum pair-entry norm is at most
$$
 \min_{r\in\mathcal C}\max_{i<j}|G_{ij}-M_{ij}r_{ij}|.
$$
The pivot row and the diagonals can be kept exact in the limit. One can minimize also over pivots and allowed perturbations.

To prove it, choose signs with moment vector r and symmetrize by flipping all signs, giving zero means. In each nonzero trace block use its normalized trace and the four effects $A_i+s_i H_i$. Independently threshold each effect, replacing X by the spectral projection $1_{[u,1]}(X)$ for uniform u. Its average is X, so independent thresholds preserve all off-diagonal pair expectations and the single traces on average. The diagonal of the new projection table is the latter, as required. Equivalently use equally spaced midpoint thresholds with vanishing uniform operator error. In each resulting table the pivot is scalar, so four-question approximation applies. Mixing over thresholds, signs and blocks is permitted by closed convexity, or by direct sums using multiplicities to approximate the desired trace weights. Averaging gives $\tau(A_i A_j)+M_{ij}r_{ij}$ for distinct nonpivot entries. The original entries are $\tau(A_i A_j)+G_{ij}$ by block orthogonality. This proves the estimate.

In particular $r=0$ works if all off-diagonal G vanish. More strongly, if a table has distance h from the closure, every pivot has at least two commutators of tracial 2-norm at least h (the commutator norms are at most one). A strict separation requires a weighted obstruction for **each** admissible choice of H. By finite-dimensional norm duality the displayed minimum equals
$$
 \max_{\sum|w_{ij}|\le1}
 \left(\sum w_{ij}G_{ij}-\max_s\sum w_{ij} M_{ij}s_i s_j\right).
$$
This follows by minimizing a bilinear functional over the compact convex polytope and maximizing over the dual ball, or separation of the polytope plus a cube. Hence a nonzero overlap alone cannot witness failure.

## A nonzero correction with all pairs noncommuting

On a direct sum of qubit blocks use the north-pole projection P and four equatorial projections with phases $\theta_i$. Here $A_i=H_i=I/2$ and $4G_{ij}$ is the block average of $\cos(\theta_i-\theta_j)$. Give weight 1/2 to the uniform distribution of $\theta_i=\pi s_i/2$ with independent signs and 1/2 to the same distribution conditioned on all signs equal. This gives all six cosines on average equal to 1/2. To remove pair commutations rotate each angle by $i\pi/12$. Now the averages are $\cos((i-j)\pi/12)/2$. These are attainable sign correlations. For instance for three indices the signed sums with an odd number of minuses are at most one (each positive term is at most 1/2). For an explicit construction take the symmetric sign law with mass
$$
 2^{-4}\big(1+\sum_{i<j}r_{ij}s_i s_j+c\,s_1s_2s_3s_4\big)
$$
and choose c in the interval from the maximum of $-1-\sum r_{ij}s_i s_j$ over even parity to the minimum of $1+\sum r_{ij}s_i s_j$ over odd parity. The interval is nonempty because opposite parities differ in one sign up to a global flip, and twice the sum over the three unchanged edges is at least $-2$ (at most two negative contributions). All projections in the example fail to commute pairwise. The example illustrates strict improvement over plain pinching, without claiming that finite matrices themselves are problematic.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
