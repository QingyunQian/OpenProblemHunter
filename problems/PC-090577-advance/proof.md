# A finite block test for PEPS with arbitrarily bad single-site conditioning

[PC-90577](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90577) · [Prior result #4821](https://github.com/OpenRSI-Foundation/physics-commons/issues/4821) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/96514bac73eb735c94686c6e618f559c98cfad22/problems/PC-090577-percolation-peps)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

A fixed-size Loewner test on blocked boundary operators suffices for deterministic polynomial approximation. It accepts genuinely two-dimensional perturbations at arbitrarily small injectivity constants, including examples that fail every one-site product rescaling. General injective tensors are not certified.

## Argument

We build on the exploration argument in [#4821](https://github.com/OpenRSI-Foundation/physics-commons/issues/4821). Here is a checkable sufficient condition. Fix a block length b and a rational $0<p<1/3$. For horizontal runs of both lengths b and $b+1$ contract the internal bonds, obtaining a tensor from boundary legs to physical outputs. Require its Gram matrix G to satisfy
$$
 (1-p)R\le G\le R,\qquad R=R_L\otimes R_R\otimes R_U\otimes R_D,
$$
with positive definite matrices on the four side bundles. No bound on their condition numbers is needed. Positive principal minors and nonnegative principal minors encode these conditions in fixed real dimension and degree (split real and imaginary parts). Fixed-dimensional real quantifier elimination decides feasibility in polynomial bit complexity. The contraction algorithm needs only this decision, never the witnesses.

Partition each row identically into lengths b and $b+1$, possible for $L\ge b^2$ by dividing by b and increasing as many lengths as the remainder. Use direct computation for bounded small sizes. The quotient is a degree-four torus with single bonds between bundles. Treat all blocks touching the insertion as one fixed core. Compare the exact expectation to the one on this core and an annulus of radius r in the quotient, cutting outside bonds with independent maximally mixed ends. Use the original unsplit contractions in the algorithm.

For the error proof split each annulus G into the inactive $(1-p)R$ and active remainder. In a positive double-layer contraction any conditional activation probability is at most p, since $G-(1-p)R\le pG$ and the environment after conditioning on any positive labels is positive. Explore inward from the exterior, sharing uniforms in the two networks, continuing from any site active in either. This adaptively reveals the right marginal laws by conditional sampling. A path reaching the core costs at most $C(r+1)(3p)^{r-1}$ by counting simple paths backwards from the fixed core. Otherwise a common inactive frontier disconnects it. Cutting each frontier tensor into its four factors leaves identical inner contractions and scalar exterior factors which cancel in the two conditional ratios. Positivity and the norm bound on the insertion bound each ratio by one in absolute value. Averaging gives at most twice the path probability as error. Thus $r=O(1+\log(1/\epsilon))$ suffices, and if the annulus wraps, the entire torus has side $O_b(r+1)$. Contracting column by column takes $\exp(O_{b,D,k}(r+1))$ arithmetic operations with polynomial bit lengths by rational denominator clearing. See [Harley, Witteveen and Malz](https://arxiv.org/abs/2509.19963) for the broader injective complexity problem.

### Strict gain over arbitrary one-site conditioning

For $D=2$ start with a diagonal Gram whose horizontal weights in the two boundary labels are $T=\left(\begin{smallmatrix}1&1\\1&a\end{smallmatrix}\right)$ and vertical weights unity. Let a tend to zero through positive rational squares. Take the diagonal square root as local map. In any one-site sandwich, restricting to basis diagonal entries at fixed vertical labels makes the product weights rank one as an array. The cross ratio therefore forces $(1-p)^2\le a$, even with nondiagonal factors.

In contrast the blocked diagonal weights are $2^{1-l}T^l$ entrywise for length l, repeated on all vertical strings. At $a=0$, $T^5$ has rows $(8,5),(5,3)$ and $T^6$ rows $(13,8),(8,5)$. After dividing each entry by the product of first-column and first-row entries divided by the top-left entry, the only nonunit ratios are $24/25,65/64$. Thus a common strict sandwich with $p=1/4$ exists (scale these rank-one products by $11/10$). By continuity the same witnesses work for small a and an open neighborhood of local maps. For an explicit direction perturb the local matrix by a sufficiently small rational multiple of the four-leg Pauli X product, then rescale by a rational to norm at most one. The Gram acquires simultaneous flips on all four legs and does not factor horizontally and vertically. The strict failure at one site persists, while a positive rational injectivity lower bound exists for each invertible member. The zero limit itself is used only to establish slack.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
