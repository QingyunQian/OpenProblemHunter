# A Schmidt-rank gap for mixed-rank projective measurements

[PC-11110](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11110) · [Prior result #3050](https://github.com/OpenRSI-Foundation/physics-commons/issues/3050) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/eaa6b3ed15366e2701a61b8576d75d49ab7434a4/problems/PC-011110-double-erasure-localization)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For a rank-one PVM on d by d containing a full-Schmidt vector and a vector of Schmidt rank k, every exact protocol has resource Schmidt number at least $2d-k$. This is a dimension-only obstruction beyond the [rank-d classification](https://arxiv.org/abs/2601.02660) when $k<d-1$. It sharpens the starting rank in #3050 and does not assert finite localizability.

## Argument

Pass to pure components of the resource. An exact PVM cannot be a nontrivial mixture of POVMs: positivity forces every component effect into its target line and normalization fixes the scalar. Refine local effects to rank one and restrict ancillary spaces to the Schmidt support of dimension r. The induced joint effect at pair x,y has vector given, up to conjugation conventions, by the matrix $A_x D B_y^T$, with $A_x,B_y$ of size d by r and D positive diagonal invertible. This follows by contracting the two local bras with the Schmidt vector. Every nonzero joint effect must lie on a target line, even with stochastic joint decoding.

Sum over y at fixed nonzero x. Completeness gives $A_xD^2 A_x^*\otimes I$ in the corresponding convention. This operator is diagonal in the target basis since every summand is. Its full-Schmidt eigenvector has invertible coefficient matrix C, so $A_xD^2 A_x^*C=\lambda C$. Consequently the marginal is a positive scalar identity and $A_x$ has rank d. The same applies on Bob's side. The image of $DB_y^T$ has dimension d and intersects the kernel of $A_x$ in at most $r-d$ dimensions. Every occurring outcome therefore has rank at least $2d-r$. The conclusion follows by taking a pair contributing to the rank-k projector.

Example: keep the d Fourier superpositions of $|jj\rangle$ and all ordered $|ij\rangle$ for $i\ne j$. This orthonormal basis requires at least $2d-1$ at every d. For this PVM class a fixed-r test also needs at most $(dr)^2$ local records per side. If more, linearly perturb the local weights preserving completeness until one vanishes. The surviving joint lines still point along the correct projectors and total normalization alone restores their coefficients. Repeat on each side.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
