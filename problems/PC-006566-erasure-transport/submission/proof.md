# A cutwise spectral transport test and min-entropy penalty for impure subspace codes

Necessary conditions for an impure length advantage using the full spectra on two correctable blocks.

For any two disjoint correctable blocks A and B, the normalized code marginal on the complement C satisfies $K\rho_C\preceq I$. I refine this by a transportation linear program in the two erased spectra, which can strictly strengthen both the dimension and individual spectral bounds. This restricts possible shortening without settling all parameters.

## Slice bound

Purify the maximally mixed logical input with a reference of dimension $K$. Write the encoded amplitudes in marginal eigenbases of A and B, with respective positive eigenvalues $p_a,q_b$ (omit zero rows). For any unit vector on C take its partial inner product, obtaining $M_{iab}$, where $i$ is the reference index. The error-detection identities on each erased block give $\rho_{RA}=I_R/K\otimes\rho_A$ and likewise for B, since the matrix units on the erased subsystem are detectable.

Flatten $M$ with row index $(i,a)$ and column $b$. Its row Gram matrix is dominated by $\rho_{RA}$ by extending the chosen C vector to a basis and summing the positive contributions. Rescale each row by $\sqrt{K/p_a}$. The resulting contraction has squared column norms at most one. Reversing A and B gives

$$\sum_a W_{ab}/p_a\le1,\qquad\sum_b W_{ab}/q_b\le1,\qquad W_{ab}=K\sum_i |M_{iab}|^2.$$

Multiply the two families by $q_b,p_a$ respectively and add. The coefficient on $W_{ab}$ is at least two, so $\sum W\le1$. This holds for every C direction, proving the operator bound.

## Refinement

Set $L=\dim C$. Sum over a C basis. The joint diagonal $J$ of $\rho_{AB}$ couples $p$ and $q$, and

$$L/K\ \ge\ \min_{J\ge0,\ J{\bf1}=p,\ J^T{\bf1}=q}
\max\left(\max_b\sum_a J_{ab}/p_a,\ \max_a\sum_b J_{ab}/q_b\right).$$

This is a linear program by introducing one epigraph variable. Its optimum is at least one by the same weighted sum. Equality requires every occupied pair to have identical eigenvalues. The marginal constraints then require identical positive spectra including multiplicities, and diagonal transport attains one for identical spectra. If $p$ is flat of rank $r$, the optimum is exactly $\max(r\|q\|_\infty,\operatorname{rank}(q)/r)$ by using the independent coupling and averaging the second family over rows.

For any block X of $w\le n-2(d-1)$ sites, choose two disjoint erased blocks of size $d-1$ away from X and trace the operator bound down to X. Thus

$$n\ge 2(d-1)+\log_D K+\log_D(D^w\|\rho_X\|_\infty).$$

In particular, whenever the displayed block also has $w<d$, any nonzero traceless Pauli expectation there incurs a strictly positive real-valued penalty.

## Strict example at the level of marginal constraints

For $D=4,n=5,d=3$ take two disjoint two-site blocks with candidate positive spectra $(1/2,1/2)$ and $(.8,.2)$. Each can have all its single-site reductions flat by using mixtures of two orthogonal maximally entangled vectors. The individual complement test sees only one-site blocks here and allows $K=4$. Even the usual cut entropy comparison $\log K\le\log L-|S(A)-S(B)|$ (by subadditivity on BC and AC) permits $K=3$. But the transport value is $1.6$, forcing $K\le2$. This compares necessary tests on the same supplied marginal data. No realization of these candidate data by a code is assumed. More generally, at $n=2d-1$ a flat rank-$r$ erased marginal forces every eigenvalue of every disjoint erased marginal to be at most $D/(rK)$, including when both blocks are larger than C.

## Sources

[Physics Commons PC-6566](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6566) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/328.json)

Background abstract — Quantum MacWilliams Identities (https://arxiv.org/abs/quant-ph/9610040)

Entropic comparison — https://arxiv.org/abs/2010.07902
