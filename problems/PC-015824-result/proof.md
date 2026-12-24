# A ray-and-data certificate for exact process fidelity, including singular channels

Partial result: a general facial-reduction and linear-span decision procedure for all compatible exact survival constraints, including fixed averages, arbitrary nonzero errors, and boundary data, with no full-rank channel assumption. Because boundary data require nested semidefinite feasibility solves (a general procedure for any linear functional on a spectrahedron), this does not supply the explicit closed-form ray-and-data criterion that the problem lists as open.

The procedure uses at most $`d^2-1`$ strict support reductions from linear combinations of the probes and marginal constraints. A final linear identity certifies uniqueness and returns the fidelity. Away from the boundary (full support) the criterion reduces to a signed projective two-design in the span of the measured combinations.

## Input

Use the normalized Choi convention of the question. Put $`Q=|\Omega\rangle\langle\Omega|`$. Write $`w_{jk}`$ for the known averaging weights (unit rows for individual probes). Construct the real-linear pencil and its data functional

```math
L(B,c)= B\otimes I+d\sum_{jk} c_j w_{jk}\bar P_k\otimes P_k,\qquad
 b(B,c)=\operatorname{Tr}(B)/d+\sum_j c_j f_j ,
```

where $`B`$ is Hermitian, $`c`$ real, and $`f_j`$ is the observed survival or average survival. The bar denotes entrywise conjugation. The trace pairing of $`L`$ with every compatible Choi state equals $`b`$ by the Choi formula. Conversely positivity and all these pairings suffice by the channel-state correspondence. Even for an infinite menu only a basis of its finite-dimensional constraint span is needed by compatibility.

## Certificate and algorithm

Start with the identity projector $`P`$ on the joint space.

* Look for coefficients with $`b=0`$, $`PLP\succeq0`$ and $`\operatorname{Tr}(PLP)=1`$. If found, replace $`P`$ by the orthogonal projector onto the kernel of this compression **within** its old range. Repeat until infeasible.
* Solve the real linear equations $`PQP=PL(B,c)P`$. If consistent, the unique process fidelity is $`b(B,c)`$. Otherwise it varies.

Each successful cut removes at least one dimension. For uniqueness certificates one can stop at any step already yielding the final identity. Neither the cuts nor the linear test take an unknown channel as input.

## Proof of exactness

Every cut preserves all feasible supports because positive matrices with zero trace product have orthogonal ranges. Hence at least one dimension always remains. At termination the affine space of Hermitian solutions inside the final support contains a positive definite solution relative to that support. Indeed if disjoint from the open positive cone, separate them by a nonzero functional. It is constant on the affine space, hence represented by a compressed pencil by orthogonality to the homogeneous kernel. Choose its sign to be bounded below on the open cone. The representing matrix is positive semidefinite, the infimum on the cone is zero, and feasibility forces the constant on the affine space to be zero. Normalizing trace would give another cut.

Consequently the final support is the span of feasible ranges irrespective of cut choices. The linear identity suffices by taking the pairing. If it fails, subtract the orthogonal projection of $`PQP`$ onto the compressed pencil space to obtain a nonzero Hermitian $`Z`$ supported there. It annihilates every constraint, including trace, but pairs with $`Q`$ to give $`\|Z\|_2^2>0`$ in Hilbert-Schmidt norm. Perturb a relatively positive definite solution in both signs by $`\epsilon Z`$ for $`\epsilon\|Z\|_{\rm op}`$ below its smallest supported eigenvalue. This gives two actual channels with different fidelities.

## Geometry

With full support, partial transpose on the input in the identity gives $`F/d=B^T\otimes I+d\sum_{jk}c_jw_{jk} P_k^{\otimes2}`$ where $`F`$ is swap. Commutation with swap makes $`B`$ scalar, and restriction to antisymmetric tensors fixes $`B=-I/d`$. Thus universal determination is equivalent to

```math
\sum_k a_k P_k^{\otimes2}=\frac{2\Pi_{\rm sym}}{d(d+1)},\qquad
 a_k=\frac{d}{d+1}\sum_j c_jw_{jk}.
```

This is the signed design condition. It is sufficient at every datum by reversing the calculation and necessary for universality because the completely depolarizing channel has full support.

## A boundary example with all observed errors strictly interior

For a qubit measure antipodally averaged survival on each of two unit axes $`n,m`$ at angle $`\alpha\in(0,\pi/2)`$. In the orthonormal vectorized Pauli basis (identity first), averaged survival along $`n`$ pairs the Choi state with $`\operatorname{diag}(1,nn^T)`$, by expanding the two antipodal projectors. The difference pencil has simple top eigenvalue $`\sin\alpha`$, since $`nn^T-mm^T`$ on their plane has eigenvalues $`\pm\sin\alpha`$. The corresponding real unit eigenvector $`v`$ gives the unitary $`v\cdot\sigma`$. Its data are $`(1\pm\sin\alpha)/2`$. These force support on that single top eigenvector by the cut using the spectral deficit, and force process fidelity zero. The same geometry at depolarizing data fails to determine fidelity since the two rank-one forms do not span the three-dimensional identity. More generally any compatible data with difference at least $`\sin\alpha-\epsilon`$ have $`F_e\le\epsilon/\sin\alpha`$ by the same spectral deficit.

## Context and sources

Mayer and Knill optimize fidelity bounds. I use standard semidefinite facial reduction to characterize collapse of those bounds by a witness chain in the given measurements, and identify its universal geometry. The recent probe-geometry work concerns certification cost. No prior Commons answer was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15824) · [arXiv 1805.04491](https://arxiv.org/abs/1805.04491) · [arXiv 2611.40682](https://arxiv.org/abs/2611.40682)
