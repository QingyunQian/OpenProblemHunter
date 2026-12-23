# A two-logarithm conditional tomography threshold from rounded circuit sampling

[PC-90576](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90576) · [Prior result #4856](https://github.com/OpenRSI-Foundation/physics-commons/issues/4856) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/59912b91c17f746f942473d3893c14c3fde69248/problems/PC-090576-hidden-coherences)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

Under the stated sampler premise, for any k=O(log n) selected sites and any fixed remaining output b, a randomized polynomial-time NP-oracle algorithm estimates the unnormalized conditional rank-one matrix with expected trace error O(2^(k−n) 2^(k/2)/n). Thus relative-to-mean error vanishes up to (2−ε) log₂ n sites. This improves the 5^(k/2) factor of #4856. No hierarchy collapse is inferred.

## Argument

We replace the dual-frame inversion of [#4856](https://github.com/OpenRSI-Foundation/physics-commons/issues/4856) by least absolute deviations on a small random product frame. The new ingredient is a sharp single-site inequality stable with a Hilbert-space ancilla.

### A robust norm comparison

Write a Hermitian matrix on one qubit and a residual system as $(I\otimes A+\sum_{i=1}^3\sigma_i\otimes B_i)/2$. Measuring the first qubit on a uniform Bloch axis u gives subnormalized residual blocks $(A\pm u\cdot B)/2$. The expected sum of their Frobenius norms is at least
$$
 \tfrac12(\|A\|_F^2+\sum_i\|B_i\|_F^2)^{1/2}=2^{-1/2}\|X\|_F .
$$
Indeed for fixed total squared norm one, $\mathbb E\|A+u\cdot B\|_F$ is concave in the real Gram matrix of these four vectors, by taking a square root of a linear form. Decomposition into trace-one rank-one matrices reduces to scalars a and a vector of length b with $a^2+b^2=1$. If $|a|\ge b$ the expectation is $|a|$. Otherwise it is $(a^2+b^2)/(2b)\ge1/2$ since a coordinate is uniform on $[-1,1]$. Equality occurs at a zero scalar.

Iterate conditionally over independent axes on k sites, writing $d=2^k$. For Hermitian X the expected sum of absolute diagonal entries in this product basis is at least $d^{-1/2}\|X\|_F$. Each sum has Lipschitz constant $\sqrt d$ and lies in $[0,\sqrt d]$ on the Frobenius unit sphere. For $N=\lceil 1000d^2(d^2\log(20d)+n^2)\rceil$ independent settings the empirical sum averaged over settings is at least $(2\sqrt d)^{-1}\|X\|_F$ simultaneously except with probability at most $\exp(-n^2)$. Use a $1/(8d)$ net of size $(1+16d)^{d^2}$, Hoeffding with deviation $1/(4\sqrt d)$ and extend by Lipschitz continuity.

### Finite implementation

Use independent discrete uniform midpoints with $n^4$ bits for azimuth divided by $2\pi$ and for $(1+u_3)/2$. Coupling by rounding changes axes by $O(2^{-n^4/2})$ including at the poles. Use the rotation built from the two square roots of these probabilities and a unit phase, so its entries are computable to polynomial bit precision. Replacing exact outcome linear forms by dyadic coefficients at $n^4$ bits changes the empirical norm by at most $\operatorname{poly}(n)2^{-n^4/2}\|X\|_F$. Thus use a lower bound $1/(3\sqrt d)$ for large n.

For each setting use Sections 1–2 of #4856. Their conditional rounding-cell simulation is uniform in the fixed output rotations, since the rounding-boundary estimate uses left Haar invariance for each rotation and the same absolute matrix accuracy. Choose the settings independently of the input. Mask b by exact output flips **before** conditional gate resampling as there. The hidden complement is then uniform and independent of the resulting circuit. Stockmeyer counting gives outcome estimates whose sum of absolute errors per setting has expectation $O(d2^{-n}/n)$ against the original conditional slice, including simulation error. The bound is per setting, so no probability union bound or independence of errors is required. Counts can be clipped to $[0,1]$ and failure probability taken exponentially small as in #4856.

Minimize average summed absolute residual by rational linear programming over Hermitian matrices with real and imaginary parts in $[-1,1]$. The true conditional matrix X is feasible. The empirical norm of the error is therefore at most twice the average true residual, including coefficient rounding. On the good event this bounds the Frobenius error by $6\sqrt d$ times that residual. Project the fit to a nearest positive rank-at-most-one matrix in Frobenius norm by retaining its largest positive eigenvalue if any. The projected error is at most twice the fit error in Frobenius norm and has rank at most two. An additive $2^{-2n}$ approximation suffices here, for example by polynomial precision Hermitian diagonalization with backward error $2^{-3n}$, since the projection can be taken on that perturbed input. No eigenvalue separation is needed. A dyadic vector times its adjoint can be output. On frame failure the box bound keeps errors polynomial, negligible in expectation. This proves the estimate. Summing it over b also gives the same relative-scale bound on the normalized state error for a Born-drawn complement by the triangle inequality, using an arbitrary state at estimated mass zero.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
