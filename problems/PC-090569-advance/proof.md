# Clean disk determinants in bounded regular holes by tangent-row factorization

[PC-90569](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90569) · [Prior result #4840](https://github.com/OpenRSI-Foundation/physics-commons/issues/4840) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/b7f80b5bfbd9465bef684e65fac1ebec2489e1d1/problems/PC-090569-ronkin-exterior)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

A zero-winding regular tilt satisfying a one-dimensional finite-row test gives eventual invertibility with log-potential error O(1/L), even in disconnected interior holes. We exhibit an open energy region separated from the exterior component of #4840. This does not handle all nonregular energies.

## Argument

Put $g(z)=f(e^\mu z)-E$ on the torus. Assume g never vanishes and its coordinate winding numbers are zero. Choose a periodic logarithm h. It is analytic on a thinner polyannulus by lifting through the exponential map, hence has absolutely summable Fourier coefficients. For each primitive lattice tangent vector t define
$$
 b_t(\zeta)=\exp\left(\sum_{k\in\mathbb Z}h_{kt}\zeta^k\right).
$$
Our test requires that the usual finite Toeplitz matrices of $b_t$ on every nonempty integer interval be invertible. Only finite intervals need to be tested. The test is invariant under the log branch and reversal of t.

### Local limits on bounded functions

Conjugate by the diagonal $e^{\mu\cdot x}$ as in [#4840](https://github.com/OpenRSI-Foundation/physics-commons/issues/4840). The resulting convolution compression has a uniform inverse bound **in maximum norm** for all large L. Otherwise take unit maximum-norm approximate null vectors with residual tending to zero, translate a maximizing site to zero, extend by zero and extract pointwise limits, including of the domain indicators. The limit gives a nonzero bounded null vector by finite range.

The limit domain is the full lattice or an inward half-space with a possibly partial boundary line. Indeed, for centers $x_L$ in the disk the condition is
$$
 (x_L/L)\cdot y + |y|^2/(2L)\le(L^2-|x_L|^2)/(2L).
$$
Pass to limits of the right side and direction. If the right side stays bounded the limiting normal is a unit vector. Strict interior sites are present and exterior ones absent. On the boundary lattice line the retained points form an interval by convexity, possibly empty, infinite or one point. For irrational normals the line contains at most one lattice point.

Split h by strictly positive, zero and strictly negative normal frequencies. Denote the corresponding exponential convolution factors by P,B,M in that order, so M moves strictly inward or stays put, B stays on a row, P moves outward or stays put. All factors and inverses have summable kernels by the exponential series. On any of the stated limit domains the compressed product equals the product of the compressions in order PBM. Indeed M cannot leave the domain, and if B exits the partial row P cannot return. The compressions of M and P are invertible with the compressed inverse by the same one-sided support property. The full lattice case follows directly from $e^{-h}$.

It remains to invert B. With irrational normal it is a nonzero scalar. With rational normal it is row convolution by $b_t$, t the primitive tangent. Full rows have summable inverse kernels. A half-infinite row uses the one-dimensional negative/positive exponential splitting with the inward factor acting first. A finite exceptional row uses exactly the test. For any fixed limiting domain at most one row is exceptional, so the resulting inverse acts on bounded functions. This contradicts the limiting null vector. The transpose has the same test by Fourier reversal, giving a uniform column-sum bound on the finite inverses as well. Hence by the Schur bound the least singular value stays bounded away from zero. The test in fact has only finitely many possible obstructions for fixed g. Long primitive tangents give strict diagonal dominance by absolute summability. For any fixed remaining t the same translation argument for intervals whose lengths tend to infinity uses only full and half-infinite row limits.

### Surface error

Let A be the tilted compression. Choose fixed M₀ so that $I-A^*A/M_0$ and the bulk convolution with symbol $1-|g|^2/M_0$ have operator norms at most some $\eta<1$ for all large L. This is possible by the two-sided singular value bounds. Diagonals of their j-th powers agree farther than a fixed multiple of j from the boundary by finite range. At most $O(jL)$ sites remain, even when j exceeds L, with difference at most $2\eta^j$ each. Expand the logarithm in its convergent series and divide the trace by $2N_L$. The difference from the mean of $\log|g|$ is $O(L^{-1})$. By Ronkin convexity and the zero gradient, as in #4840, this mean is the desired infimum. Invertibility with uniform inverse bounds in the same tilt persists for nearby energies by the Neumann series, as does the estimate. This part does not require retesting all finite intervals.

### A genuinely bounded hole

Let $t_0=\pi/4$, $a=1-t_0^2$, $p(z)=(1+t_0 z)(1-t_0/z)$ and $f=p(z_1)^2p(z_2)^2$. The four outer corners of the support are nonzero. At E zero the untilted log is a sum of coordinate logarithms with mean zero by the convergent series. Nonaxial row symbols are one. Axial row symbols are $p^2$ or its reversal. Each finite determinant is a polynomial over the integers in $t_0$ equal to one at parameter zero, hence nonvanishing by transcendence. Thus our result holds in an open neighborhood of zero.

No path in the regular-tilt energy set joins zero to infinity. First the circle $|E|=(9a^2/4)^2$ lies in the untilted image. Indeed values of p have form $a\sec u\, e^{iu}$ covering $|u|\le3\pi/8$ since $2t_0/a>\tan(3\pi/8)$. For a desired half phase $|\varphi|\le\pi/2$ take $u+v=\varphi$. At equal angles the product of secants is at most two. Taking u at the same-sign endpoint (either at zero phase), v remains in range and the product exceeds $9/4$. Interpolate.

For every energy on that circle the Ronkin function is even in each tilt separately by $p(-1/z)=p(z)$. Any regular zero-winding tilt is a minimizer with an open neighborhood of minimizers, since winding stays zero there. By symmetry and convexity this would give a neighborhood of minimizers at zero tilt. But for one variable at fixed other angle, clearing negative powers and using Jensen gives a piecewise linear function of log radius with positive slope jumps at each root log modulus. A torus zero gives such a root at radius one and roots persist near that radius for an open set of other angles (the extreme coefficients are nonzero there). The averaged function cannot be affine on any interval around zero, by positivity of the second differences. This contradiction establishes separation and places the example beyond the exterior argument.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
