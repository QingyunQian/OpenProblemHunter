# Geometry-weighted shift inversion for the three approximate Killing potentials

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

I tested a positive two-transform preconditioner on common apparent horizons of time-symmetric Brill–Lindquist binaries. At separation 1.52 with unit puncture masses and $L=46$, the run in checks.md used an average of 28.26 inner iterations, compared with 44.14 for a round-sphere inverse. It recovered the three-dimensional eigenspace within the stated residual tolerance. The timing advantage over assembly depends on resolution and implementation.

## Actual horizon data

Use conformally flat initial geometry $\psi^4 d\mathbf x^2$ with zero extrinsic curvature, equal punctures at $\pm a\hat z$ and $\psi=1+\sum_{\pm}1/(2|\mathbf x\pm a\hat z|)$. With $x=\cos\theta$, $u=1-x^2$, radial graph $r=e^{y(x)}$, put
$$
 q=\sqrt{1+u y'^2},\quad F=4\log\psi+2y,\qquad R_A^2=\frac12\int_{-1}^1 e^F q\,dx .
$$
The minimal-surface equation from the area functional is $F_y q-e^{-F}(e^F u y'/q)'=0$. This is the zero outgoing expansion condition here. Continue the outer common branch from $a=0$ in 48 even Legendre modes, collocating on the positive half of a 96-point Gauss rule with a complex-step Newton Jacobian. The off-grid maximum residual on 501 points is below $1.4\,10^{-14}$ at both requested test separations in the recorded run. For $a=0.76$ the coordinate radii at equator and pole are 0.57125 and 1.27556. This is just below the reported common-horizon threshold $2a\simeq1.5324$. These are distorted binary initial-data horizons, with no time evolution or numerical-relativity snapshots required.

## Operators

Use area-normalized metric $w(q^2 dx^2/u+u\,d\varphi^2)$ with $w=e^F/R_A^2$. In these units the scalar curvature is
$$
 {\cal R}=-\frac{2}{wq}\frac{d}{dx}\frac{uF'/2-x}{q}.
$$
For a round harmonic of degree $l$, azimuth $m$ and $t=l(l+1)$ the deformed Laplacian is
$$
 \Delta Y=-\frac{(t+m^2 y'^2)Y+u(q'/q)Y'}{wq^2}.
$$
These follow by differentiating the metric volume and inverse. Use real harmonics $1\le l\le L-2$, both sine and cosine for $m>0$, so $N=(L-1)^2-1$. The code integrates the weak forms
$$
 H(z,v)=\int [\Delta z\Delta v-{\cal R} Dz\cdot Dv]\,dA,\quad
 G(z,v)=\int Dz\cdot Dv\,dA .
$$
The curvature derivative is incorporated by integration by parts. $G=-B$ is positive on the chosen space. The code reports $\mu$ for $H z=\mu G z$, hence the original eigenvalues are $-\mu/R_A^2$. By the integrated Bochner identity $H$ is twice the squared norm of the trace-free Hessian. The shift $\sigma=1/R_A^2$ gives the positive solve $H+G$ in normalized units. Quadrature uses at least 132 latitudes, analytic longitude integration and a Legendre projection for curvature. The small round eigenvalue errors measure numerical differentiation and cancellation.

## Preconditioner

On the round sphere $H+G$ has eigenvalues $t(t-1)$. Let $D$ be diagonal with entries $[t(t-1)]^{-1/2}$. Synthesize $D r$ to a round-sphere grid, multiply by $w/q$ at the points, analyze with round weights, then apply $D$ again. Thus
$$
 P=D\,\Pi(w/q)\Pi^* D
$$
where $\Pi$ denotes round harmonic analysis. The multiplier is positive. The fourth-order term has local quadratic-form weight $q/w$ relative to the round form for purely azimuthal waves. For a general covector the additional principal factor is between $q^{-4}$ and one, by the inverse metric. This explains the conformal correction and its limitation on steep radial graphs.

More generally, on each fixed smooth positive geometry the shifted form is equivalent to the squared round $H^2$ norm on the constant-free space. The upper estimate follows from smooth coefficients. Conversely the Laplacian norm squared is bounded by $H+\|{\cal R}\|_\infty G$, and elliptic regularity and Poincaré control the lower orders. The projection of the multiplier lies between its pointwise extrema. These estimates give a resolution-independent condition bound for exact Galerkin forms, without uniformity in shape. They do not assert spectral accuracy of arbitrary underintegrated transforms.

## Recovery and cost comparison

Use the same block of six distinct seeded trial columns in all three methods and generalized inverse iteration, with a small Ritz extraction at each step. Stop on the first three when $\max\|Hz-\mu Gz\|_2/\|Gz\|_2<2\,10^{-7}$. Use separate PCG recurrences batched over still active columns, relative Euclidean residual $10^{-11}$. The dense comparator calls **each** action on all $N$ unit vectors and factors $H+G$ once by Cholesky. Its outer iteration uses the same block and tolerance. A separate untimed generalized dense diagonalization checks all three eigenvalues to $10^{-7}$ and separation from the fourth. The smallest singular value of the $G$-overlap with the dense iterated subspace must exceed $1-10^{-8}$ to avoid mistaking rotations of a doublet for errors.

| Separation | L | Dense setup + solve (s) | Weighted setup + solve (s) | Mean PCG round / weighted |
|---:|---:|---:|---:|---:|
|1.40|20|.469 + .013|.00024 + .438|26.36 / 16.01|
|1.40|30|1.477 + .103|.00043 + 1.220|29.18 / 18.28|
|1.52|20|.512 + .019|.00042 + 1.211|35.44 / 21.43|
|1.52|30|2.062 + .156|.00073 + 2.206|39.12 / 23.53|
|1.52|46|10.782 + .830|.00121 + 4.721|44.14 / 28.26|

Common geometry and basis preparation is excluded from both columns (0.132 s at $L=46$). The shared routine also forms the latitude weights for the multiplier, so the table charges those allocations to common preparation. Charging *all* common preparation to the weighted scheme alone would still give 4.85 s against 11.61 s at the largest size. Weighted setup includes a test application. The round comparator shares that preparatory call in the log. Scripts use the same machine, process and single BLAS thread. These are single wall-clock observations on a shared machine. Matrix-free solves use only the action routines and geometric grid, even though the harness retains dense matrices to compare afterwards. Timing includes Python and array costs. The comparison is against full assembly, not an optimized symmetry-specific direct method.

At separation 1.52 the first three $\mu$ at $L=46$ are approximately $(0,1.05821610,1.05821610)$, fourth 1.28354. The axial zero has finite-basis values 0.001717 at $L=12$, $2.71\,10^{-6}$ at 20 and $2.88\,10^{-9}$ at 30. At 1.40 the pair tends to 0.60995034. The round check gives three numerical zeros and fourth 4. These tests distinguish algebraic residual from truncation error. Preconditioning improved iteration counts throughout, but dense assembly was faster at the smaller tight-binary resolution.
