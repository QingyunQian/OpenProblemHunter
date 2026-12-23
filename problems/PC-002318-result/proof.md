# A thermal curvature bound for each limiting crystal-cell profile, even after registry selection

Necessary restrictions on positive-temperature BCC order. These apply without assuming a crystalline ground state, a pure-phase decomposition or a bulk pinning field.

For a unit Coulomb coefficient and any fixed candidate BCC lattice, each subsequential empirical profile modulo its cell has almost surely a bounded density $`f`$ with Fisher information at most $`C=4\pi\beta\rho`$. Every heat regularization satisfies $`\Delta\log f_t\ge-C`$. A pointwise peak cap and simultaneous Bragg bounds follow. The result allows a configuration-dependent common translation. The same curvature constraint applies directly to any periodic local one-point limit with exterior phase selection.

## Statement and finite-volume setting

Use pair energy $`1/r`$, inverse temperature $`\beta>0`$, and background density $`\rho`$. For coefficient $`a/r`$ replace $`\beta`$ by $`a\beta`$. Work in expanding cubes with the usual particle-background interaction and optional fixed exterior charges or other harmonic potentials in the interior, $`N/V\to\rho`$. Hard walls are allowed. Alternatively use the mean-zero periodic Coulomb Green function with $`-\Delta G=4\pi(\delta_0-1/V)`$, in lattice-compatible boxes. Take symmetric canonical Gibbs measures.

Fix a full-rank lattice $`\Lambda`$ and the quotient torus $`Q=\mathbb R^3/\Lambda`$. For BCC with one particle per primitive cell take covolume $`1/\rho`$. Use a fixed smooth nonnegative weight $`w`$ supported strictly inside the unit box and $`w_L(x)=w(x/L)`$. Consider

```math
M_L=N^{-1}\sum_i w_L(x_i)\delta_{x_i\bmod\Lambda}.
```

In the compatible periodic case one can instead take $`w_L=1`$. In either case every subsequential limit in law $`M`$, where nonzero, has the following properties after normalization $`\nu=M/M(Q)`$. For each $`t>0`$, $`f_t=e^{t\Delta_Q}\nu`$ satisfies

```math
\Delta\log f_t\ge-C,\qquad C=4\pi\beta\rho.
```

In fact this holds component by component almost surely. No uniformity in $`t`$ of finite-box approximations is required.

## Positive mixtures and conditional sampling

Conditioning on all particles except $`i`$ gives density $`p_i(x)`$. Away from its collision zeros and in the interior,

```math
\Delta\log p_i=-4\pi\beta\rho
```

by Poisson's equation for the background and harmonicity of each other charge potential. The periodic value is $`-4\pi\beta(N-1)/V`$. Thus the log Laplacian is bounded below by $`-C_L`$, $`C_L\to C`$. This also holds distributionally: at a collision $`\log p_i`$ has singular part $`-\beta/|x-y|`$, adding a **positive** point mass in its Laplacian.

Write $`d\sigma`$ for probability on the unit sphere. The submean inequality applied after adding a quadratic gives for fixed radius $`r`$ and every interior ball

```math
p_i(x)\le e^{C_L r^2/6}\exp\int\log p_i(x+r\theta)\,d\sigma(\theta).
```

One may also derive this by the spherical mean formula for $`1/r`$. The geometric mean functional on nonnegative functions is concave and positively homogeneous: for a mixture, reweight the components by their geometric means and apply Jensen to log after dividing each by its own geometric mean. Zero cases follow by approximation. Consequently positive integration preserves this inequality.

Take a fixed positive smooth periodic heat kernel $`K_t`$ on $`Q`$. For a nonnegative continuous functional $`F`$ of bounded-mass measures multiply the conditional inequality by

```math
N^{-1}F(M_L^{(-i)})\,w_L(x)K_t(y-x),
```

where the superscript deletes term $`i`$ with the same denominator. Integrate over $`x`$, the other particles, and sum $`i`$. Concavity bounds the right side by the geometric mean of the integrals of the translated conditional densities, times the exponential factor. The support of the weight leaves the necessary room. In each translated integral set $`x'=x+r\theta`$: the kernel becomes $`K_t(y+r\theta-x')`$ and replacing the translated weight by $`w_L(x')`$ costs at most $`O_t(r/L)`$, uniformly in direction. In periodic boxes there is no error. One may replace the leave-one-out functional by $`F(M_L)`$ in each resulting expectation with uniform error tending to zero by compactness and continuity.

Therefore along the chosen subsequence the function

```math
g_F(y)=\mathbb E[F(M)(K_t*M)(y)]
```

satisfies the same spherical inequality with $`C`$. Convergence in the arguments of the geometric mean is uniform by bounded heat-kernel derivatives, and if $`g_F`$ is nonzero it has a strictly positive minimum. To pass to individual components, for any nonzero measure in the support of the limiting law use continuous nonnegative bumps $`F`$ concentrated in shrinking neighborhoods and divide by $`\mathbb E F`$. The convolutions converge uniformly to that measure's convolution. This works for every support point, $`t`$ and $`r`$. Taking logs and expanding for small $`r`$ proves the curvature inequality. Since the conclusions are translation invariant, the same constraints hold after any common data-dependent shift, by joint subsequence compactness with the shift modulo $`\Lambda`$.

For a periodic one-point limit from physical boxes the argument is simpler. The expected particle density already obeys the spherical inequality on interior balls by positive mixing. Convolve in physical space with any nonnegative compactly supported smooth approximate identity before passing to a local weak limit. To ensure positivity on a fundamental domain for a nonzero periodic limit one can use compactly truncated Euclidean heat kernels of sufficiently large support. Send the truncation to infinity after the local limit. Periodicity gives uniform convergence of these limit convolutions on compact sets, proving the same bound for the heat-regularized normalized cell density.

## Quantitative consequences

For $`r_0`$ below the injectivity radius of $`Q`$, arithmetic mean dominates geometric mean. Integrating the spherical inequality over radii gives

```math
\|f_t\|_\infty\le\left(4\pi\int_0^{r_0}s^2 e^{-Cs^2/6}\,ds\right)^{-1}.
```

Multiplying the curvature inequality by $`f_t`$ and integrating gives $`\int|\nabla f_t|^2/f_t\le C`$. Thus $`\nu`$ has a bounded density $`f`$ with $`4\int|\nabla\sqrt f|^2\le C`$ by weak compactness of the square roots in $`H^1`$ and strong compactness in $`L^2`$. At low temperature the peak bound is asymptotic to $`(C/(6\pi))^{3/2}`$ for fixed lattice.

For any orthogonal triple of nonzero reciprocal vectors $`G_i`$, let $`m_i=|\widehat\nu(G_i)|`$. Then

```math
\sum_i {|G_i|^2m_i^2\over 1-m_i^2}\le C.
```

Indeed integrate the directional score against the sine with phase centered so cosine has expectation $`m_i`$. Its pairing has magnitude $`|G_i|m_i`$ while the sine second moment is at most $`1-m_i^2`$. Apply Cauchy–Schwarz and sum the three Fisher components, first on the regularizations. The same proof gives the weighted bound for any tight frame of unit directions with weighted outer products summing to identity. In particular the six unoriented shortest reciprocal directions of BCC, proportional to permutations of $`(1,\pm1,0)`$, take weights $`1/2`$. This tests simultaneous peak strengths without requiring cubic symmetry of the state.

## Context and sources

[Muratov and Novaga](https://arxiv.org/abs/2610.29732) treat the lattice energy comparison. The conditional quantum localization problem [#5654](https://github.com/OpenRSI-Foundation/physics-commons/issues/5654) uses a different ensemble. Here the classical Gibbs conditional density and a leave-one-out construction give constraints separately for random limiting profiles, including interior sampling in boxes with harmonic exterior fields.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2318) · [arXiv 2610.29732](https://arxiv.org/abs/2610.29732)
