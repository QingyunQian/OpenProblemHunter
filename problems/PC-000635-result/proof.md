# An all-ergodic-state spin-wave estimate and a magnetization bound uniform over phases

The order and orientation part of the pure-phase question. Every translation-ergodic Gibbs state has nonzero magnetization at sufficiently low temperature. I also obtain a quantitative transverse Gaussian approximation uniform over states and averaging scales.

For unit coupling and $`G=(-\Delta)^{-1}`$, every such state satisfies $`m^2\ge1-3G(0)/\beta`$ and $`m=1-G(0)/\beta+O_d(\beta^{-2})`$. The transverse variance is between $`m^2`$ and one times the free-field variance. A normalized transverse average has Wasserstein error $`O_d(\beta^{-1/2})`$ for any nonnegative finite weights, even varying with temperature.

## Passing the exponential bound to all invariant states

Use the nearest-neighbour energy $`-\sum_{\langle xy\rangle}S_x\cdot S_y`$ counting edges once, and $`-\Delta`$ with diagonal $`2d`$. Let $`\mu`$ be any translation-invariant zero-field Gibbs state. For a finite real oriented bond current $`b`$ (one chosen orientation for each edge), let $`f=\nabla^* b`$ and $`X=\sum_x f_x S_x^i`$ for one component. For an even periodic box containing the support, the classical finite-torus Gaussian domination inequality gives

```math
\mathbb E_{\rm per} e^X\le \exp(\|b\|^2/(2\beta)).
```

Indeed the inverse-Laplacian quadratic form of the divergence is no greater than this current energy by orthogonal projection.

Pack a box with $`M`$ regularly spaced translates having disjoint current supports, at fixed positive density and away from the boundary. The same bound for the sum over any subset of translates has additive cost $`c=\|b\|^2/(2\beta)`$ per translate. Averaging over independent inclusion with probability $`p`$ gives

```math
\mathbb E_{\rm per}\prod_{j=1}^M (1-p+p e^{X_j-c})\le1.
```

The box marginal of $`\mu`$ is dominated by the periodic law times $`\exp(O_d(\beta|\partial\Lambda|))`$. This follows by conditioning on the exterior, comparing only the changed boundary bonds and the two partition functions, then averaging. Take the log after transfer and apply Jensen and translation invariance. Divide by $`M`$ and send the side to infinity with $`p`$ fixed:

```math
\mathbb E_\mu\log(1-p+p e^{X-c})\le0.
```

Differentiate at zero on the right (the local variable is bounded). This gives precisely the original exponential bound.

For any finite zero-sum $`f`$, minimizing over finite currents gives $`(f,Gf)`$ as the infimum energy. To see this, solve the mean-zero Neumann problem on increasing free boxes containing the support. The respective gradient currents vanish across the boundary. They are uniformly bounded in squared norm by any fixed finite flow connecting the sources. Any weak limit is curl free and has divergence $`f`$. In Fourier variables these determine the square-integrable field uniquely almost everywhere and give the Green energy. There is no energy loss: the energy on a box equals the scalar product of its gradient with the same fixed finite flow, by summation by parts. Pass to the weak limit.

For ergodic $`\mu`$ subtract the total mass of a general finite test times a large uniform box average from the test. The ergodic theorem and $`G(x)\to0`$ then give

```math
\mathbb E_\mu \exp\big(\sum_x f_x(S_x^i-\mu S_x^i)\big)\le \exp((f,Gf)/(2\beta)).\tag{1}
```

Here $`d\ge3`$. The argument uses the zero-sum test limit only after the periodic boxes have gone to infinity. Translation-extreme invariant Gibbs states are ergodic by the standard ergodic decomposition for invariant Gibbs measures.

## Order and rigidity of the transverse covariance

Rotate the mean to $`m e_3`$ with $`m\ge0`$. Summing the three single-site variances from (1) gives $`1-m^2\le3G(0)/\beta`$. In particular all extremal invariant states are ordered above this inverse temperature. Existence of invariant Gibbs states by compactness, ergodic decomposition and rotations gives every direction.

Put $`\phi_x=\sqrt\beta S_x^1`$ and $`F=\sum f_x\phi_x`$. For finite $`g`$ rotate the 1,3 plane at each site by parameter $`t g_x/\sqrt\beta`$, sending the first component infinitesimally towards the third. Denote differentiation at zero by $`D_g`$ and the derivative of the dimensionless energy by $`Z_g`$. DLR and invariance of sphere measure give $`\mathbb E D_g H=\mathbb E H Z_g`$ for smooth cylinder functions. Differentiating the bond energy twice gives

```math
\mathbb E Z_g^2=\mathbb E D_g Z_g=\sum_{\langle xy\rangle}(g_x-g_y)^2\mathbb E(S_x^1 S_y^1+S_x^3 S_y^3)\le(g,-\Delta g),\quad
\mathbb E F Z_g=m(f,g).
```

Take $`g=Gf`$ by Dirichlet-norm completion. Finite functions are dense for this potential by Fourier approximation in the weighted space with weight the Laplacian symbol, and evaluation is continuous by $`G(0)<\infty`$. Hence the scores converge in squared mean. Writing $`Q=(f,Gf)`$, we obtain

```math
m^2 Q\le\mathbb E F^2\le Q,\qquad \mathbb E(F-Z_{Gf})^2\le2(1-m)Q.
```

This holds for either transverse axis and any signed test.

The centered longitudinal variance at one site is $`O_d(\beta^{-2})`$. Indeed where $`S^3\ge0`$, $`1-S^3\le(S^1)^2+(S^2)^2`$ and fourth moments are bounded by (1). The remaining event has exponentially small probability by (1) and the mean bound. Thus $`1-m^2=2G(0)/\beta+O_d(\beta^{-2})`$ by the transverse sandwich. This proves the expansion.

## A uniform error for Gaussian averages

Normalize $`Q=1`$ and take $`f\ge0`$. Then $`f_x(Gf)_x`$ are probability weights. For a bounded smooth function $`h`$ with bounded derivative, the rotation identity gives

```math
|\mathbb E(F h(F)-h'(F))|\le \sqrt{2(1-m)}\|h\|_\infty+(1-m)\|h'\|_\infty.
```

Indeed the differentiated factor is $`\sum_x f_x(Gf)_x S_x^3\le1`$ of mean $`m`$. For a signed test replace the second coefficient by $`(1-m)\sum|f_x(Gf)_x|`$.

For a smooth 1-Lipschitz test $`u`$ and standard normal $`Z`$, the equation $`h'-xh=u-\mathbb E u(Z)`$ has the solution

```math
h(x)=-\int_0^\infty e^{-t}\mathbb E u'(e^{-t}x+\sqrt{1-e^{-2t}}Z)\,dt.
```

Differentiate the Gaussian semigroup to verify the equation. The sup norm is at most one and Gaussian integration by parts bounds the derivative by $`\mathbb E|Z|\int_0^\infty e^{-2t}/\sqrt{1-e^{-2t}}\,dt\le1`$. Approximation now gives the announced Wasserstein-1 bound with constant $`\sqrt{2(1-m)}+1-m`$. It applies, for example, to a cube average on any length scale after normalizing by the Green variance.

## Context and sources

I use finite periodic Gaussian domination from the Fröhlich–Simon–Spencer approach and the normalization of [the classical O(N) expansion paper](https://arxiv.org/abs/2302.07299), equation (3). The latter constructs a selected infinite-volume state. Compare also [Biskup's notes](https://www.math.ucla.edu/~biskup/PDFs/papers/Biskup-Prague-notes.pdf) on infrared bounds for torus states. The point here is uniformity over all ergodic Gibbs states via sparse translated tests and a rotation score approximation, without selecting the state by a field.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-635) · [arXiv 2302.07299](https://arxiv.org/abs/2302.07299) · [Source 2](https://math.caltech.edu/SimonPapers/65.pdf) · [Source 3](https://www.math.ucla.edu/~biskup/PDFs/papers/Biskup-Prague-notes.pdf)
