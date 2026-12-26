# Marginal minima by a transverse determinant and a scalar constraint

I count minima, with the **continuous** spectrum touching zero in the limit, by the first-moment Kac–Rice exponent. I also compute the joint exponent at fixed signal curvature. This separates the transverse determinant, the signal diagonal and the off-diagonal couplings. The last two cannot in general be replaced by a test on the diagonal alone.

The distinction is important in the signal extension proposed at the end of [Kent-Dobias](https://arxiv.org/pdf/2407.02082) and in [the four-index approach](https://arxiv.org/pdf/2606.28298). The spiked GOE cost in the pure-polynomial case has antecedents in [Ben Arous et al.](https://arxiv.org/pdf/1711.05424) and [Piccolo](https://arxiv.org/pdf/2312.12323). Here the result is for general smooth signal dependence and a possibly mixed covariance, with a random bulk shift correlated with energy. The derivation also gives the signal curvature of the rare stabilized states. For approaches to typical counts see [Ros et al.](https://arxiv.org/abs/1804.02686). A first moment cannot in general establish a typical positive count.

## Prescription

Use a smooth isotropic Gaussian field as in the question with

```math
f_0=f(1)>0,\quad p=f'(1)>0,\quad v=f''(1)>0,\quad
s_0=\sqrt v,\quad D=p+v-p^2/f_0\ge0 .
```

The field and signal are assumed regular for one-point Kac–Rice, for example a smooth spherical mixture with a nonzero degree at least two, and $`g`$ smooth. Work at $`|m|<1`$. If the tangent bulk has zero width it is outside this edge regime. At the exact poles stationarity has probability zero for a nondegenerate tangent gradient. Define


```math
h=e+g(m),\qquad d=m g'(m)-p h/f_0,\qquad
r=(1-m^2)g''(m)/s_0 .
```


The answer for the log expected count divided by $`N`$ is


```math
\boxed{\displaystyle
\Sigma_{\rm edge}(e,m)=1+\frac12\log\frac{(1-m^2)v}{p}
-\frac{h^2}{2 f_0}-\frac{(1-m^2)g'(m)^2}{2p}
-\frac{(2s_0-d)^2}{2D}-I(r) .}
\tag{1}
```


At $`D=0`$ the shift penalty is zero if $`d=2s_0`$, infinite otherwise. The nonnegative penalty due to the signal is


```math
I(r)=
\begin{cases}
0,& r\le 1,\\
(r^2-1)/4-(r-1)+\tfrac12\log r,& r>1 .
\end{cases}
\tag{2}
```


More precisely count stationary points of positive definite Hessian in open windows of radius $`\epsilon`$ about the specified energy density and overlap, with Hessian trace per tangent degree within $`\epsilon`$ of $`2s_0`$. Take the log expectation per degree first as $`N\to\infty`$ (upper and lower limits), then let $`\epsilon\downarrow0`$. The trace condition pins the continuous lower edge at zero because the limiting semicircle radius is $`2s_0`$. This convention does not demand an exact zero eigenvalue at finite $`N`$, which would generically be a null event. A separated *positive* eigenvalue is allowed.

Resolving also the signal Rayleigh quotient $`w`$ of the Hessian divided by $`s_0`$, in its own shrinking window, replaces $`I(r)`$ by


```math
\mathcal I_r(w)=\frac{(w-2+r)^2}{4}
 +\sup_{\theta\ge0}\left\{-\theta w+
 \frac12\int_{-2}^2\log\left(1+\frac{2\theta}{2+x}\right)\rho(dx)\right\},
\quad w>0 ,
\tag{3}
```


where $`\rho(dx)=\sqrt{4-x^2}\,dx/(2\pi)`$. The cost is infinite for $`w\le0`$. The minimizing curvature is $`2-r`$ for $`r\le1`$ and $`1/r`$ for $`r>1`$.

## Field conditioning

At a point on the sphere take the first orthonormal tangent vector along the projected signal, $`u=(s-mx)/\sqrt{N(1-m^2)}`$. In orthonormal coordinates the tangent gradient of the noise has covariance $`pI`$ and is independent of the value and Hessian. The noise Hessian has covariance with the noise value $`-p\delta_{ij}`$ and covariance with itself

```math
N^{-1}\big[v(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})+
(p+v)\delta_{ij}\delta_{kl}\big].
```

For example use the chart $`(y,\sqrt{N-|y|^2})`$ with axis through the point. Its metric has zero first derivative there. In the normalized dot product of two such chart points the quadratic increment is $`(y\cdot z-(|y|^2+|z|^2)/2)/N`$, and the mixed biquadratic term is $`|y|^2|z|^2/(4N^2)`$. Differentiating $`Nf`$ gives the stated covariances. The signal contributes tangent gradient $`-\sqrt{N(1-m^2)}g' u`$ and Hessian $`m g'I-(1-m^2)g''uu^T`$.

Conditioning on noise value $`Nh`$ and zero total tangent gradient therefore gives

```math
\mathcal H=s_0(G+t I-r uu^T),\qquad
s_0t=d+\sqrt{D/N}\,Z ,
\tag{4}
```

where $`G`$ is $`(N-1)`$-dimensional GOE with off-diagonal variance $`1/N`$ and diagonal variance $`2/N`$, and $`Z`$ is independent standard normal. This law also proves $`D\ge0`$ in the large-dimension limit. The trace per degree differs from $`s_0t`$ by a deterministic $`O(1/N)`$ and a Gaussian of standard deviation $`O(1/N)`$. Fixed discrepancies have probability $`\exp[-\Omega(N^2)]`$. The determinant does not compensate this tail. For example its square is bounded by $`(\operatorname{Tr}\mathcal H^2/(N-1))^{N-1}`$ with expectation at most exponential in $`N`$ by the Gaussian moments in (4), uniformly for compact energy and overlap sets.

The area at overlap $`m`$ gives exponent $`\tfrac12\log(2\pi \mathrm e(1-m^2))`$ from the sphere area and the factor $`(1-m^2)^{(N-3)/2}`$. The gradient density contributes $`-\tfrac12\log(2\pi p)-(1-m^2)g'^2/(2p)`$. The energy and shift densities give the remaining two Gaussian penalties in (1). It remains to compute the conditional determinant **times** the positivity indicator.

## Integrating out the transverse directions

Resolve (4) along $`u`$ and its orthogonal complement. In units $`s_0`$ this gives

```math
\mathcal H/s_0=
\begin{pmatrix}w&z^T/\sqrt N\\ z/\sqrt N&B\end{pmatrix},
\quad w=t-r+\sqrt{2/N}\,Z_1,\quad B=tI+G_\perp ,
```

where $`Z_1,z`$ have independent standard normal entries independent of $`G_\perp`$. For $`B>0`$ set $`X=z^TB^{-1}z/N`$. The exact dimensionless determinant with the indicator is

```math
{\bf1}_{B>0}\det B\,(w-X)_+ .
\tag{5}
```

This filters even a single negative direction. It is not enough to constrain the limiting fraction of negative eigenvalues.

For $`t>2`$ define $`\Phi(t)=\int\log(t+x)\rho(dx)`$ and

```math
J_t(w)=\sup_{\theta\ge0}\{-\theta w+[\Phi(t+2\theta)-\Phi(t)]/2\}.
```

At fixed $`w>0`$ the exponent of (5) is $`\Phi(t)-J_t(w)`$. The argument below also handles approaching the edge.

**Upper bound.** For any fixed $`\theta>0`$ use $`a_+\le e^{N\theta a}/(\mathrm e N\theta)`$ on the last factor. Conditional Gaussian integration gives the product of the eigenvalue weights

```math
y\,(1+2\theta/y)^{-1/2},\qquad y=\lambda(B)>0 ,
```

times $`e^{N\theta w}/(\mathrm e N\theta)`$. To take expectations at exponential scale, cap each log weight from below by its value at a small $`\delta>0`$ and extend constantly below that point. This is globally Lipschitz in $`y`$. The sum has Gaussian concentration with bounded variance proxy independent of $`N`$ by Hoffman–Wielandt and the $`N^{-1/2}`$ entry scale. In detail, the sum is at most $`\sqrt{N-2}`$ times the Lipschitz constant times the Frobenius distance in its difference bound. Passing to the independent standard Gaussians cancels that square root. Its log exponential moment differs from its mean by $`O_\delta(1)`$. The mean divided by $`N`$ tends to the corresponding semicircle integral, using the GOE semicircle law and bounded second moments. This proof is uniform for shifts tending to 2 from either side. Take the edge limit before removing the cap. The edge log singularity is integrable. Optimizing over $`\theta`$ gives the bound including $`\theta=0`$ by continuity. For $`w\downarrow0`$ the cost diverges, by taking arbitrarily large fixed $`\theta`$.

**Lower bound.** First hold $`t>2`$ fixed. With probability tending to one, $`B`$ has a gap to zero by GOE edge convergence, and its spectral averages above converge. Diagonalize $`B`$ and tilt the law of $`z`$ by $`e^{-N\theta X}`$ divided by its expectation. The new variances are $`y/(y+2\theta)`$ and $`X`$ concentrates at

```math
G(t+2\theta)=\Phi'(t+2\theta),\qquad
G(a)=\frac{a-\sqrt{a^2-4}}2 ,
```

since its conditional variance is $`2N^{-2}\sum_y(y+2\theta)^{-2}`$. If $`w>G(t)`$ take no tilt. Otherwise choose $`\theta`$ so the limiting value is slightly below $`w`$. Restrict $`X`$ to a small interval around this value, with a fixed positive margin below $`w`$. The factor $`w-X`$ is then bounded below, and undoing the tilt contributes exponent

```math
\theta G(t+2\theta)-[\Phi(t+2\theta)-\Phi(t)]/2
```

up to an arbitrarily small error. Sending the margin to zero recovers $`-J_t(w)`$. The transverse determinant gives $`\Phi(t)`$. All lower estimates hold in sufficiently small open neighborhoods at positive gap and margin. This uses only the usual Gaussian Wigner semicircle and spectral edge limits, not a spiked-eigenvalue large-deviation theorem.

Take $`t\downarrow2`$ inside the count windows. When $`D=0`$ and $`d=2s_0`$ this is done by slightly **decreasing** the energy, since $`\partial_e d=-p/f_0<0`$. The shift and trace windows can be nested with any fixed smaller radius to accommodate this choice. The functions $`\Phi(t)`$ and $`J_t(w)`$ are continuous from above at 2 for $`w>0`$ (the optimizer is bounded on compact positive $`w`$ intervals). The upper bound holds along any sequence shrinking to the target edge. Gaussian tails of $`w`$ allow restriction to a compact interval before optimization, by (5) and the determinant moment estimate. The scalar density of $`w`$ costs $`(w-t+r)^2/4`$, yielding (3) in the limit. Finally $`\Phi(2)=1/2`$, either by direct integration or by integrating $`G`$ and matching $`\log t`$ at infinity. The determinant scale adds $`\log s_0`$. Combining with the area and densities yields (1).

## Evaluation and physical interpretation

The tilt is zero for $`w\ge1`$ at the edge. For $`0<w<1`$ it solves $`G(2+2\theta)=w`$, hence $`\theta=(w+1/w-2)/2`$. The derivative of (3) is $`(w-2+r)/2-\theta`$, and strict convexity gives the stated minimizer. For $`r>1`$ the derivative of the optimized cost with respect to $`r`$ is $`(r+1/r-2)/2`$. Integrating from 1 proves (2). Integrating over the signal diagonal before optimizing gives the equivalent single supremum

```math
I(r)=\sup_{\theta\ge0}\{(r-2)\theta-\theta^2+
 [\Phi(2+2\theta)-\Phi(2)]/2\}.
```


For a typical unfiltered Hessian at the edge a detached eigenvalue below zero solves the secular equation $`1=rG(2-\lambda)`$ in width units. This follows from the matrix determinant lemma and orthogonal invariance, which makes the squared resolvent projections average to the semicircle weights away from the support. Thus for $`r>1`$ the eigenvalue is $`2-r-1/r`$. Its squared signal overlap is $`1-1/r^2`$ by normalizing the resolvent eigenvector. For $`r<-1`$ the analogous detached eigenvalue is above the upper edge and needs no penalty. A linear $`g`$ does not itself generate a spike.

For an example let $`f(q)=(q^3+q^4)/2`$, $`g(m)=r s_0 m^2/2`$ and $`m=0`$. Then $`p=7/2,v=9,D=1/4`$ and $`e=-12/7`$ puts the typical bulk edge at zero. The exponent before the positivity filter is $`0.00284305`$ (the area, field densities and bulk log determinant contribution). At $`r=1.5`$ the unfiltered projected curvature is positive, $`0.5`$, yet the isolated eigenvalue is negative. The true annealed minimum exponent is $`-0.01238950`$. Even the expected number in sufficiently small windows is exponentially small. Thus omitting one unstable direction can reverse the counting conclusion.

[The checks](check.py) include both optimizations, the mixed-field example and finite-matrix tests of (5). The result concerns the annealed marginal count. It does not assert accessibility by a particular dynamics or a value for a quenched logarithm.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
