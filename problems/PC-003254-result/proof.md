# An adaptive Pastur theorem and a two-way quartic-tail criterion at KHGPS minima

The Hessian law at the actual disorder-dependent minima, including any minima selected by the prescribed flow. I characterize all subsequential spectra in terms of the diagonal marginal, with a converse for the integrated low-frequency law and a density theorem under a local density hypothesis.

Almost surely a single Pastur rule holds simultaneously for all sequences of local minima. A nonzero integrated quartic frequency law is equivalent to strict stability of the scalar equation and a shifted diagonal tail of exponent $`5/2`$. A diagonal density $`c x^{3/2}(1+o(1))`$ at that shift gives the frequency prefactor $`2c/\lambda^{5/2}`$ with stability margin $`\lambda`$.

## Uniformity despite selection

Let $`W`$ be the zero-diagonal symmetric Gaussian coupling matrix and put $`d_i=\kappa_i+Ax_i^2/2`$. Write $`\nu_N`$ for the empirical law of $`d_i`$ and $`\mu_N`$ for that of Hessian eigenvalues, before taking square roots. All statements are for fixed positive parameters.

Almost surely $`\|W\|`$ is eventually bounded by a deterministic constant, for example by a sphere net and a Gaussian tail with a sufficiently large constant. At any stationary point put $`r=(N^{-1}\sum_i x_i^4)^{1/4}`$. Pairing the stationary equation with $`x`$ gives

```math
(A/6)r^4\le h r+\|W\|r^2.
```

Hence $`r`$ and both empirical second moments are bounded uniformly. In particular $`\max d_i=O(\sqrt N)`$. At minima $`\mu_N`$ is supported on the nonnegative axis.

On one event of probability one, along every subsequence on which $`\nu_N\Rightarrow\nu`$, we have $`\mu_N\Rightarrow\mu`$ with Stieltjes transform

```math
m(z)=\int{d\mu(y)\over y-z}=\int {d\nu(d)\over d-z-J^2m(z)}\qquad(\Im z>0).
```

Here are details of uniformity. First fix any deterministic diagonal $`D`$ and $`z`$ with $`\eta=\Im z>0`$. Let $`R=(W+D-z)^{-1}`$, $`m_N=N^{-1}\operatorname{Tr}R`$. As a function of the independent standard Gaussians, $`m_N`$ has Lipschitz constant at most $`\sqrt2 J/(N\eta^2)`$ by the resolvent identity and Hilbert–Schmidt Cauchy. In the Schur complement for $`R_{ii}`$ the quadratic form in the deleted row has conditional mean $`J^2\operatorname{Tr} R^{(i)}/N`$ and conditional mean square fluctuation at most $`2J^4/(N\eta^2)`$ by Wick pairing. Interlacing changes the normalized resolvent trace by $`O(1/(N\eta))`$ using the same denominator $`N`$. Gaussian concentration also gives $`\mathbb E|m_N-\mathbb E m_N|=O_z(1/N)`$. Replacing the quadratic form by $`J^2\mathbb E m_N`$ therefore costs $`O_z(N^{-1/2})`$ in mean absolute error of the diagonal resolvent, since both denominators have imaginary magnitude at least $`\eta`$. Averaging gives the approximate equation for $`\mathbb E m_N`$, uniformly in deterministic $`D`$.

Take the mesh $`1/N`$ on $`[0,N]^N`$. At each fixed positive accuracy, Gaussian concentration for real and imaginary trace parts gives failure probability at most $`4\exp(-c_z N^2)`$ per mesh point, absorbing the accuracy in the constant. The mesh costs $`\exp(O(N\log N))`$. Borel–Cantelli and Lipschitz continuity in the diagonal sup norm (constant $`\eta^{-2}`$ for the trace) imply the residual of the empirical equation goes to zero uniformly. Intersect countably many accuracies and dense spectral parameters. Only now insert the selected diagonal. Tightness gives subsequential passage, and uniqueness follows by subtracting two equations and applying Cauchy–Schwarz, since for each solution

```math
J^2\int |d-z-J^2m|^{-2}d\nu=J^2\Im m/(\eta+J^2\Im m)<1.
```

Conversely $`\mu`$ determines $`\nu`$ by the identity theorem applied on the image of the nonconstant analytic function $`z+J^2m(z)`$. Thus convergence of the frequency law is equivalent to convergence of $`\nu_N`$.

## The shift forced by stability

On the negative real axis $`m`$ is real, positive, increasing. In the upper half-plane the preceding identity implies $`|m|\le1/J`$. Hence

```math
a=J^2m(0-)\in(0,J],\qquad \operatorname{supp}\nu\subset[a,\infty).
```

Indeed $`z+J^2m(z)`$ maps the negative axis increasingly onto $`(-\infty,a)`$ with derivative at least one. Local analytic inversion extends the transform of $`\nu`$ through this interval with real values, since the local inverse preserves the upper side. Stieltjes inversion proves the support claim. Let $`\tau`$ be the law of $`d-a`$ and $`I_j=\int x^{-j}d\tau`$. Monotone convergence gives $`I_1=a/J^2`$, and the preceding imaginary-part inequality gives $`J^2I_2\le1`$ by taking boundary limits. Put $`\lambda=1-J^2 I_2`$.

In particular for each fixed $`b<a`$ the fraction of sites with $`\kappa_i\le b`$ but $`x_i^2<2(a-b-\epsilon)/A`$ tends to zero for every $`\epsilon>0`$, by the closed-set bound for the empirical diagonal. This constraint holds even though $`x`$ and $`W`$ are dependent.

## Integrated law in both directions

For $`K>0`$ I claim

```math
\mu([0,\omega^2])\sim K\omega^5
 \quad\Longleftrightarrow\quad
 \lambda>0\ \text{ and }\ \tau([0,s])\sim K\lambda^{5/2}s^{5/2}.
```

For $`t>0`$ set $`u=t+J^2(m(0-)-m(-t))`$. Then $`m(-t)=\int(x+u)^{-1}d\tau`$. Differentiating on the negative axis gives

```math
m'(0-)=I_2/(1-J^2I_2),
```

interpreted as infinity at zero margin. A quintic cumulative frequency law implies finite derivative. For $`\lambda>0`$ we have $`u/t\to1/\lambda`$, and with

```math
R_\sigma(t)=\int {t^2\over x^2(x+t)}d\sigma(x)
```

the two first-order expansions give the exact relation $`R_\mu(t)=R_\tau(u)/\lambda`$. Indeed $`u-t=J^2(I_2 u-R_\tau(u))`$.

For any such positive measure $`\sigma`$ with finite inverse second moment, $`\sigma([0,s])\sim B s^{5/2}`$ is equivalent to $`R_\sigma(t)\sim (5\pi/2)B t^{3/2}`$. To see both directions, integrate by parts to pass to the weighted measure $`d\zeta=x^{-2}d\sigma`$, with cumulative asymptotic $`5B\sqrt{s}`$, or reverse by integrating $`x^2d\zeta`$. The transform $`R_\sigma(t)/t^2`$ is its Stieltjes integral. For clarity, the rescaled measures $`t^{-1/2}\zeta(t\,dy)`$ have transforms at $`q>0`$ tending to $`(5\pi/2)B q^{-1/2}`$ under the claimed remainder asymptotic. They have local mass on $`[0,M]`$ at most $`C\sqrt M`$ by the transform at $`tM`$ and finiteness for large arguments. This bound controls the transform tails by dyadic summation, giving vague subsequential limits uniquely identified by these transforms as $`(5B/2)y^{-1/2}dy`$. The same bound from the cumulative law proves the forward direction by integration. This proves the equivalence, using also that $`u(t)`$ is continuous strictly increasing near zero.

## Density upgrade

Suppose $`\lambda>0`$ and $`\tau`$ has density $`c x^{3/2}(1+o(1))`$ near zero, $`c>0`$. Use $`w=x+iv`$ and

```math
z(w)=a+w-J^2\int (s-w)^{-1}d\tau(s).
```

For $`v=b x^{3/2}`$ uniformly on compact positive $`b`$ intervals,

```math
\int {d\tau(s)\over(s-x)^2+v^2}=I_2+\pi c/b+o(1).
```

On $`[x/2,2x]`$ scale by $`s=x+vy`$ and dominate by a multiple of $`(1+y^2)^{-1}`$, and outside use domination by $`4/s^2`$. Thus the unique positive solution $`v(x)`$ making $`z(w)`$ real satisfies $`v(x)\sim\pi J^2 c x^{3/2}/\lambda`$ by monotonicity. Also $`z(w)=\lambda x+o(x)`$ there. Indeed the transform remainder after constant and linear terms is $`w^2\int s^{-2}(s-w)^{-1}d\tau`$ of size $`O(x^{3/2}\log(1/x))`$ by the same split (on $`s>2x`$ integrate $`O(s^{-3/2})`$ near zero).

The boundary is regular. At the solution $`\partial_v\Im z=2J^2v^2\int |s-w|^{-4}d\tau>0`$, so the real image increases with $`x`$ by the Cauchy–Riemann equations and covers a right neighborhood of zero. Local inversion into the upper $`w`$ half-plane gives the actual transform by uniqueness there for upper $`z`$. The eigenvalue density is $`v/(\pi J^2)`$ at the image point by Stieltjes inversion. Changing variables to frequency gives $`D(\omega)\sim 2c\lambda^{-5/2}\omega^4`$. Determining this input density from the dynamics remains necessary.

## Context and sources

[Lerner and Bouchbinder](https://arxiv.org/abs/2108.13859) motivate the law. [The recent KHGPS analysis](https://arxiv.org/abs/2611.27564) discusses Pastur theory and the diagonal edge mechanism. I use that mechanism, prove uniform applicability despite adaptive selection, and give a converse without assuming a smooth diagonal law. No replica or cavity independence assumption is used.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3254) · [arXiv 2108.13859](https://arxiv.org/abs/2108.13859) · [arXiv 2611.27564](https://arxiv.org/abs/2611.27564)
