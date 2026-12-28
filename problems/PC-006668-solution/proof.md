# Partial Vlasov–Poisson examples with prescribed level densities and v-only smoothing

Diffusion in w would mix the indicator B as well. Conditional on its positive value β, changing variables in the product gives ρ(η) = ∫ρ_g(η/β) μ(dβ)/β. A density proportional to 1/β near zero can restore an inverse tail by substituting z = η/β, even with an algebraic edge of g. The examples require the specified order of limits and v-only diffusion.

Here is one weak-smoothing limit with **two** outcomes. Both start from a single positive level, can have the same perturbed pair of longitudinal beams and the same time-dependent self-consistent electric field, and have the same initial positive-level content. The difference is the transverse filling fraction of the initial waterbag. The limit yields an inverse law with a logarithmic correction for one family and violates the inverse-power criterion for the other.

## Dynamics and data

Use three $`2\pi`$-periodic coordinates $`(x,y,z)`$, velocities $`(v,w,u)\in\mathbb R^3`$, a uniform neutralizing background of density one, and dimensionless electron acceleration $`\mathbf a`$ with $`\nabla\cdot\mathbf a=\int f\,d^3v-1`$, zero curl and zero mean. Use weak **anisotropic** smoothing $`\nu\partial_v^2 f`$ in the Vlasov equation. This choice allows a direct solution in an invariant class. No assumption of stochastic decorrelation will be needed.

Let $`B_0(y,w)`$ be an indicator of bounded velocity support with $`\int B_0\,dy\,dw/(2\pi)=1`$. For instance take intervals about $`w=\pm W`$ with each half-width $`(1+\delta\cos y)/4`$, $`0<\delta<1`$ and $`W>1`$. This generates a nonzero self-consistent field. Let $`g:\mathbb R\to[0,1]`$ be a continuous compactly supported profile of unit integral, smooth near the level roots under consideration. Choose


```math
f_0=B_0(y,w)\,{\bf1}_{[0,1]}(u)
\,{\bf1}\{0\le (x+2\pi u)\bmod 2\pi <2\pi g(v)\}.
```


This is binary, bounded, compact in velocity. Its positive-level density measure is exactly $`\delta_1`$. In particular the inverse law below is absent initially.

Let $`B(t,y,w)`$ solve the nonlinear one-dimensional periodic system

```math
\partial_t B+w\partial_y B+A\partial_w B=0,\qquad
\partial_y A=\int B\,dw-1,\qquad \int A\,dy=0.
```

It stays an indicator of the same phase area. To recall why this construction works even for the indicated discontinuous data, regularize the one-dimensional periodic force kernel by positive smooth approximate identities. The periodic primitive of the delta minus its mean is bounded, so the accelerations are bounded uniformly by mass. The characteristic flows preserve area, hence the density bound and velocity support bound $`|w|\le W_0+C t`$ give a uniform spatial Lipschitz bound for the forces on each finite time interval. The continuity equation and bounded current on that interval give a uniform time Lipschitz bound as well, since $`\partial_t A`$ is minus the regularized current plus its spatial average. The regularized flows exist by the Lipschitz characteristic integral equation with this fixed smooth kernel. Compactness and continuous dependence yield limiting forces and flows on finite intervals, then for all times by diagonal extraction. The limiting flow preserves area and pushes the initial data to a solution of the displayed Poisson equation by weak convergence. These facts suffice without convergence of $`B`$ at large time.

Let $`P_\nu(t,\theta,v)`$ solve

```math
\partial_t P_\nu+v\partial_\theta P_\nu=\nu\partial_v^2 P_\nu,\qquad
P_\nu(0,\theta,v)={\bf1}_{[0,2\pi g(v))}(\theta\bmod 2\pi).
```

Then

```math
f_\nu=B(t,y,w){\bf1}_{[0,1]}(u)\,P_\nu(t,x+2\pi u,v),
\qquad\mathbf a=(0,A,0)
```

is an **exact** solution. Indeed the transport and smoothing terms separate. Integration in $`u`$ gives the angular mean of $`P_\nu`$ at each $`x`$ and its integral in $`v`$ is one. Thus the only charge fluctuation is the full nonlinear longitudinal one, and no external field has been prescribed. Conversely integration in $`x`$ and the area identity for $`B`$ give, at every positive level,


```math
\rho_\nu(\eta,t)=\frac1{2\pi}\int d\theta\,dv\,\delta(P_\nu(t,\theta,v)-\eta).
```


This identity first holds for measures on $`(0,\infty)`$. We will obtain pointwise densities at regular levels.

## A limit after filamentation

Set $`t_\nu=\nu^{-1/2}`$ and first let $`\nu\downarrow0`$ at fixed $`0<\eta<1`$. This has $`\nu t_\nu\to0`$ but $`\nu t_\nu^3\to\infty`$. Collisionless streaming produces the phase $`\theta-vt`$, hence velocity spacing $`2\pi/t`$. The diffusion width $`\sqrt{\nu t}`$ covers many such filaments while shrinking on the initial beam scale. Ordinary order-one diffusion of a macroscopic velocity profile has not occurred.

Write $`p_k(v)`$ for the initial angular Fourier coefficients. The exact coefficient at time $`t`$ is


```math
(P_\nu)_k(t,v)
=e^{-\nu k^2t^3/12}e^{-ikvt/2}
e^{\nu t\partial_v^2}\!\left(e^{-ikvt/2}p_k(v)\right).
```


Fourier transformation in $`v`$ gives the damping integral $`\nu\int_0^t(\zeta+ks)^2ds=\nu t(\zeta+kt/2)^2+\nu k^2t^3/12`$, proving the formula. Since $`|p_k|\le1`$, the nonzero modes tend to zero uniformly even after one velocity derivative. Indeed their derivative bound is

```math
C\left(|k|t+(\nu t)^{-1/2}\right)e^{-\nu k^2t^3/12}
```

by the heat kernel derivative bound, summable with sum tending to zero. The zero mode is $`e^{\nu t\partial_v^2}g`$. It tends uniformly to $`g`$, and in $`C^1`$ near each simple root of $`g=\eta`$ by localization of the Gaussian.

For a fixed positive regular level with finitely many roots there is a positive gap to that level outside small neighborhoods of the roots, including near infinity. Uniform convergence excludes all other roots. On each neighborhood $`C^1`$ control gives exactly one root for each angle, with derivative converging uniformly to that at the limiting root. The one-dimensional change of variables now gives the pointwise result

```math
\rho(\eta)=\lim_{\nu\downarrow0}\rho_\nu(\eta,t_\nu)
=\sum_{g(v)=\eta}|g'(v)|^{-1}.
```

No exchange of the weak-smoothing and low-density limits has been made.

## Two explicit laws

In each case put $`g(v)=g_0(v/\lambda)`$ with $`\lambda=(\int g_0)^{-1}`$, and set $`g_0=0`$ for $`|s|\ge1`$.

* **Flat edge.** Take $`g_0(s)=\exp(1-1/(1-s^2))`$ inside the support. With $`L=1+\log(1/\eta)`$,

```math
\rho(\eta)=\frac{\lambda}{\eta L^2\sqrt{1-1/L}} .
```

Thus $`\rho(c\eta)/\rho(\eta)\to c^{-1}`$ for every fixed $`c>0`$. The logarithm makes the content integrable at zero as required for the finite limiting support.
* **Algebraic edge.** Take $`g_0(s)=(1-s^2)^p`$ with $`p>1`$. Then

```math
\rho(\eta)=\frac{\lambda\,\eta^{1/p-1}}{p\sqrt{1-\eta^{1/p}}},
\qquad \frac{\rho(c\eta)}{\rho(\eta)}\longrightarrow c^{1/p-1}.
```

For example $`p=2`$ gives $`-1/2`$.

In both examples all levels in $`(0,1)`$ are regular and the density limit is taken only after the dynamical limit. At any fixed time, removing smoothing first would instead recover the original binary measure away from zero.

This establishes emergence and failure in the specified classes, including a nonzero self-consistent longitudinal sector. The transverse filamentation is driven by shear. Longitudinal rearrangements, however complicated, preserve their area and drop out here. These examples show why force-free transverse filamentation with weak smoothing in v alone and bounded compact initial support alone cannot force a universal exponent. They do not predict the exponent for generic one-dimensional turbulent two-stream data or for isotropic collisional relaxation.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
