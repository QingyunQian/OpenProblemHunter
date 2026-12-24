# A signed leading term for smooth potential truncation in the grazing collision operator

The tagged kinetic subproblem and the collision defect on a smooth nonlinear profile. This treats a cutoff of the potential itself. It does not compare the original deterministic many-particle trajectories.

For $`s>3`$ the angularly averaged operator defect is of order $`R^{-s-1}`$ with an explicit nonzero coefficient in the tagged momentum mode. Omitted large-impact collisions alone cost only $`O(R^{2-2s})`$. I also obtain a finite-time tagged estimate in a Maxwellian bath for smooth solutions.

## Scattering difference

Take a fixed smooth nonincreasing cutoff $`0\le\chi\le1`$ equal to one through 1 and zero from 2 on. For relative speed $`u>0`$ put $`a^s=4\kappa/u^2`$, using reduced mass one half. Write $`V=(a/r)^s`$ or $`V_R=(a/r)^s\chi(r/R)`$ for potential divided by relative energy. On the allowed branch invert $`\rho=r\sqrt{1-V(r)}`$ and set $`L=\log(r/\rho)`$, with subscript $`R`$ for the cutoff. This coordinate is strictly increasing. The deflection angle for impact parameter $`b`$ is

```math
\theta=2b\int_b^\infty\frac{-L'(\rho)}{\sqrt{\rho^2-b^2}}\,d\rho .
```

Indeed angular momentum conservation gives the half-orbit integral $`b\int_b^\infty d\log r/\sqrt{\rho^2-b^2}`$, whose free part is $`\pi/2`$. The angles are in $`[0,\pi]`$. Both are bounded by $`C\min(1,(a/b)^s)`$ since for $`\rho\ge 2a`$ one has $`|L'|\le C a^s\rho^{-s-1}`$ by implicit differentiation, also for the cutoff.

When $`R\ge4a`$, $`D=L-L_R`$ vanishes below $`R\sqrt{1-(a/R)^s}`$, is nonnegative, and is bounded above on its support by $`C(a/\rho)^s`$. For fixed $`y>0`$,

```math
R^s D(Ry)\longrightarrow \tfrac12 a^s y^{-s}(1-\chi(y)).
```

This follows directly from $`L=-\log(1-V(r))/2`$ and $`r/\rho\to1`$. For $`b<R/2`$ integration by parts gives the opposite sign from simply discarding distant collisions:

```math
\theta-\theta_R=-2b\int_b^\infty D(\rho)\frac{\rho\,d\rho}{(\rho^2-b^2)^{3/2}}.
```

Thus $`|\theta-\theta_R|\le C b a^s/R^{s+1}`$ there, and for fixed $`b,u`$ the scaled difference tends by domination to $`-b a^s I_\chi`$, where $`I_\chi=\int_1^\infty y^{-s-2}(1-\chi(y))dy>0`$.

## Averaging and the slow-velocity sector

For incoming velocities $`v,w`$ let $`P(\theta)`$ be the uniform azimuthal average of a test function of

```math
v'=(v+w)/2+(u/2)(\cos\theta\,\widehat{v-w}+\sin\theta\,e),
```

where $`e`$ is a transverse unit vector. For a bounded gradient and Hessian, $`P'(0)=0`$ and $`|P'(\theta)|\le C(u+u^2)\theta`$. This holds with a polynomial factor in $`1+|v|+|w|`$ for polynomially growing derivatives. Define $`K=2\pi u\int_0^\infty b(P(\theta)-P(0))\,db`$ and likewise $`K_R`$. Then

```math
R^{s+1}(K-K_R)\longrightarrow -2\pi u a^s I_\chi\int_0^\infty b^2P'(\theta(b))\,db .
```

Here and in the bounds suppress the polynomial weight. On $`b<R/2`$ the integrable majorant after scaling is $`C u(u+u^2)a^s b^2\min(1,(a/b)^s)`$, with integral $`C u(u+u^2)a^{s+3}`$. The condition $`s>3`$ is used precisely here. On $`b\ge R/2`$ and $`R\ge4a`$ the unscaled defect is at most $`C u(u+u^2)a^{2s} R^{2-2s}`$. After scaling this vanishes and obeys the same integrated majorant. Finally if $`R<4a`$, bound both full integrals by $`C u(u+u^2)a^2`$ using the squared angle estimate and use $`R^{s+1}\le (4a)^{s+1}`$. The resulting majorant behaves as $`O(u^{-6/s})`$ at zero and is locally integrable against three-dimensional relative velocity. Thus the limit also holds after integration against a smooth rapidly decreasing pair density, including the weak nonlinear collision term with a product profile. For spatial integration assume corresponding integrable envelopes.

The limiting coefficient is genuine. For the velocity vector test $`P'(\theta)=-(v-w)\sin\theta/2`$. Projecting on $`v-w`$ gives strictly positive limiting defect for every nonzero pair. With a centered Maxwell bath and a shifted Maxwell tracer of the same variance the coefficient along the shift stays positive by pairing opposite relative velocities. Smooth compactly supported approximations preserve strictness by dominated convergence.

## A finite-time corollary

In a fixed Maxwellian bath $`M`$ write the tracer density as $`M p`$ (space may be periodic). By conservation of kinetic energy and reversal of elastic scattering the forward collision operator on this ratio is $`\int M(w)K[p]\,dw`$. This also follows by exchanging the incoming and outgoing relative directions at fixed angle in the uniform sphere measure. For a smooth non-cutoff solution with polynomial derivative bounds uniform up to time $`T`$, the preceding estimates give $`O(R^{-s-1})`$ in $`L^2(M\,dv\,dx)`$ for the forcing error, since the slow-speed singularity is integrable and convolution with $`M`$ has polynomial growth at most. Subtract the equations with common initial data. Transport is skew and the cutoff collision generator is nonpositive by the same reversal (minus half the integrated squared increment). The norm of the difference is therefore bounded by $`C T R^{-s-1}`$ uniformly through time $`T`$. This estimate uses derivatives only of the non-cutoff trajectory, without a uniform derivative assumption on the cutoff solution.

## Context and sources

The question is motivated by the long-range extension in the problem card and the survey arXiv:2602.04407. Egginton and Theil, [arXiv:1712.04557](https://arxiv.org/abs/1712.04557), Lemma 2.2, already control the deflection change under truncation for power decay with exponent greater than two. Their Remark 2.3 and Section 5 give the corresponding qualitative collision-operator convergence. This includes the inverse powers considered here at the scattering level. The additional conclusions here are the signed leading coefficient at order $R^{-s-1}$, its nonvanishing in the tagged momentum mode, and the smooth finite-time Maxwellian-bath estimate. The stronger particle-level limit uses separate hypotheses. Here the leading term comes from the change to trajectories penetrating the cutoff. No earlier Commons solution was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5209) · [arXiv 2602.04407](https://arxiv.org/abs/2602.04407) · [arXiv 1712.04557](https://arxiv.org/abs/1712.04557)
