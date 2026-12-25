# No projector derivatives in the PAL source and a nonzero high-damping bias with a rotating projector

Part 1 at the invariant expansion in the question. Part 2 for a nonconstant family, including a bounded observable with strictly positive limiting coefficient. Also a general growth bound for energy-domain correctors. The general limit and the specified 2D limit remain open.

At order two all derivatives of the projector in the forcing cancel. Removing a centered quadratic leaves a friction-independent third Hermite source. A rotating rank-one projector in dimension three gives a residual configurational error whose first variation is a strictly positive integral even at infinite directional damping.

## Weighted adjoint and defect

Let $`\pi`$ denote joint Gibbs and $`\mu`$ its position marginal. Put $`u=\nabla U,H=\nabla^2 U,T=\nabla^3U`$, $`A=p\cdot\nabla_q,B=-u\cdot\nabla_p,D=A+B`$ and

```math
O=-\Gamma p\cdot\nabla_p+\beta^{-1}\Gamma:\nabla_p^2.
```

Stars below are adjoints in $`L^2(\pi)`$. Thus $`D^*=-D,O^*=O`$. The mean-zero relative density coefficient solves

```math
(-D+O)f_2=\frac{\beta}{12}T[p,p,p]-\frac{\beta}{4}p^THu-\frac{\beta}{8}O(p^THp),\qquad c_2=\langle\varphi,f_2\rangle_\pi.
```

The entire extra forcing over scalar base friction is

```math
\frac{\alpha}{4}\{\beta p^THPp-\operatorname{tr}(HP)\}.
```

The coefficients of every derivative of $`P`$ are zero. The solution itself generally has no such independence.

To see the cancellation let $`s=h/2`$, $`R_s=e^{s A^*}e^{s B^*}1`$. Pulling back the Gibbs density by the two shears gives

```math
\log R_s=-\beta[U(q-sp)-U(q)+s p\cdot u(q-sp)+s^2|u(q-sp)|^2/2].
```

The linear term cancels, leaving

```math
R_s=1+\tfrac12\beta s^2(p^THp-|u|^2)+\beta s^3(p^THu-T[p,p,p]/3)+O(s^4).
```

The full adjoint one-step defect on 1 is the outer $`e^{s B^*}e^{s A^*}`$ acting on $`e^{2sO}R_s-R_{-s}`$. The bracket already starts at degree three. Only a single frozen $`O`$ on the quadratic coefficient can contribute at that order. Thus the outer derivatives cannot differentiate the friction there. Divide by $`h^3`$ and negate to obtain the equation by invariance. These finite jets can also be paired with smooth compactly supported tests using Gaussian moments. Equivalently for a centered observable solve the continuous backward equation and pair with the negative defect coefficient. In that dual argument one requires the usual weak expansion for the Poisson tests.

For $`\alpha=0`$, put $`a=\beta p\cdot u`$. The right side is

```math
-D(B+A/2)a/12-(-D+O)Da/8.
```

Indeed the Hamiltonian pieces combine to $`D(A+B/2)a/12`$. This is exactly the reference O-BA-B-O equation followed by the BAOAB correction $`-Da/8`$ in (2.27), with the same centered convention.

## Removing the stiff forcing

Write $`f_2=-\beta(p^THp-\operatorname{tr}H/\beta)/8+g`$. Then

```math
(-O+D)g=S=\tfrac\beta{24}\{T[p,p,p]-3p\cdot\nabla\operatorname{tr}H/\beta\}.
```

The removed term averages to zero at each position. The right side is a pure third momentum chaos. In particular every quadratic potential has zero configurational coefficient for any projector.

For an energy-domain solution let $`m=\mathbb E_p g,r=g-m`$. The energy identity and momentum Gaussian Poincaré inequality give

```math
\gamma_0\|r\|^2+\alpha\|P\nabla_p g\|^2/\beta\le\langle r,S\rangle.
```

In particular the microscopic remainder is bounded. Also $`j=\mathbb E_p[p g]`$ is divergence free in the weighted position measure by testing with functions of $`q`$. For $`\psi`$ solving $`(-\Delta+\beta u\cdot\nabla)\psi=m`$, test with $`p\cdot\nabla\psi`$. Then

```math
0=\langle j,\Gamma\nabla\psi\rangle+\|m\|^2/\beta-\langle r,p^T\nabla^2\psi\,p\rangle.
```

The scalar friction term drops out. Under the stated coercive example the position Poincaré inequality follows by the Lyapunov test $`e^{a|q|^2}`$ for small $`a`$ and a local ball inequality (integrate the negative generator applied to this weight divided by the weight against a squared test, bound by the Dirichlet form by completing the square, and subtract the ball mean). Consequently $`\|\nabla\psi\|+\|\nabla^2\psi\|\le C\|m\|`$ by integration by parts and the identity $`\|m\|^2=\|\nabla^2\psi\|^2+\beta\langle\nabla\psi,H\nabla\psi\rangle`$. Gaussian integration by parts gives $`Pj=\mathbb E_p[P\nabla_p g]/\beta`$. Thus $`\|m\|\le C(1+\sqrt\alpha)`$. This estimate explains the difficulty with taking limits of the pressure term. For full scalar damping the current pairing is exactly zero and $`\|r\|=O(1/(\gamma_0+\alpha))`$, recovering vanishing.

## An admissible nonzero limit

Take $`\beta=1,\gamma_0=2`$, $`q=(x,y,z)`$, and

```math
U=|q|^2/2+\epsilon\cos z,\qquad P=vv^T,\quad v=(\cos x,\sin x,0).
```

The residual $`z`$ oscillator is independent in both the continuous dynamics and every split step. The source $`S=\epsilon\sin z\,(p_z^3-3p_z)/24`$ depends only on this pair, so the configurational bias for $`\varphi=\cos z`$ is independent of $`\alpha`$ and equals its one-dimensional value. I show it is nonzero for sufficiently small positive $`\epsilon`$.

At zero perturbation the centered $`g`$ is zero. In the harmonic Gaussian space the first variation is $`(-O+D_0)^{-1}[\sin z\,{\rm He}_3(p_z)]/24`$. Here is justification for differentiation. The harmonic inverse is bounded on mean-zero functions by integration of its OU semigroup: the drift matrix exponential at critical damping has norm bounded by $`C(1+t)e^{-t}`$, and on each positive Gaussian chaos the contraction is bounded by its first-chaos norm by tensor powers. The energy identity also bounds the momentum derivative of this inverse. Thus the perturbation $`\epsilon\sin z\,\partial_{p_z}`$ composed with the inverse and followed by harmonic centering is bounded by $`C|\epsilon|`$. A Neumann series solves the projected equation. The missing constant vanishes by integrating against the perturbed Gibbs state, whose density ratio is bounded. Recenter there, which leaves the first variation unchanged.

By adjoint semigroup duality the derivative of $`c_2`$ is

```math
\frac1{24}\int_0^\infty (te^{-t})^3 e^{-1}\sinh((1+t)e^{-t})\,dt>0.
```

Indeed the unperturbed forward coordinate at time $`t`$ has coefficients $`(1+t)e^{-t},te^{-t}`$ on the initial position and momentum. Gaussian integration by parts three times on the initial momentum differentiates cosine to sine. Two standard Gaussian positions of correlation $`a`$ have sine-product mean $`e^{-1}\sinh a`$. This gives a finite strictly positive limiting error for a genuinely nonconstant projector, while leaving the nonseparable benchmark unresolved.

## Context and sources

I use the PAL setting of Leimkuhler and Whalley and compare with Leimkuhler, Matthews and Stoltz, arXiv:1308.5814v3 Theorem 2.8 (2.27), whose numbering differs from the card. I add a direct density-ratio proof, a pressure estimate, and a nonvanishing example. I found no earlier Commons solution.

[Proposal #6280](https://github.com/OpenRSI-Foundation/physics-commons/issues/6280) · [arXiv 2606.26881](https://arxiv.org/abs/2606.26881) · [arXiv 1308.5814](https://arxiv.org/abs/1308.5814)
