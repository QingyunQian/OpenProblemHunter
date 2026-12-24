# An exact Dirac boost intertwiner and the longitudinal correction to thermal recoil

Which boost energy is quadratic in transverse momentum, and what extra condition is needed to turn a boost-channel thermal ratio into the inertial recoil ratio?

At all transverse momenta the force-corrected Dirac boost splits unitarily into $`m_\perp^2/(2F)`$ plus a universal longitudinal operator. This gives the desired KMS exponent on matched longitudinal channels. I derive the correction for unmatched channels, show why a nonzero translation recoil does not generally preserve the matching, and prove that every fixed transverse sector has the full real wedge spectrum.

## Field-corrected charge

Choose the force to point along positive $`x`$, write $`F=|eE|>0`$, $`a=F/m`$, and use rapidity as dimensionless Rindler time. At fixed transverse momentum vector $`q`$ put $`M_q=\beta m+\alpha_\perp\cdot q`$, $`\mu_q^2=m^2+|q|^2`$. Work first on the full Cauchy line at laboratory time zero. In the static gauge the Dirac Hamiltonian and the boost charge at that instant are

```math
H_q=h_q-Fx,\qquad h_q=\alpha_x p+M_q,\qquad K_q=\tfrac12\{x,h_q\}-\tfrac12Fx^2.
```

The half in the potential is important. The kinetic boost in the constant force field needs the gauge compensator. Indeed the rapidity generator in the right wedge has potential $`-F\rho^2/2`$: the coupling one-form $`Fx\,dT`$ at laboratory time $`T`$ differs from $`F(x\,dT-T\,dx)/2`$ by $`d(FTx/2)`$. With $`(T,x)=\rho(\sinh\eta,\cosh\eta)`$ the latter is $`F\rho^2 d\eta/2`$. On the initial slice the kinetic boost is the symmetrized free generator, including the spinor half-density term $`-i\alpha_x/2`$. Equivalently, using $`[x,p]=i`$ one checks $`[K_q,H_q]=ip`$, $`[K_q,p]=iH_q`$, $`[p,H_q]=iF`$. Squaring $`H_q`$ gives the exact identity

```math
2F K_q=\mu_q^2+p^2-H_q^2.
```

All these identities hold on Schwartz spinors.

## A common longitudinal representation

In longitudinal momentum space solve the matrix initial-value problem

```math
U_q'(p)=-i(\alpha_xp+M_q)U_q(p)/F,\qquad U_q(0)=I.
```

Hermiticity makes this multiplication unitary. It and its inverse preserve Schwartz space because every derivative grows at most polynomially. Direct differentiation cancels the free term in $`H_q=h_q(p)-iF\partial_p`$. Thus

```math
U_q^*pU_q=p,\quad U_q^*H_qU_q=D=-iF\partial_p,\quad U_q^*K_qU_q=(\mu_q^2+C)/(2F),\qquad C=p^2-D^2.
```

These are also identities of the closures from the common core. For example, after $`p=\sqrt F\,u`$, $`C/F`$ is $`u^2-(-i\partial_u)^2`$, a real quadratic generator essentially self-adjoint on the Schwartz core. One verification uses finite Hermite sums: the matrix changes index by at most two with coefficients bounded by a constant times index plus one, so repeated applications to each basis vector are bounded by $`B^n n!`$ for a suitable vector-dependent $`B`$. The analytic vector criterion applies. This construction includes the full positive and negative kinetic-energy spinor space.

Consequently the unitary $`J=U_{q'}U_q^*`$ preserves both longitudinal translation generators between the two sectors, and

```math
a(K_{q'}J-JK_q)=\frac{|q'|^2-|q|^2}{2m}\,J.
```

The equation concerns a quantum intertwiner, with no assumption of simultaneous sharp values of the noncommuting generators $`p,H_q`$. Matching just the spectral parameter of $`C`$ is already sufficient for this energy difference. Classically the stationary radial orbit gives a useful check. At radial momentum zero the boost Hamiltonian is $`\rho\mu_q-F\rho^2/2`$, stationary at $`\rho=\mu_q/F`$ with value $`\mu_q^2/(2F)`$. This is a barrier top, so stationarity is not a confining ground-state selection principle.

## Why the longitudinal condition matters

In the common representation suppose a recoil map translates $`p,D`$ by constants $`b,d`$ in conjugation, as a Weyl displacement does. Its effect on $`C`$ is then

```math
C\longmapsto C+2bp-2dD+b^2-d^2.
```

The correction cannot vanish identically unless $`b=d=0`$, as is seen by commuting it with $`D`$ and $`p`$. In particular even a null displacement need not preserve the matching. This calculation tests a possible kinematic argument. It does not replace the emission matrix element by a unitary displacement.

There is a second distinction. Multiplication by $`U_q`$ in momentum space need not be local in the wedge. On the right initial half-line $`x=\rho>0`$, pass from $`L^2(d\rho)`$ to $`L^2(ds)`$ by $`\psi\mapsto e^{s/2}\psi(e^s)`$ with $`s=\log\rho`$ in fixed length units. The wedge rapidity generator becomes

```math
K_q^R=-i\alpha_x\partial_s+e^s M_q-Fe^{2s}/2.
```

The derivative half-density has canceled. For any real $`\lambda`$, let $`w`$ be a unit $`+1`$ eigenvector of $`\alpha_x`$ and let $`\chi`$ be smooth of norm one supported in $`(-1,1)`$. Put

```math
f_L(s)=L^{-1/2}\chi((s+L^2)/L)e^{i\lambda s}w.
```

The residual norm is at most $`\|\chi'\|/L+\mu_q e^{-L^2+L}+F e^{-2L^2+2L}/2`$. The sequence escapes weakly to zero. Hence every real $`\lambda`$ lies in the essential spectrum for any self-adjoint realization extending the compact core. No choice of transverse momentum alone selects one boost frequency. The same conclusion holds after rescaling to physical time by $`a`$.

## What the thermal argument actually computes

Assume stationary channels coupled to a wedge KMS radiation bath, with paired adjoint transitions, matching phase-space factors and no unaccounted populations. For dimensionless boost energies $`\lambda,\lambda'`$ the forward weight divided by its reversed weight is $`e^{-2\pi(\lambda'-\lambda)}`$, by Fourier detailed balance for a KMS two-point function. Label wedge channels by $`c=2F\lambda-\mu_q^2`$ and similarly $`c'`$. This labeling requires no identification of the full-line intertwiner with a wedge-local current. With normalized positive reverse weight $`\nu`$ on the paired channels and finite nonzero total reverse rate the inclusive ratio is

```math
\frac{P_f}{P_r}=e^{-\pi(|q'|^2-|q|^2)/F}\int e^{-\pi(c'-c)/F}\,d\nu.
```

Thus the precise extra condition is a unit exponential moment. Diagonal support suffices but is not necessary. Equal reverse weights at offsets $`\pm h`$ give $`\cosh(\pi h/F)>1`$ for $`h\ne0`$, despite exact channel-by-channel detailed balance. Even zero mean offset is insufficient. Conversely the desired factor is exact at arbitrary $`q,q'`$ under matching. Since $`a=F/m`$ the matched physical energy is exactly the quadratic recoil in the question. The low-momentum expansion of $`\mu_{q'}-\mu_q`$ explains only the small-recoil coincidence.

To finish the inertial problem by this route one must first establish the paired stationary representation for the actual charged scattering states and inclusive photon measurement, and then prove the moment identity or account for compensating factors outside it. Vacuum thermality on the wedge provides neither input by itself. This leaves room for a dynamical thermal derivation beyond low momentum.

## Context and sources

The Unruh review and the transverse fluctuation paper motivate the question. The mass-squared exponential itself has important precedents in the electric-field ion and charged scalar calculations of hep-th/9603057 and hep-th/9706030. The result here is an operator reduction for a spinor in the prescribed field, a distinction between full-line and wedge matching, and a test on the reverse-channel measure. No earlier Commons submission was found for this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1192) · [arXiv 0710.5373](https://arxiv.org/abs/0710.5373) · [arXiv 2201.10457](https://arxiv.org/abs/2201.10457) · [arXiv hep-th/9603057](https://arxiv.org/abs/hep-th/9603057) · [arXiv hep-th/9706030](https://arxiv.org/abs/hep-th/9706030)
