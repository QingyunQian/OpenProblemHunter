# An exact spatial stress cutoff can separate from the viscosity length in three dimensions

The comparison of the two lengths at fixed observation time divided by relaxation time. I solve a compressible, overdamped transient-stress model and give a criterion for whether a solid-like signal is even visible.

At $`t=h\tau_\alpha`$, for every fixed contrast in $`(0,1)`$ the outer fourth-harmonic cutoff is asymptotic to an explicit constant times $`\sqrt{Gt/\zeta}`$ when the viscosity scale $`l=o(\sqrt{Gt/\zeta})`$. If $`l`$ dominates this scale, the maximum contrast is $`O((Gt/\zeta)^2/l^4)`$. A passive example has a cubic inverse viscosity tail in wave number, $`l\propto\tau_\alpha^{1/3}`$, and a spatial cutoff proportional to $`\tau_\alpha^{1/2}`$.

## Experiment and equations

Use three spatial dimensions, $`\tau=\tau_\alpha`$ and $`t=h\tau`$ with $`h>0`$ fixed. In an infinite medium let the symmetric transient stress $`S`$ obey

```math
\zeta v=\nabla\cdot S,\qquad
\partial_t S=C\,{\rm sym}\nabla v-\tau^{-1}H(l|\nabla|)S,
\qquad C E=2GE+\lambda\,{\rm tr}(E)I.
```

Here $`G,\zeta>0`$, $`R=(\lambda+2G)/G>4/3`$ is fixed and finite, $`H(s)=(1+s^2)^{p/2}`$ for fixed $`p>0`$, and $`l\ge0`$. This is a transient elastic subsystem with local drag and relaxing bulk stress. There is no additional conserved density pressure or momentum equation. These assumptions matter for the long-distance cancellation below. Under free decay the energy $`\int S:C^{-1}S/2`$ decreases at rate

```math
\int\zeta |v|^2+\tau^{-1}\int S:C^{-1}H(l|\nabla|)S\ge0
```

by integration by parts. The point impulse is interpreted distributionally by approximation. With velocity controlled externally, the steady shear viscosity is $`G\tau/H(lq)`$ by the second equation. This irreducible constitutive viscosity excludes the substrate force. Its inverse half-height wave number is $`l/\sqrt{2^{2/p}-1}`$ for $`l>0`$.

Set $`S_{xy}=S_{yx}=\delta_0`$ at time zero with other entries zero, representing a localized pure plastic shear up to sign and normalization. On the equator $`(r\cos\phi,r\sin\phi,0)`$ measure the coefficient $`s_4(r,t)`$ of $`\cos(4\phi)`$ in $`S_{xy}`$, with coefficient convention $`\pi^{-1}\int_0^{2\pi}`$. Define

```math
A=Gt/\zeta,\quad C_R=\frac{15}{16\pi}(1-1/R),\qquad
P(r)=-e^h r^3 s_4(r,t)/C_R .
```

This removes both the elastic $`r^{-3}`$ law and uniform Maxwell decay. For $`0<\theta<1`$ use the **outermost** radius with $`P(r)\ge\theta`$. Declare the signal absent if this set is empty. The choice avoids confusing inner smoothing with the end of the elastic pattern.

## Exact propagator and normalization

Write $`n=q/|q|`$ for a wave vector direction, $`u=A|q|^2`$. Strip off the common factor $`\exp[-hH(l|q|)]`$. The traction $`S n`$ then evolves with transverse and longitudinal factors $`e^{-u}`$ and $`e^{-Ru}`$, as follows by contracting the stress equation with $`n`$. Its initial value is $`(n_y,n_x,0)`$. Integrating the shear equation with this traction gives the stripped Fourier response

```math
1-(n_x^2+n_y^2)(1-e^{-u})+4n_x^2 n_y^2 F(u),
\qquad F(u)=1-e^{-u}-(1-e^{-Ru})/R .
```

Only the last term contributes to azimuthal order four. The cancellation $`F'(0)=0`$ would be lost by dropping the longitudinal part. With $`Q=|q|^2`$ one has

```math
F(AQ)/Q^2=\int_0^A ds\int_s^{Rs} e^{-vQ}dv
=\int_0^{RA}W_A(v)e^{-vQ}dv,\qquad W_A(v)=(\min(v,A)-v/R)_+
```

for positive $`v`$. For $`l=0`$ invert with $`4\partial_x^2\partial_y^2`$ acting on $`(4\pi v)^{-3/2} e^{-r^2/(4v)}`$. The fourth harmonic multiplies this heat kernel by $`-r^4/(32v^4)`$. Thus replacing $`W_A(v)`$ by $`(1-1/R)v`$ gives exactly $`P=1`$ at positive $`r`$, using $`\Gamma(7/2)=15\sqrt{\pi}/8`$. This also computes the static elastic normalization by taking $`A`$ infinite in the stripped solution.

Put $`x=r/\sqrt A`$, $`w(s)=(\min(1,1/s)-1/R)_+/(1-1/R)`$. Changing variables to $`y=r^2/(4v)`$ yields

```math
P_0(x)=\int_0^\infty w\left(\frac{x^2}{4y}\right)\frac{y^{5/2}e^{-y}}{\Gamma(7/2)}dy .
```

This continuous function decreases strictly from one to zero. For every two positive radii the interval of $`y`$ where the first weight is positive and the second zero has positive measure. Thus the cutoff constant $`x_\theta`$ solving $`P_0(x_\theta)=\theta`$ exists uniquely. The large-radius tail is bounded by the gamma tail above $`x^2/(4R)`$.

## Uniform separation theorem

Let $`\epsilon=l/\sqrt A`$. In rescaled Fourier variables $`k=\sqrt A\,q`$ the fourth azimuthal part of the stripped response, after restoring the extra relaxation relative to uniform decay, is

```math
M_\epsilon(k)=-\frac12
\frac{k_x^4-6k_x^2 k_y^2+k_y^4}{|k|^4}
F(|k|^2) B(\epsilon k),\qquad B(k)=\exp[-h(H(|k|)-1)] .
```

Azimuthal projection commutes with Fourier inversion. The singularity is removable since $`F(u)=O(u^2)`$. The contrast equals $`-x^3/C_R`$ times the inverse transform at $`(x,0,0)`$ using inverse measure $`d^3k/(2\pi)^3`$.

As $`\epsilon\to0`$, $`\partial_{k_x}^4 M_\epsilon\to\partial_{k_x}^4 M_0`$ in $`L^1`$. Indeed on the unit ball derivatives are uniformly bounded for $`\epsilon\le1`$. Outside it, terms with $`j`$ derivatives on $`B`$ are bounded by a constant times $`|k|^{-4+j}|k|^{-j}`$, since $`B`$ is Schwartz. Pointwise convergence and integrability in dimension three finish the argument. Fourier differentiation, distributionally also at $`\epsilon=0`$, now bounds the contrast error by $`o(1)/x`$ uniformly for $`x>0`$. In particular for every fixed $`\delta>0`$ the entire region $`x\ge\delta`$ converges uniformly, so there are no stray outer crossings. The outer cutoff divided by $`\sqrt A`$ tends to $`x_\theta`$. The same proof allows a radially symmetric smooth compactly supported unit source of width $`o(\sqrt A)`$ by multiplying by its rescaled Fourier transform.

In the opposite limit put $`z=\epsilon k`$. The factor of $`\epsilon^{-3}`$ from the inverse transform cancels against $`x^3`$ upon writing $`x=\epsilon X`$. The rescaled multiplier is a constant times

```math
\epsilon^{-4}(z_x^4-6z_x^2z_y^2+z_y^4) B(z)
\int_0^1 ds\int_s^{Rs}e^{-v|z|^2/\epsilon^2}\,dv .
```

It and its first three derivatives have $`L^1`$ norms $`O(\epsilon^{-4})`$ for $`\epsilon\ge1`$ by the Schwartz decay. Three derivatives absorb $`X^3`$, giving the asserted uniform bound even for the absolute contrast. At constant positive $`\epsilon`$ all rescaled profiles are fixed, so any nonempty outer cutoff and the viscosity length have the same power. Equal powers alone do not fix their ratio.

## What the three powers measure

* In the event-count argument discussed by Dyre, with independent Poisson events of intensity $`1/(a^3\tau)`$, the probability that a ball of radius $`r`$ is quiet over a sound crossing is $`\exp[-4\pi r^4/(3a^3 c\tau)]`$. Fixed probability gives the fourth root for fixed microscopic spacing $`a`$ and speed $`c`$. This tests survival during propagation. Observation for a fixed fraction of $`\tau`$ is a different protocol.
* In the viscosity matching argument, a $`q^{-3}`$ intermediate law as in Furukawa matched to $`G\tau`$ gives the cube root if the prefactor divided by $`G`$ stays constant. In the present law choose $`p=3`$, $`l=l_0(\tau/\tau_0)^{1/3}`$. The coefficient $`G\tau/l^3`$ indeed stays fixed for fixed $`G`$. The source of the wave number dependence in this example is prescribed constitutive relaxation. It need not be Furukawa's microscopic mechanism.
* For local drag with fixed $`G/\zeta`$, the spreading length is proportional to the square root, consistent with the diffusive stress scale discussed by Vogel, Zippelius and Fuchs. The preceding cubic example satisfies $`\epsilon\to0`$, so this same medium gives two distinct exponents. Varying $`G/\zeta`$ changes the spatial exponent as well. A fit to the real-space signal can independently test the gamma profile and its predicted dependence on $`R`$.

The assumptions do not single out a universal cooling law. Extending this calculation to a momentum-conserving molecular liquid would require new dynamics and independent constraints on the temperature dependence of the coefficients.

## Context and sources

Dyre discusses the competing powers. Furukawa studies the Eulerian viscosity and Vogel, Zippelius and Fuchs the diffusive stress mode (abstract linked). My contribution is the real-space contrast formula and a uniform separation theorem with both lengths present in the same constitutive law. I found no previous Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3230) · [arXiv 2311.14460](https://arxiv.org/abs/2311.14460) · [arXiv 1911.05997](https://arxiv.org/abs/1911.05997) · [Source 3](https://www.mendeley.com/catalogue/c2128155-21eb-3e70-9758-d3cc53c2f937/)
