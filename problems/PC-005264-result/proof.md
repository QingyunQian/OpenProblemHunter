# Reference-plane transport of a prescribed finite-delay polarization observable

Partial construction for a fixed reference plane and a separate bilinear obstruction. The empirical delay formula is assumed. Deriving it from Maxwell conservation principles remains open.

Translating a copy of the waveform from a fixed plane produces a conserved functional for any chosen local rule on that copy. Its value generally depends on the reference plane $`z_*`$, though it is constant in time at each fixed plane. Rigid translation gives plane independence. Pointwise density estimates do not bound the integrated charge without extra control. A separate finite-energy estimate is given below.

## Straightening the dispersion

Use real finite-energy source-free fields. First restrict to smooth forward waves with frequencies bounded away from zero. In complex positive-frequency notation the propagation factor is

```math
e^{i q\cdot x+i k_z(z-z_*)-i\omega t},\qquad
k_z=\sqrt{(\omega/c)^2-|q|^2}>0.
```

Here $`x`$ is transverse and $`z_*`$ is fixed. Take real parts throughout. For general Cauchy data one can first project to this branch. Indeed, for each spatial wave vector $`k`$ the positive-frequency amplitude at time $`t`$ is $`(\widehat E+i\widehat{\partial_t E}/(c|k|))/2`$ with $`\partial_t E=c^2\nabla\times B`$, and one keeps $`k_z>0`$ and restores the conjugate. All operations use field strengths.

Define a two-vector $`F`$ by replacing $`k_z`$ by $`\omega/c`$ **only in the propagation factor**, keeping coefficients, integration measure and transverse components of $`E`$. In particular it is a spatial transform on one Cauchy slice since $`\omega=c|k|`$. Equivalently, in transverse space and time Fourier variables it multiplies by $`e^{i(\omega/c-k_z)(z-z_*)}`$, unitary on each plane. It satisfies

```math
F(x,z,t)=E_\perp(x,z_*,t-(z-z_*)/c),\qquad D F=0,\quad D=\partial_t+c\partial_z .
```

The same identity holds for the delayed copy $`F_+`$ obtained by the extra spectral factor $`e^{-i\omega\Delta}`$, also accessible from a single slice.

## The current

Fix a transverse orientation. For $`u,v`$ let $`A(u,v)`$ be the signed argument of $`(u\cdot v)+i\det(u,v)`$ on a specified branch about zero, set to zero if either endpoint vanishes. For line axes use the angle modulo $`\pi`$ instead. A continuously unwrapped difference on an interval without zeros also works by translating the entire interval. Choose the same intensity normalization $`I(u)=\kappa |u|^2`$ in both measurements. Set

```math
\rho=\frac{I(F)+I(F_+)}{2c^2\Delta} A(F,F_+),\qquad j=c e_z\rho .
```

As a translated function it satisfies $`\partial_t\rho+\nabla\cdot j=0`$ even distributionally across branch changes. The conserved spatial charge is $`c`$ times the integral of the measured plane density over $`d^2x\,dt`$. For fixed nonzero delay and bounded branch this is finite when the reference waveform is square integrable, automatic for a compact cone separated from grazing incidence by Plancherel and the bounded change of spectral variable. Thus it is a conserved functional of Maxwell initial data with an explicit flux. It can be nonzero, e.g. for a narrow frequency band of circular polarization at delay below half a cycle. More precisely one may choose a real separable bandlimited envelope on the plane times a circular carrier, with transverse spectral support sufficiently small for propagation. In the line convention a delay giving carrier angle in $`(0,\pi/2)`$ has exactly that angle almost everywhere irrespective of envelope sign.

## Paraxial and instantaneous limits

Suppose $`|q|c/\omega\le\eta<1`$ and $`\omega\le W`$. With $`M`$ the integral of the absolute amplitudes (including conjugates), at both endpoints

```math
|F-E_\perp|\le e=M |z-z_*| W\eta^2/[c(1+\sqrt{1-\eta^2})] .
```

This follows by bounding the phase-factor difference by the phase difference. If both measured amplitudes exceed $`m>2e`$, each angle changes by at most $`2e/m`$ by integration on the straight interpolation. Stay more than $`4e/m`$ from a branch cut, or use a consistent lift. For a bounded branch of magnitude at most $`\pi`$ the error replacing the transported density by the empirical density is bounded by

```math
\frac{\kappa}{c^2|\Delta|}\left(2\pi M e+4M^2 e/m\right).
```

Thus the reduction is exact on the reference plane or for collinear waves, and controlled on fixed propagation distances at fixed delay. It need not hold across a diffraction length or at ambiguous endpoints. Separated pulses can be compared across a dark gap via endpoint angles without assigning a winding in the dark.

For smooth nonvanishing data the limit at zero delay is $`\kappa\det(F,\dot F)/c^2=I(F)\dot\phi_F/c^2`$. For the measured waveform take the paraxial limit first, or apply the field estimate also to time derivatives with an extra factor $`W`$. In a collinear transverse wave $`B=e_z\times E/c`$ and $`\partial_z E=-\dot E/c`$. Inserting these into $`(\epsilon_0 E\cdot\nabla\times E+B\cdot\nabla\times B/\mu_0)/2`$ gives $`\epsilon_0\det(E,\dot E)/c`$, fixing the proportionality to Lipkin chirality with the chosen intensity units.

## Why straightforward polarization of a quadratic law fails

On collinear waves vary the entire waveform linearly so its endpoints are $`(1,0)`$ and $`(1,s)`$. Two independent temporal interpolation functions suffice and Maxwell imposes no relation on those transverse values. Any quadratic density, even with linear derivatives, shifts and linear filters, is polynomial of degree at most two in $`s`$. The target is proportional to $`(2+s^2)\arctan s=2s+s^3/3+O(s^5)`$ near zero. This also rules out a pointwise limit of quadratic rules on this family since values at three distinct points determine the polynomial. It explains the nonlinear ingredient. Many other translated functionals are conserved by this construction, so conservation alone cannot derive the empirical choice uniquely.

## Changing the reference plane

The delay formula is an input. In fact the same transport equation conserves any integrable function of finitely many translated copies. It gives no selection principle for this one. Changing $`z_*`$ changes the input waveform by physical propagation. Rigid translation in transverse space and time and a fixed proper rotation of the transverse vectors preserve the charge by a change of variables. A common scalar rescaling with an inverse volume Jacobian for its squared modulus also suffices. Another exact example is the line convention with a fixed linear polarization direction and arbitrary scalar diffraction. Both plane charges then vanish. Without such restrictions the construction depends on the chosen plane. Plane-by-plane intensity conservation does not fix a nonlinear delayed angle.

A size estimate can be given with an explicit bad-set cost. For a plane separation $`l`$ let $`U,V`$ be the first plane waveform and its delayed copy and $`U',V'`$ those of the other plane after removing the trivial time shift. All norms below integrate over transverse space and time. Write $`N=\|U\|_2`$. The cone and bandwidth assumptions above give
```math
 \|U'-U\|_2,\|V'-V\|_2\le dN,\qquad
 d=\min\{2,|l|W\eta^2/[c(1+\sqrt{1-\eta^2})]\}
```
by Plancherel, with all four waveform norms equal to $`N`$. Let $`w=(|U|^2+|V|^2)/2`$. For $`0<\delta<1/2`$ call a point bad if either relative endpoint error exceeds $`\delta`$, either original vector vanishes or the angle lies within $`4\delta`$ of a branch cut. Put $`B=\int_{\rm bad} w`$. The integrated weight change obeys $`\int|w'-w|\le2dN^2`$ by Cauchy–Schwarz. On the good set the lifted angle changes by at most $`4\delta`$, elsewhere by at most $`2\pi`$. Therefore
```math
 |Q(z_*+l)-Q(z_*)|\le
 \frac{\kappa}{c|\Delta|}\big[(2\pi d+4\delta)N^2+2\pi B\big].
```
This requires control of the weight near zeros and branch changes to be informative. The fixed-distance pointwise density error alone cannot be integrated over an unbounded plane and time axis to give such a bound.

## Context and sources

The review by Neufeld et al. gives the multiscale motivation. Angular spectrum propagation and translation of a collinear wave are standard. The contribution is a charge on Maxwell Cauchy data, its approximation bound and a test separating the desired angle dependence from polarized quadratic currents. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5264) · [arXiv 2503.19433](https://arxiv.org/abs/2503.19433)
