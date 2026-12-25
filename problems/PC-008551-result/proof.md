# A conditional four-site muon model and limits from smooth local fields

Partial consistency test for a prescribed orbital reset, magnetic disorder and longitudinal decoupling. Neither the field dependence nor the large coherence coupling is derived for this material.

The rise with transverse field is imposed by $`\Theta=0.84+4B_c^2`$ K. The illustrative 1.44 enhancement ratio assumes a coefficient 0.035 against 0.040 on the diagonal. A smooth distant dipole control bounds the additional scale below 0.00061 per microsecond for the stated geometry. Compatibility of the nearly mixed orbital at 2 K with the actual muon levels remains unresolved.

## What symmetric hopping cannot do

Let $`R`$ rotate four oxygen-adjacent sites cyclically. If the c-axis field is the same on the four sites and strictly site diagonal, it is a scalar on their span. Neither changes of hopping nor of orbital populations affect that field. Even for unequal diagonal fields, fast averaging with equal populations fixes their mean. These restrictions matter when interpreting static decoupling.

## A different local-state channel

Let $`|s\rangle`$ be the uniform ring orbital. Use a reset generator on the orbital alone with rates $`g`$ toward $`|s\rangle\langle s|`$ and $`h`$ toward $`I/4`$. Each reset generator is the corresponding trace-and-prepare channel minus identity. The stationary site probabilities are all $`1/4`$, and the expectation of $`C=(R+R^\dagger)/2`$ is $`f=g/(g+h)`$. A field matrix element between neighboring orbitals enters through this symmetry-allowed operator. Assume a quenched signed amplitude $`X`$ with unit Cauchy scale, independent from muon to muon, and directions

```math
u=(\pm\sqrt p,\pm\sqrt p,c),\quad c=0.375,\quad p=(1-c^2)/2
```

equally populated. Take the spin precession vector in inverse microseconds to be $`X u(0.040 I+0.035 C)`$. This uses electronic or nuclear fields already present in the environment. The orbital dynamics alone supplies no magnetic moment.

In the fast-reset limit the effective vector is $`aXu`$, $`a=0.040+0.035f`$. Indeed the commuting orbital observable is redrawn at Poisson resets, with integrated variance at fixed $`X`$ bounded by $`2t(0.035X)^2/(g+h)`$. Averaging the bounded spin signal is legitimate by first truncating $`X`$ and then removing the truncation. One must not use an untruncated second moment of the Cauchy law. Fast orbital relaxation here coexists with a static effective magnetic distribution.

As an explicit rate hypothesis set $`h/g=(T/\Theta)^5`$, $`\Theta=0.84+4B_c^2`$ K with c-axis field in tesla. It describes a temperature-dependent randomizing channel and even-in-field enhancement of coherent trapping. The field scale is an input, not the bare muon Zeeman energy. Such a strong variation would require a field-sensitive environment. The one-fifth point of the excess is $`4^{1/5}\Theta`$, giving 1.11, 1.14, 1.32, 2.43 and 6.39 K at 0, 0.08, 0.2, 0.5 and 1 T. This crossover proxy is distinct from a fitted onset. The source reports close zero and 80 mT onsets near 1.1 K, an increase beyond about 2 K at 0.5 T and little variation in the measured 1 T window.

## Spin tests

For initial x polarization the zero-field projection is $`p+(1-p)e^{-at}`$. In high c-axis transverse field the rotating envelope tends to $`e^{-cat}`$ by the Cauchy characteristic function. The high-field limit follows for fixed $`X`$ by expanding the total frequency and then bounded convergence. Typical internal frequencies are below 0.08 versus about 68 at 80 mT. A finite-window rate $`-\log P(t)/t`$ gives a change between the two saturated limits divided by $`0.035c`$ of 1.48 at one microsecond and 1.44 at 2.2, in the reported 1.4 to 1.5 range. It falls to 1.29 at six microseconds, a falsifiable consequence. This comparison concerns the extra exponential channel with independent backgrounds removed.

With longitudinal angular frequency $`b`$ along x the loss of polarization is the average over $`y=aX`$ of

```math
\frac{(1-p)y^2}{d^2}(1-\cos dt),\qquad d^2=b^2+2b\sqrt p\,y+y^2.
```

Either sign gives the same average. Its all-time upper bound is $`2as(b+as)/(b^2+2abs+a^2)`$ for $`s=\sqrt{1-p}`$, obtained by replacing the oscillating factor by two and integrating the two Lorentzians by partial fractions. At 2 K take $`a\simeq0.040`$. At eight microseconds the numerical losses at 0, 1 and 5 mT are about 0.156, 0.024 and 0.007. The field-independent electronic amplitude distribution thus passes a separate decoupling test. Measuring the late-time zero-field tail and an independent bound on the orbital overlap would distinguish this mechanism from a change of moment density.

## What would be needed microscopically

The reset steady state is a mixture of the uniform pure orbital and the maximally mixed state. If interpreted thermally with the three orthogonal orbitals degenerate, the required bright-to-dark gap satisfies
```math
 \Delta=k_BT\log[(1+3f)/(1-f)] .
```
At zero field and 2 K the assumed law gives $`f=0.01290`$, or $`\Delta\simeq0.0088`$ meV. The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/7049#issuecomment-8057965696) estimates a first excitation around 23 meV from a one-dimensional ring comparison to the spacing and barrier of [arXiv:2611.27240](https://arxiv.org/abs/2611.27240). That scale would freeze a thermal orbital at 2 K. The reset need not be thermal, but requires an unexplained source of mixing if that large gap applies. The postulated change in $`\Theta`$ is 1 K at 0.5 T and 4 K at 1 T. This is not justified by the bare muon field scale.

For a quantitative spatial control retain the axial field component of a point magnetic dipole oriented normal to a planar ring and located on its axis at height $`d`$. Suppose all four orthonormal orbitals are confined to a disk of radius $`R`$ in the plane. The component divided by its on-axis value is $`b(y)=(1-y^2/2)/(1+y^2)^{5/2}`$, $`y=\rho/d`$, from the dipole field. For $`R/d\le0.1`$ the multiplication operator lies between $`b(0.1)`$ and one. Orthogonal compression preserves these bounds, and a uniform field gives zero off-diagonal coupling. The matrix $`a_0 I+c_1 C`$ has extremal eigenvalues $`a_0\pm |c_1|`$, so
```math
 |c_1|\le a_0[1-b(R/d)]/[2b(R/d)].
```
Take $`R=2`$ angstroms, $`d=20`$ angstroms and normalize the diagonal to 0.040 per microsecond. Even allowing the full field variation gives $`|c_1|\le0.000607`$. The maximal coherence-induced increment for $`0\le f\le1`$ is about 1.52% of the diagonal, less than 1.74% of the assumed increment. The ratio of two tiny changes can remain large. It is the absolute additional scale that fails here. This control concerns one field component and one explicitly distant source, not a bound on a nearby contact or transferred hyperfine interaction. The latter would need its own orbitals and field calculation.

## Context and sources

I use Table I and Figs. 3, 5, 6 of the normal-state muon study as comparison targets. The increment is an explicit orbital channel, common-distribution prediction and a fitting-window discriminator. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8551) · [arXiv 2611.27240](https://arxiv.org/abs/2611.27240) · [arXiv 2402.12117](https://arxiv.org/abs/2402.12117)
