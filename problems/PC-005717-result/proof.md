# A unit-winding guided chiral interferometer with a certified angular phase margin

Explicit two-frequency modal design and enantiomer-odd intensity readout, including a perturbation budget for the drive, detected modes and leakage.

A TM fundamental and helical TE reference give charge one on a finite cylinder. With a fourth-order isotropic dipole response and a selected TE signal port, the first angular intensity coefficient changes sign. Under the stated joint errors the phase separation differs from pi by less than 0.2 radians.

## Local correlation

Take a circular perfectly conducting guide of radius $`a`$, a nondispersive linear index with $`nk_0a=2.5`$ at the fundamental, and length $`L=0.5a`$. Use complex phasors, radial coordinate $`r`$ in units of $`a`$, and axial phases $`e^{ibz/a}`$. Let $`u,v,w`$ be the first positive zeros of $`J_0,J_1,J_1'`$ respectively. Write $`b=\sqrt{2.5^2-u^2}`$, $`d=\sqrt{25-w^2}`$, $`h=\sqrt{25-v^2}`$.

Launch TM01 with profile $`F=A\hat z-iB\hat r`$, $`A=J_0(ur)`$, $`B=bJ_1(ur)/u`$. At the second frequency launch helical TE11 with longitudinal magnetic field proportional to $`J_1(wr)e^{i\phi}`$. Normalize its electric azimuthal component to $`J_1'(wr)e^{i\phi}`$, so its radial component is $`-iJ_1(wr)e^{i\phi}/(wr)`$. Axial factors are suppressed. The profiles follow from the transverse gradient for TM and its right-angle rotation for TE, and obey the metal wall condition.

Consider the complex interference correlation

```math
Q=E_2\cdot[(E_1^*\times E_1)(E_1\cdot E_1)]^*.
```

At $`r=1/4`$ its amplitude in unit inputs is $`2AB(A^2-B^2)J_1'(w/4)>0.05`$ and its phase advances by $`\phi+(d-2b)z/a`$ plus a constant. Thus every ring has winding one. It is a pseudoscalar invariant under time translation, so nonzero implies a locally handed trajectory.

## Generation and readout

Fill $`r\le1/4`$ with an index-matched isotropic chiral core having polarization $`\sigma\epsilon_0\eta(E_1^*\times E_1)(E_1\cdot E_1)`$ at the second frequency, $`\sigma=\pm1`$, $`\eta\ne0`$ a fourth-order coefficient in the phasor convention. A band-selective fourth-order response can form it by combining one conjugate and three positive fundamental phasors. Work to first order in conversion with negligible depletion. Project onto TE01 at twice the frequency with azimuthal field $`J_1(vr)`$. The radial factor is

```math
I=\int_0^{1/4}2AB(A^2-B^2)J_1(vr)r\,dr>0.
```

Indeed on this interval the alternating series give $`A>0.90`$, $`0\le B<0.09`$, and both first-order Bessels are positive off axis. In the signal rotating frame the axial integral is $`L e^{i(2b-h)/4}\operatorname{sinc}((2b-h)/4)`$, sinc greater than 0.96. The TE11 reference is orthogonal in azimuth to this source.

Select these two modes, analyze the azimuthal polarization on a ring, and use calibrated attenuation to give reference magnitude one and signal magnitude $`s=0.1`$. This is possible even at weak conversion by reducing the reference. The output field is $`R e^{i\phi}+\sigma S`$. Its intensity coefficient at $`+1`$ is $`\sigma R S^*`$, with visibility $`2s/(1+s^2)`$. All fixed propagation phases cancel in the enantiomer comparison.

## Tolerances

Use the following simultaneous specifications throughout the core. Allow independent intensity-scale errors of 1 percent at each input, without changing phase lock. After removing those scalar factors, allow a complex vector perturbation of norm 0.0005 on each unit profile from polarization error and another 0.0005 from mode mixing. Unit profile norms are at most one in the core by the Bessel series (for the TM mode use $`J_0^2+2J_1^2\le1`$). Thus $`Q`$ changes before scalar rescaling by at most $`(1.001)^5-1<0.006`$. The circle cannot cross zero in the straight perturbation homotopy. This covers the entire propagation interval.

The fundamental quartic vector changes in absolute norm by at most $`(1.001)^4-1`$. Its projected relative error including axial cancellation is bounded by

```math
e=\frac{((1.001)^4-1)\int_0^{1/4}J_1(vr)r\,dr}{0.96 I}<0.06.
```

The first-frequency intensity error contributes a factor in $`[0.99^2,1.01^2]`$. Specify reference port complex error at most 0.005 after scalar rescaling, and residual coherent field in the final angular analyzer bounded pointwise by 0.001 in calibrated units, including any leakage bypassing the sorter. Thus $`|R|\in[0.98,1.02]`$ and $`|S|\in[0.09,0.11]`$ with individual phase errors at most $`\arcsin(0.005),\arcsin(0.06)`$. Leakage changes the Fourier coefficient by at most $`2(1.02+0.11)0.001+10^{-6}`$. Its magnitude stays above 0.085 and even independent errors between liquids give a separation error below $`2[\arcsin(0.005)+\arcsin(0.06)+\arcsin(0.002261/0.0882)]<0.2`$ radians.

## Context and sources

The sources motivate synthetic chiral photonics and symmetry selection. The increment is a waveguide example with a lower bound on the local correlation and a common perturbation calculation through to intensity readout. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5717) · [arXiv 2610.05271](https://arxiv.org/abs/2610.05271) · [arXiv 2503.19433](https://arxiv.org/abs/2503.19433)
