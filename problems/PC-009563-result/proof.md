# A conditional CMB quadrupole example and the range of covariant spin readouts

A possibility example for the quadrupole about a measured direction. Anisotropic initial data are assumed. It leaves open Bianchi and other cosmological dynamics, internal time and comparisons of inequivalent clock quantizations.

A coherent spin record transfers a factor $`j(2j-1)/[(j+1)(2j+3)]`$ of the input quadrupole. I give the sharp range over covariant one-spin direction measurements below. Because the state is a mixture of products over the axis $`n`$ and only one record is read, a classical pointer with density $`(2j+1)[(1+n\cdot u)/2]^{2j}`$ against uniform measure gives identical predictions. The difference between the compasses reflects record quality (different spins), with no specifically quantum frame effect. Invariance here covers only isometrically related descriptions.

## State and instruments

Take an axisymmetric weak shear epoch followed by isotropic linear propagation. Let the shear axis $`n`$ have uniform orientation in an external bookkeeping frame. Specify conditional primordial Gaussian curvature modes by

```math
\langle\zeta(k)\bar\zeta(k')\rangle_n=(2\pi)^3\delta(k-k')P(k)[1+g P_2(\hat k\cdot n)]
```

where $`P_2(x)=(3x^2-1)/2`$, $`0<g<1`$, and take a positive integrable band of $`P`$. This can be prepared in a box using Gaussian field-coordinate states of these variances with conjugate variances chosen to satisfy uncertainty, then taking the continuum limit. The anisotropy is input initial data, with no assumption about how shear dynamically produced it.

Include two physical records, polarized spin ensembles in symmetric spin sectors $`j_1,j_2`$, in coherent states $`|j_i,n\rangle`$. A common aligning field along the axis at preparation and subsequent isolation is one realization. The total state is the uniform mixture of these products and the conditional perturbation state. It is rotation invariant. The arrow of the aligning field is irrelevant to the quadrupole. Use one record's covariant POVM $`(2j+1)|j,u\rangle\langle j,u|\,d\Omega_u/(4\pi)`$, retaining the outcome $`u`$; normalization follows from irreducibility and trace. A free spatial direction together with invariance under rotations about it suffices for the statistic below.

## From a conditional primordial spectrum to a measured temperature

The conditional density of $`n`$ given $`u`$ is $`(2j+1)[(1+n\cdot u)/2]^{2j}`$ against uniform measure, by the spinor product overlap. Azimuthal averaging replaces $`P_2(\hat k\cdot n)`$ by $`P_2(\hat k\cdot u)P_2(n\cdot u)`$. The remaining integral is

```math
b_j=(2j+1)\int_0^1 t^{2j}(6t^2-6t+1)dt=\frac{j(2j-1)}{(j+1)(2j+3)}.
```

Thus use $`g b_j`$ in the primordial two-point function with axis $`u`$.

Choose the temperature multipole $`a_{20}^{(u)}`$ in the frame with north pole $`u`$. Use the scalar linear transfer $`4\pi i^2\int d^3k/(2\pi)^3\,\zeta(k)\Delta_2(k)Y_{20}^{(u)*}(\hat k)`$, for example the large-scale Sachs–Wolfe kernel $`j_2(k r_*)/5`$. For $`C_2^{(0)}=(2/\pi)\int k^2 P|\Delta_2|^2dk>0`$,

```math
\mathbb E[|a_{20}^{(u)}|^2\mid u,j]=C_2^{(0)}[1+(2/7)g b_j].
```

Indeed the integral of $`P_2`$ against $`|Y_{20}|^2`$ is $`2/7`$. A half-spin record carries zero rank-two information. A spin-two record gives $`b_2=2/7`$, increasing the mean squared signal by $`4g/49`$ relative to the half-spin baseline in units of isotropic power. These unequal means prove distinct prediction laws. Equivalently the joint observable integrates the POVM effect tensored with the squared temperature projection over the whole sphere, so the example needs no privileged external coordinates. An independent compass gives zero change. Averaging the sky without retaining the reference, or summing over all five m values, removes the quadrupolar change at the two-point level.

## Classical simulation and a sharp measurement bound

Conditional on $`n`$ the record and the sky are in a product state. Thus for this single record one may first sample a classical $`n`$, draw $`u`$ from the displayed likelihood and sample the conditional sky independently. The result agrees for every sky effect by integrating the Born probability over $`n`$. Uniform prior and a covariant normalized likelihood make the forward and posterior densities numerically identical with respect to uniform measures. The spin dependence above is a change of record quality. All observed probabilities admit this classical explanation.

A measurement-design question is still well posed. Keep the spin-$`j`$ coherent preparation and allow any covariant normalized direction POVM on that irrep. Its density at the north pole commutes with rotations about that pole, so it is diagonal in magnetic number. Its trace is $`2j+1`$ by normalization. More explicitly, covariance makes the trace measure uniform, and positivity makes every matrix element absolutely continuous with respect to that measure. Averaging the rotated-back density over rotations gives the stabilizer-invariant seed and recovers the same POVM by covariance. Conversely each positive seed of that trace commuting with the stabilizer defines a POVM by rotation and Schur's lemma.

The output law is therefore a convex combination of the laws for seeds $`(2j+1)|j,m\rangle\langle j,m|`$. In the symmetric product of $`2j`$ spinors the coherent-state overlap squared with $`m`$ is the binomial probability of $`j+m`$ successes at $`t=(1+n\cdot u)/2`$. The posterior in $`t`$ is beta with parameters $`j+m+1,j-m+1`$. Its second Legendre moment is
```math
 b_{jm}=\mathbb E(6t^2-6t+1)
       =\frac{3m^2-j(j+1)}{(j+1)(2j+3)}.
```
The sharp interval for the signed transfer runs from this expression at minimum $`|m|`$ (zero or one half) to the original value at $`|m|=j`$. Every point follows by mixing seeds. For spin one the range is $`[-1/5,1/10]`$. The same spin can therefore transfer opposite signs when the readout changes. This extremal statement uses the spin measurement constraints. Each fixed output still has a classical error kernel.

## What is frame dependent

On a fixed joint state the two tests refer to different physical subsystems. Under an isometric reference switch on the physical Hilbert space, pushing forward both state and joint effects preserves every probability by trace cyclicity. If switching clocks, the emission, detection and conditioning events must likewise be pushed forward. Conditioning on a different event or using a different quality of record can alter a prediction, as above. A disagreement on the very same physical events cannot follow from relabeling. There is no internal clock dynamics here. In particular the trace argument does not compare unitarily inequivalent clock models of the kind discussed in [arXiv:2401.06887](https://arxiv.org/abs/2401.06887).

## Context and sources

The cited sources motivate reference changes and anisotropic CMB correlations. I give a solvable quantum-reference instrument, its exact angular transfer and a detector statistic. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9563) · [arXiv 1811.00611](https://arxiv.org/abs/1811.00611) · [arXiv 2006.01883](https://arxiv.org/abs/2006.01883) · [arXiv 2401.06887](https://arxiv.org/abs/2401.06887)
