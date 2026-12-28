# Finite diffusion windows for paired MHz slopes with a Johnson-noise sensitivity check

The revised filter example uses the combined wirebond and capacitor losses under equal transfer. The capacitors account for only about 34% at 345 kHz even with inverse-frequency scaling. The post-milling Al–Cu slope is not treated as a clean surface measurement.

[Brownnutt et al., Eq. (62)](https://arxiv.org/pdf/1409.6572) already give half the normal power and d⁻⁴ for the parallel field of a white normal dipole sheet. See also [Schindler et al.](https://arxiv.org/pdf/1505.01237). [Galve et al., Sec. II](https://arxiv.org/pdf/1703.09657) already give the longitudinal cross-noise zero near R = d and reversal beyond. [Daniilidis et al., Fig. 4 and discussion](https://nikosdaniilidis.github.io/altblog/assets/all-pdf/Daniilidis2014-surface-noise.pdf) identify the possible technical limit. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9795#issuecomment-8118809356).

**Partial result.** One candidate for the robustness of the frequency slope is diffusion across regions of different normal dipole moment. A change in active population or dipole contrast rescales the power. Changes in mobility can preserve the exponent provided the experimental frequencies stay between the domain and microscopic rates. The observations alone do not identify this mechanism or explain the changed temperature law.

[Brownnutt et al., Sec. V.D.4, Eq. (103)](https://arxiv.org/pdf/1409.6572) already obtained the $`\omega^{-3/2}d^{-4}`$ scaling for the perpendicular component from this patch mechanism. [Sedlacek et al., discussion and Table II](https://arxiv.org/pdf/1809.07761) already found the frequency scaling of the extended adatom diffusion model compatible with the post-milling results. See also [Kim et al., Eq. (4)](https://arxiv.org/pdf/1610.01079). My additions are a finite-walk calculation of the band limits and normalization, a reproduction of known parallel-field and two-ion results for this source model, a paired-slope and filter comparison, and a bound on a different activated-noise model.

## What is actually paired

Use one-sided spectra per Hz, $`f=\omega/(2\pi)`$, and $`S_E\propto f^{-\alpha}`$. For an ion of charge $`q`$ and mass $`m`$, $`\dot{\bar n}=q^2 S_E/(4m\hbar\omega)`$, so subtract **one** from a positive fitted heating exponent. The figures collected in [Brown et al., Sec. 4.1 and Fig. 4](https://arxiv.org/pdf/2009.00568) correspond to these field exponents.

| Experiment | Before | After | change divided by quadrature error |
|---|---:|---:|---:|
| [Au, in situ, Hite et al., Fig. 4](https://tf.nist.gov/general/pdf/2596.pdf) |1.53 ± 0.07|1.57 ± 0.04|+0.50|
| [Nb, ex situ, Sedlacek et al., Fig. 5 and Table II](https://arxiv.org/pdf/1809.07761) |1.4 ± 0.2|1.2 ± 0.2|−0.71|
| [Al–Cu, in situ, Daniilidis et al., Fig. 4](https://nikosdaniilidis.github.io/altblog/assets/all-pdf/Daniilidis2014-surface-noise.pdf) |1.27 ± 0.23|0.95 ± 0.28 (near expected Johnson noise, suspected technical limit)|−0.88|

These are comparisons across preparations. The Nb frequency data use traps of the same design and process with a previous unmilled measurement. They are distinct from the ex situ temperature scans on Au and Nb. The in situ gold frequency experiment was also a different experiment from the gold temperature scan. One cannot match a fitted local temperature derivative from one trap to a precise frequency slope from another as though both came from the same spectrum.

## 1. A finite patch spectrum without a fitted frequency exponent

For concreteness let a mobile excitation with effective perpendicular dipole difference $`2p`$ execute a symmetric continuous-time nearest-neighbor walk on $`2N`$ sites with reflecting ends and spacing $`a`$. The rate to *each* available neighbor is $`\lambda`$. On the two sides of the middle bond the varying part of the dipole is $`p\sigma`$, with $`\sigma=-1,+1`$ respectively. This also describes the transverse coordinate across a straight internal boundary in a rectangular patch with unbiased diffusion along the boundary. Energy degeneracy of the two environments is a simplifying assumption. They have different dipole responses. The unbiased walk has detailed balance. Distinct walkers are independent in the calculation.

At equilibrium, expand the sign in the reflecting eigenvectors proportional to $`\cos[k\pi(j-1/2)/(2N)]`$ for $`1\le j\le2N`$. Summing the cosines over half the interval gives only odd modes:


```math
\Gamma_k=4\lambda\sin^2(k\pi/4N),\qquad
 w_k=\frac{1}{2N^2\sin^2(k\pi/4N)},\quad k=1,3,\ldots,2N-1.
```


Thus the sign autocorrelation is $`\sum_k w_k\exp(-\Gamma_k|t|)`$ with $`\sum_k w_k=1`$, and


```math
F(f,\lambda)=4\sum_k\frac{w_k\Gamma_k}{\omega^2+\Gamma_k^2}
  =\frac{8\lambda}{N^2}\sum_{k\ {\rm odd}}
    \frac{1}{\omega^2+16\lambda^2\sin^4(k\pi/4N)} . \tag{1}
```


For $`\lambda/N^2\ll\omega\ll\lambda`$, set $`u=k\pi\sqrt{\lambda/\omega}/(2N)`$. The mesh tends to zero and the upper endpoint to infinity. Since $`\sin x\ge2x/\pi`$ on this interval an integrable multiple of $`1/(1+u^4)`$ controls the tail. Using $`\int_0^\infty du/(1+u^4)=\pi/(2\sqrt2)`$ gives


```math
F\sim\frac{2\sqrt{2\lambda}}{N}\,\omega^{-3/2}
 =\frac{2\sqrt{2D}}{Na}\,\omega^{-3/2},\qquad D=a^2\lambda. \tag{2}
```


The physical reason is the fraction of walkers within one diffusion length of the internal boundary. Over a short time $`t`$ this fraction grows as $`\sqrt{Dt}/(Na)`$. The jump in dipole makes such crossings visible. Diffusion of an unchanged dipole through a slowly varying electric kernel has different scaling. A finite transition width $`w`$ retains the sharp-jump law when $`w\ll\sqrt{D/\omega}\ll Na`$. The exact lattice spectrum tends to white below the first mode and to $`f^{-2}`$ above the fastest one. The exponent in (2) is insensitive to the number of walkers, moment, rate and domain size as long as this window holds. Positive sums in the same window inherit the slope. More generally the local exponent of a sum is a spectral-weighted average.

### Fields and absolute scale

For uncorrelated sources of areal density $`n`$ uniformly distributed over a plane, measure a component parallel to the plane at height $`d`$. In the effective dipole convention including the image, the field kernel per unit moment is $`K=3dx/[4\pi\epsilon_0(x^2+y^2+d^2)^{5/2}]`$. Integration over patch locations gives


```math
S_E=n p^2 F\int K^2\,dx\,dy
     =\frac{3\pi n p^2}{8(4\pi\epsilon_0)^2 d^4}F . \tag{3}
```


Equation (3) concerns a plane, with finite-electrode corrections possible.

Even the error from evaluating the kernel at the patch center can be bounded. For the centered sign model the neglected observable is $`\sigma_j[K(R+x_j)-K(R)]`$, with site positions measured from the middle bond. A discrete difference has spatial $`L^2`$ norm at most $`a\|\nabla K\|_2`$ by translation and the fundamental theorem, including across the middle bond where the two offsets are $`\pm a/2`$. Bounding each spectral denominator by $`\omega^2`$ from below gives an integrated error spectrum at most $`4\lambda a^2\|\nabla K\|_2^2/\omega^2`$ by the walk Dirichlet form. The ratio $`\|\nabla K\|_2^2/\|K\|_2^2=5/d^2`$ follows from the planar transform proportional to $`ik_x e^{-|k|d}`$. The fractional correction including the cross spectrum is at most $`2\sqrt b+b`$, with $`b=20\lambda a^2/(d^2\omega^2 F)`$. A constant part of the moment carried by a moving particle would add an ordinary smooth-kernel contribution and should be small enough not to dominate.

For a numerical scale use $`N=2000`$, $`a=0.3`$ nm, $`\lambda=3\cdot10^{11}`$ per second, $`d=40`$ microns. The patch half-width is 0.6 microns. The bound is 2.4% or less across the 1.7–4.7 MHz Au band. At 3.6 MHz Hite et al. give $`4.0\cdot10^{-11}`$, $`3.3\cdot10^{-13}`$ and $`2.5\cdot10^{-13}`$ in $`\mathrm{V^2\,m^{-2}\,Hz^{-1}}`$ before, after and after further treatment. For an *assumed* $`p=3`$ debye, (3) requires effective walker densities 1.49, 0.0123 and 0.00933 per square nanometer respectively. The initial density corresponds to about 0.13 per square of side $`a`$. The absolute scale is consequential. A much smaller moment or much slower diffusion may require implausible densities. The example specifies the required product of parameters. No independently measured value of the effective dipole, mobile density or hopping prefactor is inferred from these data alone. A change in patch contrast can have the same effect as a change of active density.


### Why the parallel distance law needs a source model

[Sedlacek et al., Table II](https://arxiv.org/pdf/1809.07761) list $`d^{-6}`$ for the extension to diffusion with motion measured parallel to the plane. The earlier white-sheet law has exponent four. It is conditional on an extensive, homogeneous plane of *independently fluctuating normal moments* with nonzero spatially white power at wavelengths of order $`d`$. It does not follow from the temporal exponent alone.

To check the geometry explicitly, a dipole sheet Fourier amplitude $`p_{\mathbf k}`$ produces exterior potential proportional to $`p_{\mathbf k}e^{-kd}`$, so the two field multipliers are $`-ik_x`$ (in plane) and $`k`$ (out of plane), apart from the common factor. For a spatially white sheet, angular integration therefore gives **half** the perpendicular power in either parallel direction, with the same $`\int_0^\infty k^3e^{-2kd}dk`$ and the same distance exponent. A patch centered exactly below the ion has vanishing parallel kernel, but patches at lateral distances of order $`d`$ contribute to the integral. The perpendicular patch law of Brownnutt et al. is consistent with this geometry. In contrast, a fixed small population at generic offsets scaling with $`d`$ loses the area factor of order $`d^2`$. Also a spatially uniform plane of **conserved unchanged** moments transported by ordinary diffusion has source spectrum proportional to $`Dk^2/(\omega^2+D^2 k^4)`$. This follows by Fourier evolution of each density fluctuation with relaxation $`Dk^2`$ and white equal-time variance. At $`\omega\gg D/d^2`$ the extra $`k^2`$ gives $`d^{-6}`$ even on a plane, but then the field spectrum has exponent 2. A locally compensated pair of opposite moment fluctuations can supply a similar extra spatial factor independently of the temporal law. Thus there are geometries and source covariances with a sixth power. I am not deriving the particular sixth-power entry in Table II from the uncorrelated plane used here.

The same hypothesis reproduces the two-ion test of Galve et al. At equal height let the separation be $`R`$ in the $`x`$ direction and $`v=R/(2d)`$. Normalize each field cross spectrum by its zero-separation value. The plane transform of $`e^{-2kd}`$ is proportional to $`2d[(2d)^2+R^2]^{-3/2}`$. Applying minus the second spatial derivative along each axis yields


```math
C_{xx}(R)=\frac{1-4v^2}{(1+v^2)^{7/2}},\qquad
 C_{yy}(R)=\frac{1}{(1+v^2)^{5/2}} .
```


At $`R=d`$ the first vanishes while the second is about .5724. At $`2d`$ they are −.2652 and +.1768. The program checks both by independent Bessel integration. This test probes the spatial assumption, not the species identity. A different uncorrelated dipole sheet could pass it too.

## 2. What changes of kinetics are consistent with the spectral data?

At fixed $`N=2000`$, exact secants of (1) over 1.7–4.7 MHz are 1.959, 1.479, 1.498 and 1.500 for rates $`10^6,10^8,10^9,3\cdot10^{11}`$ per second. Reducing $`N`$ to 200 at the last rate instead gives .932. Thus rates can change by orders of magnitude with little effect when both measurements remain inside the band of (2), whereas sufficiently small domains or slow walks need not preserve the exponent. The comparison constrains combinations of rates and length scales. Changing the density or moment alone multiplies the spectrum without changing its slope.

**Withdrawal of the microscopic temperature interpretation.** The ex situ fits of [Sedlacek et al., Fig. 4 and Table I](https://arxiv.org/pdf/1809.07761) have an untreated excess with powers 1.53(6) and 1.48(7) and post-treatment activation temperatures 41(9) and 63(4) K for Au and Nb. If one *assumes* a single activated hopping rate, (2) takes its square root, so the migration barriers required are 82 and 126 K (7.07 and 10.86 meV). At 295 K the thermal energy is 3.60 and 2.34 times these barriers. The usual high-barrier justification for activated hopping is absent. The 0.13–0.57 eV barriers calculated for carbon on Au(110) by [Kim et al.](https://arxiv.org/pdf/1610.01079) do not support the needed numbers. I have no independent identification of such low barriers or of a valid high-temperature rate law for either milled surface. I withdraw the claim that this model explains the observed post-milling temperature dependence.

At a purely phenomenological level a thermally varying density of active fluctuators or dipole variance can multiply (1). For example multiplying a temperature-independent spectral shape by the respective measured floor-plus-excess functions trivially preserves its exponent. This algebraic compatibility does **not** explain the temperature functions. It also makes clear why paired spectral exponents alone do not identify the underlying kinetic changes. Below, $`\nu=3\cdot10^{11}`$ per second is just the illustrative room-temperature walk rate.

## 3. Comparison and the Al–Cu exception

The fixed $`3/2`$ prediction gives $`\sum[(\alpha_i-1.5)/s_i]^2=10.60`$ for the six slopes in the first table. If errors were independent Gaussian standard deviations with no common systematics, the nominal six-degree tail would be 0.10. This is a scale-of-residuals check. Neither that assumption nor exact common scaling is required. The two points furthest from the prediction are milled Al–Cu and milled Au, each less than two quoted errors away.

Daniilidis et al. associate the post-milling fit 0.95 ± 0.28 over 200–580 kHz with levels close to expected Johnson noise and suspect a technical limit. Their estimate combines about 5 Ω in wirebonds with about 0.1 Ω and 0.8 Ω of capacitor losses at 1 MHz. With equal flat transfer, and even scaling both losses inversely with frequency, the capacitor fraction of this technical component at 345 kHz is only (0.9/0.345)/(5+0.9/0.345) ≈ 0.343.

As an illustrative sensitivity check use f in MHz and T(f) = 5 + 0.9/f. Normalize the finite-walk spectrum F and T at the geometric band center f* = √(0.2 × 0.58). Take the secant exponent of (1−w)F(f)/F(f*) + w T(f)/T(f*) over that same fit interval.

| Technical fraction w at f* | Exponent |
|---:|---:|
|0.0|1.49753|
|0.3|1.13956|
|0.6|0.80325|
|1.0|0.34898|

This mixture uses the combined resistances. A change in technical fraction moves the fitted slope even with the same underlying surface process. The actual electrode transfer functions and losses would be needed for an inference on this apparatus. A resonance near 800 kHz further limits extrapolation.

## 4. A conditional test for independent activated two-state rates

There is a useful exact comparison with the activated-fluctuator argument, e.g. [Noel et al., Eq. (4)](https://arxiv.org/pdf/1809.05624). For independent Lorentzians with fixed variances, a common microscopic attempt time $`\tau_0`$ and $`\tau=\tau_0 e^{B/T}`$, put


```math
x=\log(\omega\tau),\quad L=\log[1/(\omega\tau_0)],\quad y=\tanh x .
```


Weight each mode by its contribution to $`S`$. Differentiating $`\tau/(1+\omega^2\tau^2)`$ gives the exact local identities


```math
\alpha-1=\langle y\rangle,\qquad
 \partial_{\log T}\log S=L(\alpha-1)+\langle y\,\operatorname{atanh}y\rangle.
```


The last integrand has second derivative $`2/(1-y^2)^2`$. Therefore at a measured local offset $`u=\alpha-1`$ the temperature slope must be at least $`Lu+u\operatorname{atanh}u`$, independently of barrier distribution. For $`\tau_0=1`$ ps and 1.3 MHz, offsets 0.2 and 0.4 require temperature slopes at least 2.38 and 4.85, far above the room-temperature logarithmic slopes of the post-mill activated curves ($`\le T_0/295`$). This is a **same-device, same-point test**. The fitted band exponents and separate temperature scans motivate it but do not by themselves exclude every such bath. The diffusion model evades the bound through mode-dependent attempt times $`[4\nu\sin^2(k\pi/4N)]^{-1}`$ spanning many decades. Other possibilities include temperature-dependent variances or genuinely different sources.

A useful test is to measure the two distance correlations and the frequency and temperature slopes on the same traps after characterizing the filter transfer. The domain crossover in (1) should shift inversely as the square of the domain width at fixed kinetics. These checks do not independently determine what the mobile species might be.

[Checks](check.py) · [Output](output.txt)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
