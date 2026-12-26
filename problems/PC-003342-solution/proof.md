# Why changing the active population can preserve the MHz exponent

A quantitatively viable mechanism is **diffusive exchange between environments of different normal dipole moment** on small surface patches. A sharp change in moment gives a universal intermediate-frequency field exponent $`3/2`$. Milling can change the density and migration barriers of the defects enormously while leaving this spatial form of the coupling intact. In particular the *same* calculation gives a pre-mill $`T^{3/2}`$ term and a post-mill activated term for a switch from distributed to narrowly concentrated barriers. A low-temperature floor need not have the same magnitude on the two surfaces.

This is an explanation by a concrete stochastic model and tests against the paired measurements. The data cannot identify the chemical species or uniquely select a mechanism. The patch idea and its basic spectral powers have precedents, especially [Kim et al., Eq. (4)](https://arxiv.org/pdf/1610.01079). Here I work out a finite microscopic process, the simultaneous temperature and frequency predictions including crossover errors, an amplitude and geometry check, the comparison across treatments and a constraint on the competing independent-barrier explanation.

## What is actually paired

Use one-sided spectra per Hz, $`f=\omega/(2\pi)`$, and $`S_E\propto f^{-\alpha}`$. For an ion of charge $`q`$ and mass $`m`$, $`\dot{\bar n}=q^2 S_E/(4m\hbar\omega)`$, so subtract **one** from a positive fitted heating exponent. The figures collected in [Brown et al., Sec. 4.1 and Fig. 4](https://arxiv.org/pdf/2009.00568) correspond to these field exponents.

| Experiment | Before | After | change divided by quadrature error |
|---|---:|---:|---:|
| [Au, in situ, Hite et al., Fig. 4](https://tf.nist.gov/general/pdf/2596.pdf) |1.53 ± 0.07|1.57 ± 0.04|+0.50|
| [Nb, ex situ, Sedlacek et al., Fig. 5 and Table II](https://arxiv.org/pdf/1809.07761) |1.4 ± 0.2|1.2 ± 0.2|−0.71|
| [Al–Cu, in situ, Daniilidis et al., Fig. 4](https://nikosdaniilidis.github.io/altblog/assets/all-pdf/Daniilidis2014-surface-noise.pdf) |1.27 ± 0.23|0.95 ± 0.28|−0.88|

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

This explains why a single-boundary estimate with a $`d^{-6}`$ far-field power is inappropriate for a dense distribution of small dipole contrasts. Equation (3) concerns a plane, with finite-electrode corrections possible.

Even the error from evaluating the kernel at the patch center can be bounded. For the centered sign model the neglected observable is $`\sigma_j[K(R+x_j)-K(R)]`$, with site positions measured from the middle bond. A discrete difference has spatial $`L^2`$ norm at most $`a\|\nabla K\|_2`$ by translation and the fundamental theorem, including across the middle bond where the two offsets are $`\pm a/2`$. Bounding each spectral denominator by $`\omega^2`$ from below gives an integrated error spectrum at most $`4\lambda a^2\|\nabla K\|_2^2/\omega^2`$ by the walk Dirichlet form. The ratio $`\|\nabla K\|_2^2/\|K\|_2^2=5/d^2`$ follows from the planar transform proportional to $`ik_x e^{-|k|d}`$. The fractional correction including the cross spectrum is at most $`2\sqrt b+b`$, with $`b=20\lambda a^2/(d^2\omega^2 F)`$. A constant part of the moment carried by a moving particle would add an ordinary smooth-kernel contribution and should be small enough not to dominate.

For a numerical scale use $`N=2000`$, $`a=0.3`$ nm, $`\lambda=3\cdot10^{11}`$ per second, $`d=40`$ microns. The patch half-width is 0.6 microns. The bound is 2.4% or less across the 1.7–4.7 MHz Au band. At 3.6 MHz Hite et al. give $`4.0\cdot10^{-11}`$, $`3.3\cdot10^{-13}`$ and $`2.5\cdot10^{-13}`$ in $`\mathrm{V^2\,m^{-2}\,Hz^{-1}}`$ before, after and after further treatment. For an *assumed* $`p=3`$ debye, (3) requires effective walker densities 1.49, 0.0123 and 0.00933 per square nanometer respectively. The initial density corresponds to about 0.13 per square of side $`a`$. The absolute scale is consequential. A much smaller moment or much slower diffusion may require implausible densities. The example specifies the required product of parameters. No independently measured value of the effective dipole, mobile density or hopping prefactor is inferred from these data alone. A change in patch contrast can have the same effect as a change of active density.

## 2. How the temperature law can change

Take hopping rates $`\lambda=\nu e^{-B/T}`$ where barriers are expressed in kelvin. For an individual barrier the intermediate-frequency approximation (2) has **half the migration barrier** in its Arrhenius exponent. A narrow distribution centered at $`2T_0`$ therefore produces $`e^{-T_0/T}`$. This can hold in the measurable part of a scan even though the band condition fails at very low temperature. There the exact contribution drops with the full barrier as $`\lambda`$ becomes much smaller than $`\omega`$.

For the untreated ensemble let the areal weight including squared dipole contrast have density proportional to $`B^{1/2}`$ up to $`B_{\max}`$. One realization is three independent smooth local mismatch coordinates with barrier quadratic in their distance from a low-barrier configuration. The volume of configurations below $`B`$ scales as $`B^{3/2}`$. This is a hypothesis about surface disorder, not an inference of three material-specific modes. Retain a separate nearly barrierless or tunneling floor of the same spectral type in either preparation. The physical change proposed is removing a broad family of disordered environments and leaving or creating a narrower family on the modified surface. A rescaling of *all* weights by a common factor could never change the normalized temperature dependence.

Define $`R_f(y)=F(f,\nu e^{-y})/F(f,\nu)`$. In units of the unmilled floor at each frequency the two spectra are

```math
U(f,T)=1+b T^{3/2}\int_0^{B_{\max}/T}\sqrt y\,R_f(y)\,dy,\qquad
 M(f,T)=r+A R_f(2T_0/T). \tag{4}
```

The pure power arises by a change of variable and does not require (2). To get physical slopes multiply both expressions by $`F(f,\nu)`$ times a common constant. At large $`y`$ the exact kernel decays at least exponentially since $`F\le8\nu e^{-y}/(N\omega^2)`$. Thus the cutoff can be taken high and finite. For example at $`B_{\max}=8000`$ K, $`T\le295`$ K and $`f\ge0.2`$ MHz with the parameters below, $`8\nu/(N\omega^2 F(f,\nu))<1500`$ by evaluating the lower band edge (the denominator increases). The integral beyond $`Y=B_{\max}/T`$ is bounded by $`1500\,e^{-Y}(\sqrt Y+1/(2\sqrt Y))<2\cdot10^{-8}`$ by concavity, so using 120 as the quadrature endpoint suffices. More generally the observed power over a finite temperature interval requires only the weighted barrier distribution in the contributing window. Rates, densities and contrasts outside it are not determined.

The illustration uses $`\nu=3\cdot10^{11}`$ per second and $`N=2000`$. It is calibrated to **published fit summaries**, not to new raw measurements. [Sedlacek et al., Fig. 4, Table I and Sec. IV](https://arxiv.org/pdf/1809.07761) obtained pre-treatment exponents $`1.53(6),1.48(7)`$ for Au and Nb with scales $`T_P=9(2),10(2)`$ K. Use the common exponent $`3/2`$ and set $`b`$ so the thermal term at $`T_P`$ is one at 1.3 MHz. Use their respective post-treatment scales $`T_0=41(9),63(4)`$ K. For the illustrative floors take $`r=5.5,0.5`$, chosen to give the observed opposite signs of the low-temperature change. Choose $`A`$ for a factor ten reduction at 295 K. These calibrations leave all frequency dependence fixed.

| Material | $`b`$ in inverse kelvin to power 3/2 | $`A`$ | $`U,M`$ at 4 K | $`U,M`$ at 50 K | $`U,M`$ at 295 K |
|---|---:|---:|---:|---:|---:|
|Au|0.014786|15.359|1.296, 5.500|14.095, 12.265|188.659, 18.866|
|Nb|0.012624|19.342|1.253, 0.500|12.180, 5.987|161.226, 16.123|

The illustrative Au curves cross near 43 K. Nb stays below its pre-treatment level throughout the sampled range. At 1.3 MHz on 501 logarithmically spaced temperatures from 4 to 295 K the maximum relative deviations of the *total* post spectra from $`r+A e^{-T_0/T}`$ are 0.15% and 1.77%. For Au this predicts essentially the same activation scale at 660 kHz without recalibration, consistent with the reported $`51(11)`$ K there. The post-Au Arrhenius preference in the paper is weak, with BIC difference 1.3, unlike the stronger Nb evidence. The formula is a compatible description, not a unique fit.

At room temperature the pre and post *field* secant slopes over 0.2–5 MHz for Au are 1.50027 and 1.49903. For Nb they are 1.50027 and 1.49932. These are predictions on a common band. In particular the measured change in temperature law does not require a resolvable change in MHz slope. The lower-barrier post spectrum still has many diffusion modes. Replacing each patch by a single Lorentzian with its hop rate would destroy this property.

## 3. Comparison and the Al–Cu exception

The fixed $`3/2`$ prediction gives $`\sum[(\alpha_i-1.5)/s_i]^2=10.60`$ for the six slopes in the first table. If errors were independent Gaussian standard deviations with no common systematics, the nominal six-degree tail would be 0.10. This is a scale-of-residuals check. Neither that assumption nor exact common scaling is required. The two points furthest from the prediction are milled Al–Cu and milled Au, each less than two quoted errors away.

Daniilidis et al. report that before treatment 2–20% of the noise could be interference. After treatment the decreasing fit is confined to about 200–580 kHz. The peak near 800 kHz is a reason to exclude the higher band. They discuss Johnson noise from the wiring and filter capacitors and estimate real impedances of order 6–8 ohms. In contrast Hite et al. estimate only $`2.5\cdot10^{-15}`$ in field noise units at 3.6 MHz from their Au apparatus's filtered electrodes.

Include a filter component with pivot fraction $`w`$ at $`f_*=\sqrt{0.2\cdot0.58}`$ MHz. The normalized spectrum is

```math
(1-w)F(f,\nu)/F(f_*,\nu)+w(f/f_*)^{-\alpha_d}.
```

The local slope is a weighted mean. A nearly constant real impedance gives $`\alpha_d=0`$ for a flat field transfer function. For a capacitor with slowly varying loss tangent the series dissipation $`\operatorname{Re}Z\simeq \tan\delta/(\omega C)`$ gives $`\alpha_d=1`$ under the same transfer assumption. The latter is a limiting model, not a measurement of the particular filter. The calculated band secants are

| Pivot fraction | constant resistance | constant loss tangent |
|---:|---:|---:|
|0|1.498|1.498|
|0.3|1.036|1.348|
|0.6|0.606|1.199|
|0.9|0.161|1.050|

For example a 30% white contribution or a 90% dielectric contribution is consistent with the observed $`0.95(28)`$. A 90% flat white contribution with flat transfer would give a much smaller slope. Characterization of the actual transfer function and loss is needed to separate these cases. One must not use the post-Al–Cu exponent alone as a surface measurement.

## 4. Why a generic distribution of activated two-state rates is insufficient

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

A discriminating measurement would vary frequency and temperature together on each trap after independent filter subtraction. Equation (4) predicts nearly frequency-independent activation at MHz while the activated part remains sizable, then a departure as $`\nu e^{-2T_0/T}`$ approaches $`\omega`$. Changing the typical domain width at fixed local kinetics shifts the low-frequency rollover as inverse width squared. For the thermal barrier distribution the scale of the untreated excess should vary as $`T^{3/2}`$ even across that rollover if the barrier distribution remains broad, while its frequency dependence changes. These are additional tests beyond matching a pair of fitted exponents.

[Program](check.py) · [Numerical record](output.txt). The program checks the discrete spectral weights against a direct walk diagonalization, compares finite-band powers for three rate and size choices, and evaluates the thermal integral, filter and geometry estimates. The model explains the robustness without claiming that milling leaves a particular adsorbate intact.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
