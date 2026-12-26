# A separated-volume detection floor for a lossy optical design and a possibly lossless sensor

**Partial result**. A pattern-independent detection floor when the possibly lossless sensing volume is separated from a lossy design volume. The conditional pole calculation supports a fixed optical readout. Specific Maxwell mode data and unrestricted contact perturbations remain outside the result.

For disjoint regions with positive separation, a background solution and a transfer Green operator bound the two fields in the sensing volume uniformly over allowed patterns. This yields a threshold without dividing by loss in the sensing volume. The proof includes a refinement using untransmitted port power. For a lossy scalar change the two-state inequality follows from [Zanotto, Morichetti and Melloni, Laser & Photonics Reviews 9, 666 (2015), Eq. (2)](https://arxiv.org/abs/1810.03451) and [Nadarloo and Ahangaran, The Tuning Budget of Light, Eq. (5) and Theorem 1](https://arxiv.org/abs/2612.01536). Frequency averaging and the approximate three-noise-unit times extinction floor are consequences of those bounds. The earlier [refractometry paper](https://arxiv.org/abs/0912.1688) also gives extinction scaling. The stronger small-change floor in the weakly absorbing, co-located scalar case is about $`7.79\sigma k`$.

## Measurement and modal test

Use peak phasors with time factor $`\exp(-i\omega t)`$ and absolute permittivities. Ports are lossless and power normalized. Fix a nonnegative incoherent frequency weight $`w`$ of integral one in the detector bandwidth. With baseline known and rms additive noise $`\sigma`$ define

```math
D=\inf\{d>0:|P(d)-P(0)|\ge3\sigma\},\qquad P(p)=\int w |t(\omega,p)|^2d\omega.
```

Take infinity for an empty set and reverse the perturbation for the opposite sign. No retuning is allowed. This is a one-sided power threshold. The twice-offset convention doubles a one-sided parameter offset in a symmetric line-shift test.

## Common reciprocity identity

For the same incident channel at zero perturbation and reciprocal injection from the detector at $`d`$, denote electric fields by $`E_0,E_d^{\rm rev}`$. Unconjugated Lorentz reciprocity gives

```math
|t_d-t_0|=\frac{\omega}{4}\left|\int_U E_d^{\rm rev}\cdot(\epsilon_d-\epsilon_0)E_0\,dV\right|.
```

Indeed the divergence of the antisymmetrized electric-magnetic flux is the material difference term times $`i\omega`$. Oppositely traveling dual unit-power modes have reaction magnitude four (each conjugate power flux is two). Equal-direction outgoing terms cancel. This holds for either port type and includes field redistribution without a Born approximation.

## Main result for separated sensing and design regions

Suppose a fixed sensing domain $`U`$ lies a positive distance from a bounded design region $`V`$. Incorporate the entire prescribed sensing perturbation into a known reference environment at each $`p`$. Assume its outgoing electric Green map $`G_p`$ from polarization in $`V`$ to field in $`U`$ has finite operator norm. A square-integrable kernel gives a computable upper bound. Let the patterned contrasts in $`V`$ be zero or have norm at most $`M`$ and absolute loss at least $`l_V>0`$ where present. For each illumination,

```math
\|E_p\|_{L^2(U)}\le B_p=\|E_p^{\rm bg}\|_{L^2(U)}+\|G_p\|M\sqrt{2/(\omega l_V)}.
```

This follows by treating the actual contrast polarization as a source. Reciprocity therefore bounds the power difference by $`\omega\|\epsilon_d-\epsilon_0\|_\infty B_0 B_d^{\rm rev}/2`$, again capped at one. Uniform upper bounds on these factors over the permitted perturbation interval produce an explicit floor for additive perturbations in the same readout. The design-volume bound is valid for all patterns at once.

Here the pattern is held fixed between measurements, the reference permittivity in the design volume does not change with $`p`$, and the ports are unchanged. Take $`\|\epsilon_d-\epsilon_0\|_\infty\le d\,a(\omega)`$ for $`0\le d\le d_*`$ and define
```math
K=\int w(\omega)\,\frac{\omega a(\omega)}{2}
 B_0(\omega)\sup_{0\le p\le d_*}B_p^{\rm rev}(\omega)\,d\omega .
```
For finite positive $`K`$ the threshold obeys $`D\ge\min(d_*,3\sigma/K)`$. This follows by integrating the pointwise difference, including both background fields. If the transfer kernel is bounded in Frobenius norm by $`g_p`$ on $`U\times V`$, one may use $`g_p\sqrt{|U||V|}`$ for its operator norm by Cauchy–Schwarz. Positive geometric separation alone does not guarantee a uniform frequency or parameter bound in a resonant reference environment.

**Refinement using power left for absorption.** Write $`a_j=\|E_j^{\rm bg}\|_U`$ and $`b_j=\|G_j\|M\sqrt{2/(\omega l_V)}`$, with the second illumination reversed. At each endpoint the absorbed fraction in the pattern is at most $`1-|t_j|^2`$, since the transmitted portion leaves in a power-normalized port. Reciprocity identifies reverse transmission with the forward amplitude. The field estimate improves to $`B_j(x)=a_j+b_j\sqrt{1-x^2}`$ at $`x=|t_j|`$. The power change therefore obeys
```math
 |\Delta P_\omega|\le \frac{\omega\|\Delta\epsilon\|_\infty}{4}
 \sup_{0\le x,y\le1}(x+y) B_0(x) B_d(y).
```
This never weakens the previous certificate. It can be used with the measured baseline modulus held fixed at the corresponding frequency. A closed upper bound for the supremum is
$`2a_0a_d+(3\sqrt3/4)(a_0b_d+a_db_0)+4 b_0 b_d/(3\sqrt3)`$.
Indeed each mixed term uses the maximum of $`(1+x)\sqrt{1-x^2}`$ at $`1/2`$. For the last one, concavity of $`\log(1-x^2)`$ makes equal arguments optimal at fixed sum. Maximizing $`2x(1-x^2)`$ gives the coefficient. This refinement does not require absorbing material in $`U`$.

## Supporting test with supplied pole data

Use the scattering amplitude expansion $`t=b+\sum_j r_j/(\omega-z_j)`$ in the band. Include analytic background, nonresonant transmission and any continuum remainder required by the port problem. Multiple poles use their full principal parts. Substitute the sum before squaring and locate the first crossing of either threshold. This retains the cross terms even for a Fano zero. For example the small-change slope is

```math
P'=2\Re\int w\bar t\left[b'+\sum_j\left(\frac{r'_j}{\omega-z_j}+\frac{r_j z'_j}{(\omega-z_j)^2}\right)\right]d\omega.
```

At a stationary readout use $`\sqrt{6\sigma/|P''|}`$ to leading order for a nonzero second derivative. The finite root remains primary. If the amplitude approximation has uniform error $`\epsilon`$, passivity gives power-difference error at most $`4\epsilon+2\epsilon^2`$. First crossings for the approximate curve at thresholds shifted down and up by this amount bracket the true threshold, without monotonicity. Clip the lower bracket to zero if necessary.

## Interference check

Take the equal coherent combination of a through arm and two cascaded lossless all-pass factors $`(x-ia)/(x+ia)`$ with $`a=1,2`$, $`x=\omega-\omega_c-p`$. Its intensity is $`(x^2-2)^2/[(x^2+1)(x^2+4)]`$. The script integrates a finite symmetric passband, showing zero linear slope but a finite threshold for a passive two-pole response.

## Co-located lossy comparison from existing bounds

For a lossy scalar change the two-state inequality follows from [Zanotto, Morichetti and Melloni, Laser & Photonics Reviews 9, 666 (2015), Eq. (2)](https://arxiv.org/abs/1810.03451) and [Nadarloo and Ahangaran, The Tuning Budget of Light, Eq. (5) and Theorem 1](https://arxiv.org/abs/2612.01536). Frequency averaging and the approximate three-noise-unit times extinction floor are consequences of those bounds. The earlier [refractometry paper](https://arxiv.org/abs/0912.1688) also gives extinction scaling.

In their common scalar setting put $`R=\operatorname{ess\,sup}_U|\Delta\epsilon|/\sqrt{\epsilon_0''\epsilon_d''}`$ and $`x=|t_0|,y=|t_d|`$. Zanotto et al. Eq. (2), canceling the transmission ratio, gives
```math
(x-y)^2\le (R^2/4)(1-x^2)(1-y^2).
```
Theorem 1 of Nadarloo and Ahangaran gives distance at most $`2\operatorname{arsinh}(R/2)`$. Their Eq. (5) then bounds even the squared complex amplitude difference by the same right-hand side. Multiplying the modulus estimate by $`x+y`$ and using the optimization above yields
$`|\Delta P_\omega|\le 2R/(3\sqrt3)`$.
The factor is about 0.385 and improves even the following coarse comparison. This attribution concerns the scalar hypotheses of those papers. The crude matrix version below also follows directly by reciprocity.

Suppose on the change support $`U`$ the two loss matrices satisfy $`\Im\epsilon_j\ge l_j I>0`$. Poynting balance gives $`\int_U |E_j|^2\le2/(\omega l_j)`$ for each experiment. Cauchy and $`|t_j|\le1`$ imply

```math
\big||t_d|^2-|t_0|^2\big|\le\min\left(1,\frac{\|\epsilon_d-\epsilon_0\|_\infty}{\sqrt{l_0l_d}}\right).
```

Average this bound before comparing to $`3\sigma`$. The stated linear floor follows for common lower bound $`l(\omega)`$ and additive change $`d\,\partial_p\epsilon`$. This proof needs no resonance count, modal normalization or spectral isolation.

## Index interpretation of the known bound

For one frequency and a scalar dielectric $`\epsilon=\epsilon_{\rm vac}(n+i k)^2`$ with $`n,k>0`$, keep the extinction $`k`$ fixed and change $`n`$ by $`d`$, with $`n+d>0`$. The coarse two-state upper bound for the power change, before capping at one, is
```math
 \frac{|d|\sqrt{(2n+d)^2+4k^2}}{2k\sqrt{n(n+d)}} .
```
It follows by using both endpoint losses in the reciprocity estimate. For a threshold $`3\sigma`$ this yields the necessary inequality
```math
 d^2[(2n+d)^2+4k^2]\ge36\sigma^2 k^2 n(n+d).
```
At small change the leading detection floor is $`3\sigma k\,n/\sqrt{n^2+k^2}`$, hence approximately $`3\sigma k`$ for weak absorption. Changing only the real permittivity to first order at fixed imaginary permittivity instead gives the factor $`3\sigma k`$ directly using $`\delta\epsilon'=2\epsilon_{\rm vac} n d`$. This comparison quantifies the convention. The inequality alone need not be sharp and it cannot replace a mode computation for a concrete sensor.

Using the stronger coefficient just derived from the cited results raises the small-change threshold to $`(9\sqrt3/2)\sigma k\,n/\sqrt{n^2+k^2}`$ to leading order. In weak absorption its coefficient is about 7.79. Neither the coarse threshold nor integration against fixed positive detector weights is claimed as a new result.

## Context and sources

For a lossy scalar change the two-state inequality follows from [Zanotto, Morichetti and Melloni, Laser & Photonics Reviews 9, 666 (2015), Eq. (2)](https://arxiv.org/abs/1810.03451) and [Nadarloo and Ahangaran, The Tuning Budget of Light, Eq. (5) and Theorem 1](https://arxiv.org/abs/2612.01536). Frequency averaging and the approximate three-noise-unit times extinction floor are consequences of those bounds. The earlier [refractometry paper](https://arxiv.org/abs/0912.1688) also gives extinction scaling.

The separated-volume estimate above uses reference propagation from the pattern to the sensing region in place of a loss denominator on the changed material. The pole test assumes the expansion and an error budget are supplied.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3619) · [arXiv 2605.24738](https://arxiv.org/abs/2605.24738)
