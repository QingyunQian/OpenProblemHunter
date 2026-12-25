# Conditional pole detection and material bounds for fixed optical readout

Partial result for reciprocal passive devices and a fixed readout. The pole-sum test takes the background, residues, poles and parameter derivatives as inputs. Deriving them from Maxwell modes for a specific sensor remains open.

The finite-change floor for a lossy perturbation requires positive loss throughout its support in both states. The second floor needs positive separation of sensing and design regions. Neither gives a universal positive floor for lossless contact or arbitrary shape change. The conditional coherent pole calculation brackets first threshold crossings including a given truncation budget.

## Measurement and modal test

Use peak phasors with time factor $`\exp(-i\omega t)`$ and absolute permittivities. Ports are lossless and power normalized. Fix a nonnegative incoherent frequency weight $`w`$ of integral one in the detector bandwidth. With baseline known and rms additive noise $`\sigma`$ define

```math
D=\inf\{d>0:|P(d)-P(0)|\ge3\sigma\},\qquad P(p)=\int w |t(\omega,p)|^2d\omega.
```

Take infinity for an empty set and reverse the perturbation for the opposite sign. No retuning is allowed. This is a one-sided power threshold. The twice-offset convention doubles a one-sided parameter offset in a symmetric line-shift test.

Use the scattering amplitude expansion $`t=b+\sum_j r_j/(\omega-z_j)`$ in the band. Include analytic background, nonresonant transmission and any continuum remainder required by the port problem. Multiple poles use their full principal parts. Substitute the sum before squaring and locate the first crossing of either threshold. This retains the cross terms even for a Fano zero. For example the small-change slope is

```math
P'=2\Re\int w\bar t\left[b'+\sum_j\left(\frac{r'_j}{\omega-z_j}+\frac{r_j z'_j}{(\omega-z_j)^2}\right)\right]d\omega.
```

At a stationary readout use $`\sqrt{6\sigma/|P''|}`$ to leading order for a nonzero second derivative. The finite root remains primary. If the amplitude approximation has uniform error $`\epsilon`$, passivity gives power-difference error at most $`4\epsilon+2\epsilon^2`$. First crossings for the approximate curve at thresholds shifted down and up by this amount bracket the true threshold, without monotonicity. Clip the lower bracket to zero if necessary.

## A geometry-independent two-state bound

For the same incident channel at zero perturbation and reciprocal injection from the detector at $`d`$, denote electric fields by $`E_0,E_d^{\rm rev}`$. Unconjugated Lorentz reciprocity gives

```math
|t_d-t_0|=\frac{\omega}{4}\left|\int_U E_d^{\rm rev}\cdot(\epsilon_d-\epsilon_0)E_0\,dV\right|.
```

Indeed the divergence of the antisymmetrized electric-magnetic flux is the material difference term times $`i\omega`$. Oppositely traveling dual unit-power modes have reaction magnitude four (each conjugate power flux is two). Equal-direction outgoing terms cancel. This holds for either port type and includes field redistribution without a Born approximation.

Suppose on the change support $`U`$ the two loss matrices satisfy $`\Im\epsilon_j\ge l_j I>0`$. Poynting balance gives $`\int_U |E_j|^2\le2/(\omega l_j)`$ for each experiment. Cauchy and $`|t_j|\le1`$ imply

```math
\big||t_d|^2-|t_0|^2\big|\le\min\left(1,\frac{\|\epsilon_d-\epsilon_0\|_\infty}{\sqrt{l_0l_d}}\right).
```

Average this bound before comparing to $`3\sigma`$. The stated linear floor follows for common lower bound $`l(\omega)`$ and additive change $`d\,\partial_p\epsilon`$. This proof needs no resonance count, modal normalization or spectral isolation.

## A separated lossless perturbation

Suppose instead a fixed sensing domain $`U`$ lies a positive distance from a bounded design region $`V`$. Incorporate the entire prescribed sensing perturbation into a known reference environment at each $`p`$. Assume its outgoing electric Green map $`G_p`$ from polarization in $`V`$ to field in $`U`$ has finite operator norm. A square-integrable kernel gives a computable upper bound. Let the patterned contrasts in $`V`$ be zero or have norm at most $`M`$ and absolute loss at least $`l_V>0`$ where present. For each illumination,

```math
\|E_p\|_{L^2(U)}\le B_p=\|E_p^{\rm bg}\|_{L^2(U)}+\|G_p\|M\sqrt{2/(\omega l_V)}.
```

This follows by treating the actual contrast polarization as a source. Reciprocity therefore bounds the power difference by $`\omega\|\epsilon_d-\epsilon_0\|_\infty B_0 B_d^{\rm rev}/2`$, again capped at one. Uniform upper bounds on these factors over the permitted perturbation interval produce an explicit floor for additive perturbations in the same readout. The design-volume bound is valid for all patterns at once.

## Interference check

Take the equal coherent combination of a through arm and two cascaded lossless all-pass factors $`(x-ia)/(x+ia)`$ with $`a=1,2`$, $`x=\omega-\omega_c-p`$. Its intensity is $`(x^2-2)^2/[(x^2+1)(x^2+4)]`$. The script integrates a finite symmetric passband, showing zero linear slope but a finite threshold for a passive two-pole response.

## Index interpretation

For one frequency and a scalar dielectric $`\epsilon=\epsilon_{\rm vac}(n+i k)^2`$ with $`n,k>0`$, keep the extinction $`k`$ fixed and change $`n`$ by $`d`$, with $`n+d>0`$. The exact two-state upper bound for the power change, before capping at one, is
```math
 \frac{|d|\sqrt{(2n+d)^2+4k^2}}{2k\sqrt{n(n+d)}} .
```
It follows by using both endpoint losses in the reciprocity estimate. For a threshold $`3\sigma`$ this yields the necessary inequality
```math
 d^2[(2n+d)^2+4k^2]\ge36\sigma^2 k^2 n(n+d).
```
At small change the leading detection floor is $`3\sigma k\,n/\sqrt{n^2+k^2}`$, hence approximately $`3\sigma k`$ for weak absorption. Changing only the real permittivity to first order at fixed imaginary permittivity instead gives the factor $`3\sigma k`$ directly using $`\delta\epsilon'=2\epsilon_{\rm vac} n d`$. This comparison quantifies the convention. The inequality alone need not be sharp and it cannot replace a mode computation for a concrete sensor.

## Context and sources

[Skafte-Pedersen et al., Material Limitations on the Detection Limit in Refractometry](https://arxiv.org/abs/0912.1688) already obtain an absorption scale of the order of the extinction coefficient. The contribution here is a necessary finite-change bound for fixed normalized ports and a specified intensity threshold, with spectral weights, no isolated-resonance assumption and a separate bound under spatial separation.

I use the fundamental-limits tutorial as context. Reciprocity and power conservation are standard ingredients. The increment is the common fixed-readout finite-change certificate including its spectral weighting, model error and separated sensing variant. I found no prior Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3619) · [arXiv 2605.24738](https://arxiv.org/abs/2605.24738)
