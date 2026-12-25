# An exact aperture spectrum and an optimal scan design for random-phase electron probes

Calibrated coherent masks in an image-conjugate plane, overlapping translated scans, full diffraction detection. Per-delivered and per-upstream information, nonpiston phase precision and normalized Zernike comparison.

The Fisher spectrum separates a random-walk factor depending only on open pixel count from the aperture autocorrelation. Balanced pair coverage minimizes mean local variance. At half fill on a 4 by 4 field, two adjacent rows require about 0.212 times the specimen dose and 0.424 times the upstream dose of normalized 2D Zernike contrast [Eq. (2) at C = 1/2](https://arxiv.org/pdf/2408.10590#page=4). The ideal periodic model shifts just the discrete DC mode, giving a tenfold smaller reference variance than the paper's finite phase plate. Against that ideal reference the corresponding ratios are 2.119 and 4.237. The ordering therefore reverses. A checkerboard at the same fill has an exact extra null mode.

## Protocol and dose

Take $`N`$ equal-area phase pixels on a periodic two-dimensional grid. The specimen is diagonal with entries $`e^{i\phi_j}`$. An aperture $`M`$ of $`m\ge2`$ open pixels transmits fraction $`f=m/N`$ of uniform incident intensity, with zero transmission elsewhere. A lossless unit-magnification relay images the known mask onto the specimen. In each exposure use independent uniform phases on its open pixels, recorded as part of the design. Use every translate equally, so adjacent exposures can overlap and expected fluence is uniform. Detect all pixels after a unitary discrete Fourier transform. This is a specified coherent probe family. It does not approximate a far-field plate by discarding diffraction without a relay.

Conditional on transmission the probe amplitudes have magnitude $`1/\sqrt m`$ on the support. With $`D`$ electrons on the specimen in expectation the upstream budget is $`D/f`$. Upstream rejection contains no specimen information. Poisson exposure counts give the same information per expected delivered electron as multinomial detection. Average Fisher matrices conditional on the calibrated probes, not the intensities before differentiation. Randomize freshly across many frames, or take the exact randomized design with an observed phase label. A finite list can be treated by the same derivative formula without ensemble averaging.

## A random walk with a clipped endpoint

At a given detector pixel absorb the Fourier phases and object into the iid unit phasors $`z_j`$, set $`S=\sum_{j\in M}z_j`$ and write

```math
p=|S|^2/(Nm),\qquad \partial_jp=-2\,\mathrm{Im}(S^*z_j)/(Nm).
```

Dark outcomes occur with probability zero over masks. For any illuminated $`j`$, summing the expected squared score over all pixels gives $`4\mathbb E\sin^2(\arg z_j-\arg S)/m`$. The other $`m-1`$ phasors have resultant length $`R`$ independent of their angle relative to $`z_j`$. The conditional angular mean is

```math
\int_0^{2\pi}\frac{R^2\sin^2 t}{1+R^2+2R\cos t}\frac{dt}{2\pi}
=\frac12\min(1,R^2).
```

Expand the Poisson kernel at $`R<1`$, use $`1/R`$ for $`R>1`$ and take the continuous limit at unity. With $`\kappa_m=\mathbb E\min(1,R^2)`$ the diagonal is $`2\kappa_m/m`$. Permutation symmetry at each detector and the exact piston null force the full per-probe average

```math
F_M=\frac{2\kappa_m}{m-1}\left[\operatorname{diag}1_M-\frac{1_M1_M^\top}{m}\right].
```

For example $`\kappa_2=1`$ and $`\kappa_3=4/3-\sqrt3/\pi`$. The phase-independence holds for arbitrary object phases in this ensemble.

## Geometry and optimum

Writing $`A_M(q)=\sum_{x\in M}e^{-iq\cdot x}`$, the equal-shift average has eigenvalues

```math
\lambda_q=\frac{2\kappa_m m}{N(m-1)}\left(1-\frac{|A_M(q)|^2}{m^2}\right).
```

This follows by evaluating the quadratic form on a normalized Fourier mode and using translation invariance. The invisible modes are exactly the characters constant on the support. Equivalently the differences of open sites must generate the full grid. Redistributing dose among translations cannot recover a mode invisible to every one.

All weighted designs of this mask size have trace $`2\kappa_m`$. For a fixed mask shape, symmetrizing by translations cannot increase the trace of the inverse on the nonpiston space by convexity. If the shape can also be varied, the harmonic-arithmetic mean inequality bounds that inverse trace below by $`(N-1)^2/(2\kappa_m)`$. Equality requires a scalar on the nonpiston subspace. The uniform ensemble of all $`m`$-subsets achieves this by symmetry, as does any balanced pair incidence design with uniform point weights. This result includes the dose cost of changing the amplitude modulation, without counting undelivered electrons as probe measurements.

## Reference and ratios

Use the posing paper as the primary reference. Its finite central phase plate is sized relative to the illuminated field to avoid an external reference. With its 2D normalization $`C=1/2`$, squaring Eq. (2) gives

```math
 V_{\rm paper}=\frac{1-2C^2+2C^4}{4C^4}\frac{N-1}{D}
              =\frac{5(N-1)}{2D}.
```

For a second, ideal periodic reference use the uniform state and multiply the zero spatial frequency by $`i`$ after the sample. Linearizing at a flat specimen gives $`p_j=1/N+2(\phi_j-\bar\phi)/N+O(\phi^2)`$ up to sign. Hence $`F_Z=4(I-11^\top/N)/N`$. The comparison is at the weak-phase operating point and removes one common phase. For local unbiased estimation compare mean pixel variance $`\mathrm{tr}(F^+)/(DN)`$ on the identifiable space, assigning infinite cost for additional nulls. The discrete reference has $`V_{\rm DC}=(N-1)/(4D)`$ because the projector has rank $`N-1`$. It assumes an exact operation on a single orthogonal Fourier mode. The finite-field plate of the paper has a different phase response. The factor of ten comes from the reference variance, independently of any losses at the probe mask. Use the same field, phase convention and target variance for each comparison. Both reference budgets take delivered and upstream counts equal. The specimen dose relative to the periodic DC model is

```math
R_M=\frac{2(m-1)}{m\kappa_m}\frac1{N-1}\sum_{q\ne0}
\left(1-|A_M(q)|^2/m^2\right)^{-1}.
```

The equivalent upstream ratio is $`R_M/f`$. Since at fixed variance dose scales linearly with the variance coefficient, the two primary ratios to Eq. (2) are $`R_M/10`$ and $`R_M/(10f)`$. For balanced designs the ratio is $`2(N-1)/(N\kappa_m)`$. Ideal phase-only random illumination is exactly the full-mask case. Divide either dose column by its full-mask entry to compare to that reference.

## Equal field examples

On a $`4\times4`$ grid the following ratios use the exact spectra with only the scalar $`\kappa_m`$ estimated.

| aperture | fill | delivered / paper | upstream / paper | delivered / DC | upstream / DC | delivered / full phase | upstream / full phase |
|---|---|---|---|---|---|---|---|
| corner of three sites | 3/16 | 0.2689 | 1.4340 | 2.6888 | 14.3401 | 1.3885 | 7.4054 |
| two by two square | 1/4 | 0.2278 | 0.9114 | 2.2785 | 9.1139 | 1.1766 | 4.7065 |
| one complete row | 1/4 | infinite | infinite | infinite | infinite | infinite | infinite |
| two adjacent rows | 1/2 | 0.2119 | 0.4237 | 2.1186 | 4.2373 | 1.0941 | 2.1882 |
| checkerboard | 1/2 | infinite | infinite | infinite | infinite | infinite | infinite |
| three adjacent rows | 3/4 | 0.1963 | 0.2618 | 1.9632 | 2.6176 | 1.0138 | 1.3518 |
| full random phase | 1 | 0.1936 | 0.1936 | 1.9364 | 1.9364 | 1.0000 | 1.0000 |

The checks differentiate detector intensities independently by finite differences, test the spectral trace identity and use 240000 walks. Under independent sampling, Hoeffding and a union bound give simultaneous absolute uncertainty below 0.00580 on the five reported $`\kappa_m`$ at failure probability $`10^{-6}`$. Apply the endpoints to the reciprocal for dose intervals. For example the two-row specimen ratio to DC lies approximately in $`[2.105,2.133]`$ with this sampling allowance. Dividing both endpoints by ten gives $`[0.2105,0.2133]`$ relative to Eq. (2). The factor of two from half transmission also keeps the upstream interval below unity. This addresses integration error only. Actual calibration error, partial coherence, relay loss and detector truncation require a new likelihood.

## Context and sources

The low-dose comparison in arXiv:2408.10590, calibration in arXiv:2608.05749 and information approach in arXiv:2010.09786 provide context. I derive the finite-mask coefficient, its frequency decomposition and an optimal incidence design for known pre-specimen probes. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6814) · [arXiv 2408.10590](https://arxiv.org/abs/2408.10590) · [arXiv 2608.05749](https://arxiv.org/abs/2608.05749) · [arXiv 2010.09786](https://arxiv.org/abs/2010.09786)
