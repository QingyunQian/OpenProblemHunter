# Orientation tomography with dissimilar clocks including a second-order boost channel

Ratio response, coefficient isolation, benchmark comparison accuracy and an isotropic-coefficient test for a Yb ion and scalar Sr clock. General unequal tensor responses are included.

Interleaved axis differences reconstruct a five-component tensor without calibrating a scalar clock offset. The orbital first harmonic isolates the three mixed components, and the second harmonic after a spatial subtraction tests the time-time coefficient. The most stringent spatial comparison here requires fitted fractional uncertainty below about $`9.5\times10^{-19}`$.

## Clock response

Use symmetric lower-index $`c`$ with Minkowski trace zero, $`w=c_{TT}`$, $`u_J=c_{TJ}`$ and $`c_{JK}=G_{JK}+w\delta_{JK}/3`$, $`G`$ traceless. Define the lab spatial tetrad by pure boosting the Sun spatial basis with time components $`+\gamma v_j`$ and spatial block $`D=I+(\gamma-1)\hat v\hat v^T`$. Rotate the clock axes into this basis. This fixes the mixed-component sign convention. The local spatial tensor is

```math
B=D(G+wI/3)D+\gamma(vu^TD+Du v^T)+\gamma^2 w vv^T .
```

Let $`K_i=3\Delta\langle T^{(2)}_0\rangle_i/(6m_e h\nu_i)`$ in the clock's quantization direction. From the tensor energy shift $`-\Delta\langle T^{(2)}_0\rangle(\mathrm{tr}B-3n^TBn)/(6m_e)`$ the log frequency ratio has modulated part

```math
y=y_{\rm scalar}+
[K_1(n_1 n_1^T-I/3)-K_2(n_2 n_2^T-I/3)]:B .
```

The colon denotes entrywise contraction. The scalar response can differ between species and can include boost and gravity signals. Interleave axes at fixed time to cancel it. If both transitions have tensor response, modulate one while keeping the other fixed, then interchange. Simultaneous identical rotations with matched coefficients can lose rank.

For fixed lab fields one can insert $`n=(s\cos\psi,s\sin\psi,c)`$, $`s=\sin\chi`$, $`c=\cos\chi`$, $`\psi=\omega_\oplus t+\phi`$. The contraction per unit $`K`$ is

```math
(3c^2-1)(B_{ZZ}-\mathrm{tr}B/3)/2
+2sc(B_{XZ}\cos\psi+B_{YZ}\sin\psi)
+s^2[(B_{XX}-B_{YY})\cos(2\psi)/2+B_{XY}\sin(2\psi)].
```

Take a weighted difference for the two axes. Annual changes in $`B`$ generate sidebands. A single fixed geometry with a fitted constant cannot in general recover the static axial component.

## Full-rank schedule

Specify the $`^{171}`$Yb$`^+`$ E3 transition to $`F=3,m_F=0`$, with $`|K|=3(2.6\times10^{16})/(6.42121\times10^{14})\simeq121.5`$ from Sanner et al. Use a spin-zero Sr isotope with the $`J=0\to0`$ optical transition as the scalar reference in the ideal electronic limit. Its rank-two diagonal matrix elements vanish by angular momentum selection. Field-induced admixtures used in interrogation require calibration or averaging. Use axes tracked in the celestial basis, or reconstruct in the rotating lab basis and transform the fitted tensor.

The difference of ratios for $`e_i,e_j`$ divided by $`K`$ gives $`B_{ii}-B_{jj}`$. The difference for $`(e_i+e_j)/\sqrt2,(e_i-e_j)/\sqrt2`$ divided by $`2K`$ gives $`B_{ij}`$. Two diagonal differences and three off-diagonals determine the traceless tensor. Assume switches fast on modulation scales or use time-stamped fits.

To second order with brackets denoting traceless projection,

```math
[B]=G+[vu^T+uv^T]+\left[\tfrac12(vv^TG+Gvv^T)+\tfrac43wvv^T\right]+O(|v|^3\|c\|).
```

For a circular orbit write $`v=\beta(e_X\cos l+e_b\sin l)`$ with $`e_b`$ the other unit vector in the ecliptic and $`l`$ annual phase in this convention. The cosine harmonics of $`B_{XX}-B_{YY},B_{XY},B_{XZ}`$ are $`2\beta u_X,\beta u_Y,\beta u_Z`$ to this order. Thus all three **raw contrast** gains are $`2|K|\beta`$. Use the known Earth ephemeris, axial rotation boost and the exact tetrad in an experimental regression.

## Required precision

Take $`\beta=10^{-4}`$. For a benchmark one-sigma coefficient error $`\sigma_j`$, require a smaller fitted contrast uncertainty than the gain times $`\sigma_j`$. Use the spatial uncertainties of Table 1 in arXiv 2206.00570 and mixed uncertainties in arXiv 1809.10742, with $`X-Y`$ denoting the full diagonal difference.

| component | reference uncertainty | fractional uncertainty to beat |
|---|---:|---:|
| XX minus YY | $`7.8\,10^{-21}`$ | $`9.47\,10^{-19}`$ |
| XY | $`3.9\,10^{-21}`$ | $`9.47\,10^{-19}`$ |
| XZ | $`9.3\,10^{-21}`$ | $`2.26\,10^{-18}`$ |
| YZ | $`8.9\,10^{-21}`$ | $`2.16\,10^{-18}`$ |
| TX | $`8.4\,10^{-17}`$ | $`2.04\,10^{-18}`$ |
| TY | $`8.5\,10^{-17}`$ | $`2.06\,10^{-18}`$ |
| TZ | $`1.6\,10^{-16}`$ | $`3.89\,10^{-18}`$ |

These are uncertainties **after** differencing and fitting. For independent orientation averages with equal errors the difference costs $`\sqrt2`$, and harmonic regression and nuisance projections further change the covariance. Apply the actual design matrix to the noise model.

## Isotropic coefficient

In the orbital plane the cosine of twice the annual phase in $`B_{XX}-B_{bb}`$ has coefficient

```math
\beta^2\left[\tfrac12(G_{XX}+G_{bb})+\tfrac43w\right].
```

Subtract the measured spatial combination (its leading mean suffices to this order). This leaves a raw gain $`4|K|\beta^2/3\simeq1.62\times10^{-6}`$. For example a $`10^{-18}`$ fitted contrast error alone corresponds to about $`6.2\times10^{-13}`$ uncertainty on $`w`$. The factor $`4/3`$ includes the boosted isotropic spatial trace. A pure once-per-year isotropic signal from the orbital speed squared is absent for a circular orbit. In fixed rotating axes the same quadratic effect also appears in sidereal sidebands. Real orbital eccentricity, rotational boosts and potential modulation should be fitted separately. No gravitational response coefficient is needed for this kinematic option.

The script checks the small-speed inversion against exact tetrad contractions at two enhanced test speeds, including a nonzero traceless spatial contaminant.

## Context and sources

I use Sanner et al. for the Yb E3 matrix element and time-space uncertainties, the composite-pulse Yb test for spatial benchmarks and the clock redshift work for context. The contribution is a dissimilar-clock inversion including the boost-squared subtraction and explicit error targets. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1290) · [arXiv 1809.10742](https://arxiv.org/abs/1809.10742) · [arXiv 2206.00570](https://arxiv.org/abs/2206.00570) · [arXiv 2503.13564](https://arxiv.org/abs/2503.13564)
