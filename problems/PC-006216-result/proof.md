# Longitudinal visibility and a coherent radiation bound for a pair of 200 keV ring paths

A specified two-path ring in the lossless electron-optical and prescribed-current vacuum radiation approximation. Both branches are propagated for the same number of laps.

For 100 one-metre turns, 0.10 eV rms spread, 20 as differential delay per turn and 0.10 fs/eV differential slope, the longitudinal visibility is 0.95044. At 100 nm separation the radiation trace changes it by less than 0.00177, including arbitrary coherence between turns.

## Paths

Use a circular orbit of design circumference 1 m, $`R=1/(2\pi)`$ m. The second orbit is its translate by $`d=100`$ nm parallel to the uniform magnetic field. For kinetic energy $`K`$ use $`\gamma=1+K/(mc^2)`$ and $`\beta=\sqrt{1-\gamma^{-2}}`$. At $`K_0=200`$ keV set

```math
B=\gamma_0 m\beta_0 c/(eR)=0.0103612\ {\rm T}.
```

Each energy has radius $`R_K=\gamma m\beta c/(eB)`$ and period $`T_K=2\pi\gamma m/(eB)`$. Both branches have the same 4.79731 ns nominal time and 6.7473 fs/eV nominal slope. The common dispersion cancels. Angular motion in each lap is uniform at $`2\pi/T_K`$.

Allow a lossless lumped spectral phase plate at the seam on the sample branch. Its phase derivative times $`\hbar`$ is the excess group delay $`\delta(\epsilon)=\tau+D\epsilon`$ at $`\epsilon=K-K_0`$. It delays the next bending pulse accordingly. The ideal element has no bending radiation. A common delay may be added for causality. This is a transfer model for residual path and dispersion errors, with identical bends, not a magnetic-field difference. Specify $`\tau=0.020`$ fs, $`D=0.10`$ fs/eV. A constant phase can be scanned out. At the design speed the group-delay mismatch corresponds to about 4.17 nm per lap.

## Longitudinal trace

Take a Gaussian spectral probability density of standard deviation $`\sigma=0.10`$ eV and balanced arms, with transverse recombination independent of energy. In the absence of photon distinguishability the absolute coherence after $`N`$ turns is

```math
V_0=\left|\mathbb E\exp[iN(\tau\epsilon+D\epsilon^2/2)/\hbar]\right|
=(1+u^2)^{-1/4}\exp[-a^2/(2(1+u^2))],
\quad a=N\sigma\tau/\hbar,\quad u=N\sigma^2D/\hbar .
```

This follows by completing the square. The energy deviation is the same each lap. For a target $`v`$, require $`\log(1+u^2)/4+a^2/[2(1+u^2)]\le-\log v`$. At $`v=0.9`$ with the other error zero the tolerances are $`3.02148/N`$ fs or $`47.6537/N`$ fs/eV. They are separate intercepts. To guarantee a target including the bound below one may increase $`v`$ by the radiation error bound and retest at the proposed settings.

## Radiative trace with coherent returns

Use transverse outgoing vacuum modes. A prescribed classical current drives each oscillator linearly and its output is a displacement of vacuum up to a scalar phase. Include calibrated scalar self phases in the electron transfer phase. Let $`f`$ be the one-lap radiation amplitude in photon-number normalization, so $`\int\hbar\omega |f|^2=U_K`$, including directions and polarizations. The same-velocity endpoints permit the one-lap far-zone acceleration waveform to be concatenated, with no velocity jump. With $`t_j`$ the reference lap starts and $`\hat n`$ the emission direction, the two amplitudes are

```math
A=f\sum_{j=0}^{N-1}e^{i\omega t_j},\quad
B'=f\sum_{j=0}^{N-1}e^{i\omega t_j+i\omega(j\delta-\hat n_z d/c)}.
```

The field trace multiplies the integrand of the longitudinal average by

```math
e^{-X+iY},\quad X=\tfrac12\|A-B'\|^2,\quad Y=\Im\langle A,B'\rangle .
```

A conjugate convention changes both phase signs together. Keep the cross terms even when the spectrum is narrowly peaked at harmonics. By Cauchy–Schwarz for the lap sum and $`|1-e^{ix}|^2\le2|x|`$,

```math
X\le M_K=\frac{N^2 U_K}{\hbar c}\left[d+c(N-1)|\delta|/2\right].
```

The same upper bound applies to $`|Y|`$ by subtracting the real self inner product from the overlap and using $`|1-e^{ix}|\le |x|`$. Thus $`|e^{-X+iY}-1|\le\sqrt2 M_K`$. For ideal matched delays $`X`$ can be bounded more sharply by $`Nd U_K/(\hbar c)`$, since translation is common to all pulses and total radiated energy is $`NU_K`$ by time integration of the radiated power.

For transverse circular acceleration the Liénard power integrated over one period gives

```math
U_K=\frac{4\pi}{3}\alpha\hbar c\,\gamma^4\beta^3/R_K .
```

It is increasing over the incident band and below $`4.775\times10^{-8}`$ eV up to $`K_0+8\sigma`$. Bound the visibility change by the mean absolute integrand change. In $`M_K`$ use that upper energy and replace $`|\delta|`$ in the average by $`|\tau|+|D|\sigma\sqrt{2/\pi}`$. Bound the two Gaussian tails outside eight standard deviations by twice their probability, less than $`3\times10^{-15}`$. Equivalently one may discard and renormalize that tail with the same absolute budget.

| turns | longitudinal visibility | maximum absolute radiation correction, rounded up |
|---:|---:|---:|
|1|0.99999481|0.000000035|
|10|0.99948091|0.00000472|
|50|0.98716990|0.000262|
|100|0.95044325|0.001764|

The error estimate deliberately permits inter-turn enhancement. It shows why a total radiated photon count alone would be a poor distinguishability estimate for these paths. For sufficiently many turns this conservative bound loses resolving power.

## Context and sources

Kruit et al. supply the ring motivation. I combine a differential spectral transfer function with a bound on the complete vacuum coherent-state overlap that requires no independent-turn photon assumption. No prior Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6216) · [arXiv 1510.05946](https://arxiv.org/abs/1510.05946)
