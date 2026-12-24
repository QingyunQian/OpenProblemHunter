# Gravity acting on the emitted matter wave can give either sign of the collective sensing advantage

Numerical and analytic answer for uniform acceleration, one excitation, two trapped sites with a lowest tight-binding band coupled to a quadratic untrapped continuum. Readout uses the two emitters alone.

At fixed time the shared versus separate continuum QFI ratio changes from 2.664 to 0.741 on doubling detuning at separation 10. At separation 7 and unit detuning, increasing coupling from 0.36 to 0.50 takes it from 1.283 to 0.526. The larger gain is mostly in the unconditional binary survival readout.

## Band, force and resource comparison

In length units $`l`$, time units $`m l^2/\hbar`$, set $`m=\hbar=1`$. Dimensionless $`g`$ is physical acceleration times $`m^2 l^3/\hbar^2`$, positive for force downwards. Use the open two-site restriction of a lowest tight-binding band $`D-2H\cos(kd)`$, site centers $`x_i=\pm d/2`$ and tilt $`g x_i`$. The excited trapped amplitudes have one excitation in total initially, $`a=(1,1)/\sqrt2`$. The field is initially empty. Released atoms have Hamiltonian $`p^2/2+g x`$ on the line, with no lattice potential in that internal state. A real Raman coupling $`J`$ maps site $`i`$ to the normalized continuum form factor

```math
f_i(k)=(2s^2/\pi)^{1/4}\exp(-s^2k^2-ikx_i),\qquad s=0.30 .
```

The reverse map is its adjoint. This specifies an effective band model with Gaussian outcoupling, independently tunable barrier and gap to higher trapped bands taken large. The site states are orthogonal. The emitted packets need not be. There are no continuum walls or artificial returns. In the control, give each site its own copy of the continuum, keeping all other parameters, including hopping, fixed. We also switch hopping off on **both** sides, giving strictly independent emitters on the control side.

## Exact finite-memory-time calculation

Remove $`D`$ as a common energy. Eliminating the continuum gives

```math
\dot a=B a+\int_0^t K(u)a(t-u)\,du,\qquad B=-ig\,{\rm diag}(x_i)+iH\sigma_x .
```

The kernel is $`-J^2 e^{iDu}\langle f_i|e^{-iu(p^2/2+gx)}|f_j\rangle`$. In momentum space shift the initial momentum to $`k+gu`$ for final momentum $`k`$. Integrating the kinetic energy along this characteristic gives phase $`-u(k+gu/2)^2/2-g^2u^3/24`$. Completing the remaining Gaussian gives, with $`b=2s^2+iu/2`$,

```math
K_{ij}=-J^2\sqrt{2s^2/b}\exp\left[iDu-\frac{s^2g^2u^2}2-\frac{ig^2u^3}{24}-\frac{igu(x_i+x_j)}2-\frac{(x_i-x_j)^2}{4b}\right].
```

Use the continuous square root starting at one. Set only the off-diagonals to zero in the control. For zero hopping the site phases can remove the midpoint tilt on each diagonal, leaving identical survival dynamics there. Omitting the tilt from the propagator would fail this check. A common shift of the height origin adds just a common phase.

For $`v=\partial_g a`$ solve the same equation with $`v(0)=0`$ and extra forcing $`B'a+K'*a`$, where

```math
K'_{ij}=K_{ij}[-s^2gu^2-igu^3/12-iu(x_i+x_j)/2].
```

Tracing out the waves yields $`aa^\dagger\oplus(1-S)`$ with $`S=a^\dagger a`$. The block weights contribute their binary Fisher information and the normalized surviving pure state contributes its pure-state QFI times its probability. Thus

```math
F_g=\frac{4(\Re a^\dagger v)^2}{S(1-S)}
+\frac{4|a_1 v_2-a_2 v_1|^2}{S}.
```

This includes failed survival events. Multiply by $`(m^2 l^3/\hbar^2)^2`$ for physical units.

## Equal-time results

Set $`T=20`$, $`g=0.025`$, $`H=0.001`$. Columns are separation, outcoupling, detuning, shared QFI, control QFI, their ratio and the ratio with both hoppings zero.

| d | J | D | shared | control | ratio | flat |
|---:|---:|---:|---:|---:|---:|---:|
|7|0.36|1|530.70|413.63|1.283|1.299|
|7|0.50|1|76.39|145.34|0.526|0.518|
|10|0.50|1|787.16|295.43|2.664|2.675|
|10|0.50|2|968.36|1306.95|0.741|0.737|
|4|0.50|1|84.34|48.42|1.742|1.730|
|7|0.36|0.5|343.59|619.71|0.554|0.549|

For scale, at $`k_0=\sqrt{2D}`$ the free transit estimate is $`d/k_0`$, the zero-force golden-rule width $`4\pi J^2|f_i(k_0)|^2/k_0`$ (two roots). Their product is about 0.95 in row one and 2.62 in row three. Neither estimate is used to evolve the state. As an independent lifetime diagnostic in the flat control, the code reports survival at the estimated transit time. Quadratic dispersion produces a broad return, so there is no single exact delay. In row three $`S\simeq0.060`$ and the two contributions are 769.34 and 17.81. In row two they are 0.039 and 76.35. Gains need not track population alone. Since the kernels and sensitivities are smooth on compact time intervals and both weights are interior, the strict comparisons indicate open regimes, with the exact ratio test given by the integral equations.

## Reproduction and error diagnostics

Use composite trapezoid for the convolution and trapezoid for the outer evolution, solving each two-by-two endpoint system before the tangent system. On finite intervals smoothness gives inner error $`O(h^2)`$, outer local error $`O(h^3)`$ and endpoint inverse $`I+O(h)`$. The maximum history error obeys $`e_{k+1}\le(1+C_T h)e_k+C_T h^3`$, hence second-order convergence, also for the tangent. The script shows 200, 400 and 800 steps, with 400 to 800 changes below 0.002 in the primary ratios. Flat controls use 400 steps. At zero hopping the independent phase-only part of the QFI must equal $`S(dT)^2`$ exactly in the continuum time limit. This tests both the tangent and the phase convention.

## Context and sources

Dhara et al. motivate the delay comparison and Kim et al. the matter-wave setting. Here the force enters the full retarded continuum kernel and its derivative. The control keeps single-site memory and changes only cross propagation. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8213) · [arXiv 2605.05434](https://arxiv.org/abs/2605.05434) · [arXiv 2311.09474](https://arxiv.org/abs/2311.09474)
