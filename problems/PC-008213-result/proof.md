# Time-dependent emitter-only gravity sensing with retarded matter waves

Numerical and analytic answer for uniform acceleration, one excitation, two trapped sites with a lowest tight-binding band coupled to a quadratic untrapped continuum. Readout uses the two emitters alone.

Emitter-only readout at $`T=20`$ gives a shared-to-separate QFI ratio of 2.664 at $`(d,J,D)=(10,0.5,1)`$ but only 0.741 at twice the detuning. The latter rises to 1.489 at $`T=25`$. This gain is time and readout dependent. At the first point the joint atom-field ratio is 0.904 at $`T=20`$. The numerical map covers 64 parameter triples, three times and two hopping choices. It does not locate exact phase boundaries.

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

## Joint atom and field information

For comparison with the full pure-state observable in Dhara et al., the interaction-picture field wavefunction is a sum of contributions from emission at lookback time $`u`$,
```math
 b(k)=-iJ\sum_j\int_0^T F_{ju}(k)a_j(T-u)\,du,\quad
 F_{ju}= f_j(k+gu)e^{iDu-i(k^2 u+kg u^2+g^2u^3/3)/2}.
```
In the control take an orthogonal field for each site. With dot now denoting the acceleration derivative, replace $`a_j`$ under the integral by $`\dot a_j+W_{ju}a_j`$, where
```math
 W_{ju}=-2s^2u(k+gu)-i(x_ju+ku^2/2+gu^3/3).
```
Including the two emitters, put $`\Psi=(a,b)`$, $`L=\langle\Psi,\Psi\rangle`$. Use
$`4(\langle\dot\Psi,\dot\Psi\rangle/L-|\langle\Psi,\dot\Psi\rangle/L|^2)`$.
In particular the acceleration derivative of the free field propagation must be kept even after emission.

For a bra $`(i,u)`$ and ket $`(j,v)`$ the unweighted overlap is $`-K_{ij}(v-u)/J^2`$. The product of the two Gaussian wavefunctions has normalized complex moments with variance $`V=(4s^2+i(v-u))^{-1}`$ and mean $`-g(v+u)/2+i(x_i-x_j)V`$. Hence products of the two affine derivative factors use their values at this mean plus $`V`$ times the product of their slopes, conjugating bra coefficients before substitution. This integrates momentum exactly for a given temporal quadrature. [map.cpp](map.cpp) uses the resulting two-time integral. The Python program also integrates in real momentum at a reference point.

### Parameter map

The [complete CSV](map.csv) gives both raw QFIs and ratios for $`d=4,7,10,13`$, $`J=0.25,0.36,0.50,0.65`$, $`D=0.5,1,1.5,2`$, $`T=15,20,25`$ and $`H=0,0.001`$, with $`g=0.025`$. Ratios are shared divided by separate at the same time. For $`H=0.001`$ some illustrative slices are

|d,J,D|emitter ratio at 15|20|25|joint ratio at 15|20|25|
|---|---|---|---|---|---|---|
|4,0.25,1|0.920|0.806|0.675|1.354|1.368|1.346|
|7,0.36,1|1.181|1.283|1.340|0.881|0.810|0.762|
|7,0.50,1|0.072|0.526|1.701|0.923|0.867|0.827|
|10,0.50,1|2.119|2.664|1.891|0.947|0.904|0.871|
|10,0.50,2|0.603|0.741|1.489|0.937|0.887|0.851|

There is no contradiction with monotonicity under discarding the field. Each joint QFI exceeds its own emitter-only QFI. The **ratio** compares two different evolutions. At separation four the joint information can improve even when emitter readout worsens. At larger separations the opposite occurs and the comparison can reverse with time.

For each ratio $`R`$ record the change $`\Delta`$ from time step 0.05 to 0.025. Count a gain only when $`R>1+\max(0.005,5\Delta)`$, and a loss analogously below one. This is a numerical guard, not a rigorous enclosure. The following counts are the same for each hopping choice separately.

|time|emitter gain, loss, unresolved|joint gain, loss, unresolved|
|---|---|---|
|15|13, 50, 1|20, 35, 9|
|20|23, 41, 0|13, 44, 7|
|25|33, 31, 0|12, 51, 1|

Across the grid the largest observed emitter and joint ratio changes are below 0.047 and 0.00008 respectively. The maximum normalization defect is below 0.00008. The small-step data should be used with their per-row change columns, especially near one. The parameter survey is specific to this model and resource comparison.

## Reproduction and error diagnostics

Use composite trapezoid for the convolution and trapezoid for the outer evolution, solving each two-by-two endpoint system before the tangent system. On finite intervals smoothness gives inner error $`O(h^2)`$, outer local error $`O(h^3)`$ and endpoint inverse $`I+O(h)`$. The maximum history error obeys $`e_{k+1}\le(1+C_T h)e_k+C_T h^3`$, hence second-order convergence, also for the tangent. The original six-point benchmark at time 20 shows 200, 400 and 800 steps, with 400 to 800 changes below 0.002 in the primary ratios. Flat controls use 400 steps. At zero hopping the independent phase-only part of the QFI must equal $`S(dT)^2`$ exactly in the continuum time limit. This tests both the tangent and the phase convention.

## Context and sources

Dhara et al. motivate the delay comparison and Kim et al. the matter-wave setting. Here the force enters the full retarded continuum kernel and its derivative. The control keeps single-site memory and changes only cross propagation. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8213) · [arXiv 2605.05434](https://arxiv.org/abs/2605.05434) · [arXiv 2311.09474](https://arxiv.org/abs/2311.09474)
