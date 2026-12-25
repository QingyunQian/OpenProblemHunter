# Acceleration-dependent reversals in emitter-only matter-wave sensing

**Partial result**. Two trapped emitters and a quadratic matter-wave continuum in the lowest-band model. The new numerical comparison varies the acceleration being sensed. An explicit local emitter measurement attains the QFI at a calibrated operating point.

For $`T=20`$, $`H=0.001`$, $`(d,J)=(10,0.5)`$ and $`g=(0.0125,0.025,0.04)`$, the shared-to-separate emitter QFI ratios are $`(2.782,2.664,0.183)`$ at detuning 1 and $`(0.403,0.741,1.295)`$ at detuning 2. Thus the advantage reverses in opposite directions on the two detunings. Among 64 triples the respective gain counts are 15, 23 and 27. Five triples gain at the middle acceleration and lose at both endpoints. The earlier time and joint-readout comparison is specific to $`g=0.025`$.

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

## A locally attaining emitter-only measurement

At a fixed nominal $`g`$, put $`\psi=a/\sqrt S`$ and $`z=v-\psi\langle\psi,v\rangle`$. First project onto the vacuum and single-excitation sectors. In the latter measure the two orthogonal vectors

```math
|\pm\rangle=\frac{1}{\sqrt2}\left(\psi\pm\frac{z}{\|z\|}\right).
```

When $`z=0`$ any basis with both overlaps nonzero suffices. Keep the basis **fixed** in the derivative. The probabilities at calibration are $`1-S,S/2,S/2`$ with derivatives $`-S',S'/2+\sqrt S\|z\|,S'/2-\sqrt S\|z\|`$. Their classical information is $`S'^2/[S(1-S)]+4\|z\|^2`$, exactly the emitter QFI above. This uses a coherent two-site analyzer on the surviving excitation and no measurement of the escaping atom. It is local in the parameter and assumes $`0<S<1`$. Implementing a fixed analyzer without calibration would require a separate performance analysis.

## Symmetry and an analytic small-time regime

Exchanging the sites takes the kernels and free generator at $`g`$ to those at $`-g`$. The initial vector is symmetric. Hence $`a(-g)=\sigma_x a(g)`$, $`v(-g)=-\sigma_x v(g)`$ and the emitter QFI is even. In particular the survival contribution vanishes at zero acceleration when the sector weights are interior.

For an analytical check at $`g=0`$, let $`K_0,K_c`$ be the common diagonal and cross kernels, including the factor $`-J^2`$. A hat denotes a Laplace transform at $`p`$ in the right half-plane. Define

```math
A=p-\widehat K_0,\quad B=iH+\widehat K_c .
```

The even amplitude has transform $`1/(A-B)`$. The derivative lives in the odd sector and is driven by the tilt and the derivative of the diagonal kernel. In the even and odd basis $`(1,\pm1)/\sqrt2`$ its odd component satisfies

```math
\widehat v_-=\frac{id}{2}\,\frac{1-\partial_p\widehat K_0}{(A-B)(A+B)}.
```

Indeed the off-diagonal kernel has zero derivative at zero and the diagonal derivative on the even state gives $`id\,uK_0(u)/2`$ in the odd channel. The independent control sets $`K_c=0`$. Thus at zero acceleration the comparison is exactly one of squared odd responses $`4|v_-|^2`$ even though the even amplitudes themselves may be very different.

For example when $`H=g=0`$, the control has $`v_-^{(0)}=idt\,a_+^{(0)}(t)/2`$ by differentiation in $`p`$. The ratio of the two **transforms** is $`1/(1-\widehat K_c^2/A^2)`$. Since $`\widehat K_c=K_c(0)/p+O(p^{-2})`$, the leading term of the transform difference is $`(id/2)K_c(0)^2/p^6`$. These coefficient comparisons are equivalently Taylor comparisons of the Volterra equations at zero, valid to finite order because all kernels are smooth there. For $`d,J>0`$,

```math
\frac{F_{\rm shared}(t,0)}{F_{\rm control}(t,0)}
 =1+\frac{J^4 e^{-d^2/(4s^2)}}{60}t^4+O(t^5).
```

Here the difference of the odd amplitudes starts at $`(id/2)K_c(0)^2t^5/120`$ and the control starts at $`idt/2`$. This strictly positive early term is an overlap effect of the specified Gaussian packets and becomes exponentially small with separation. It cannot by itself explain the finite-time reversals.

## Dependence on the acceleration being sensed

Hold $`T=20,H=0.001,d=10,J=0.5`$ fixed. The [acceleration table](force.csv) first uses 161 values $`g=0,0.00025,\ldots,0.04`$ at each of two detunings. Step counts are 400, 800 and 1600. The reported ratio uses the finest step. The maximal absolute change from 800 to 1600 is below 0.000354 for $`D=1`$ and 0.000060 for $`D=2`$.

| detuning | $`g`$ | shared total | shared population | separate total | ratio |
|---:|---:|---:|---:|---:|---:|
|1|0|493.66|0|343.63|1.4366|
|1|0.0125|921.20|678.84|331.14|2.7819|
|1|0.025|787.20|769.38|295.48|2.6641|
|1|0.04|41.31|7.24|226.05|0.1828|
|2|0|1007.81|0|1337.93|0.7533|
|2|0.0125|535.06|175.86|1327.97|0.4029|
|2|0.025|968.30|72.99|1306.91|0.7409|
|2|0.04|1645.06|1.92|1269.89|1.2954|

Classify a fine point by the sign of ratio minus one only when its magnitude exceeds the greater of 0.0001 and five times the last mesh change. The $`D=1`$ cut has 138 gains followed by 23 losses. The adjacent sign change is between 0.03425 and 0.03450. The $`D=2`$ cut has 115 losses followed by 46 gains, with the adjacent change between 0.02850 and 0.02875. These are numerical sign comparisons. They do not rule out intervening structure. At $`g=0.025`$ the $`D=1`$ gain is mostly survival information. At $`g=0.04`$ the $`D=2`$ advantage instead comes almost entirely from the conditional state. The two reversals thus have different readout signatures.

The remaining 192 rows use the original $`4\times4\times4`$ choices of $`d,J,D`$ at $`T=20,H=0.001`$ for three accelerations and 200, 400, 800 steps. With the original 0.005 floor and the same five-change rule the counts are

| $`g`$ | gain | loss | unresolved |
|---:|---:|---:|---:|
|0.0125|15|49|0|
|0.025|23|41|0|
|0.04|27|36|1|

Only three triples gain at all three values. Nineteen lose throughout these samples and five show loss, gain, loss in that order. The unresolved triple is $`(10,0.25,1)`$ at $`g=0.04`$. The row at $`g=0.025`$ reproduces the earlier table below to its stated precision. The two grids have different step counts and hence small last-digit variations. The script checks all classifications, compares analytic tangents with centered differences in $`g`$ on 12 evolutions, checks reflection and computes the probabilities of the locally attaining measurement.

## Equal-time results at $`g=0.025`$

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

## Joint atom and field information at the reference operating point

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

### Parameter map at $`g=0.025`$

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
