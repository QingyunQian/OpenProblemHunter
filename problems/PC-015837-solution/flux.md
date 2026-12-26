# Can a classical flux predict the transmission?

Here $`R_N`$ denotes the [closed exterior probability divided by the classical probability](tables/comparison.csv), averaged over steps 16385 through 32768. This choice makes sense for testing an occupation law. The repeated-detection experiment has a different dynamics. Write $`f(t)=t/(1+t)`$. In [Stöber, Bäcker and Ketzmerick](https://arxiv.org/abs/2308.01162) the classical normalizer in their Eq. (9) uses chaotic volume and the barrier has an identified geometric construction. In this problem I use the actual evolution of the matched classical ensemble. The following tests ask about $`R_N=f(N^2\Phi_{\rm eff})`$ for **this** definition. No assumption is made that the packet starts in a single ergodic component.

## 1. A test without finding a barrier

For a length $`\lambda`$, the locally constant flux-density approximation gives $`\Phi_{\rm eff}=v\lambda`$, with $`v\ge0`$ independent of $`N`$ at fixed $`k`$. A more permissive version allows any nonnegative flux density along $`p_2`$ and takes the flux within a nested strip centered at zero. Then at least $`\Phi_{\rm eff}`$ must be nondecreasing in $`\lambda`$. An $`N`$-dependent barrier without any constraints would leave the law underdetermined. For any single observation in $`(0,1)`$ one could just take

```math
\Phi_{\rm req}(R,N)=\frac{R}{N^2(1-R)}.
```

I use this inverse only to derive necessary conditions, never to generate independent flux predictions.

For explicit numbers take $`k=.29`$, the centered grid and $`N=98,198`$. This is a contrast selected from the computed series. All intervals used for that selection are simultaneous. Let the ratios range freely over their respective sampling intervals. Even the smallest required flux for 98 and the largest for 198 satisfy

```math
\Phi_{98}\ge 1.62196\cdot10^{-4},\qquad
 \Phi_{198}\le 5.16852\cdot10^{-6},\qquad
 \Phi_{98}/\Phi_{198}>31.38.
```

The main decay-length ratio is only $`2.229`$ (rounded). Even choosing either length anywhere between its shortest and longest of the three fitted values gives $`\lambda_{98}/\lambda_{198}<2.829`$. This gives two tests.

* A constant flux density is incompatible with the observations. Even the **average** density in the difference of the two nested strips would have to exceed that in the inner strip by a factor greater than $`16.6`$, or $`24.7`$ for the main lengths. Indeed if $`\lambda_{98}\le\lambda_{198}`$ no such nested model can work. Otherwise the factor is $`(\Phi_{98}/\Phi_{198}-1)/(\lambda_{98}/\lambda_{198}-1)`$.
* If $`d\log\Phi_{\rm eff}/d\log\lambda\le\beta`$ between the two lengths in a differentiable increasing model, it requires $`\beta>3.31`$, or $`>4.29`$ for the main lengths.

These arguments alone allow a very nonuniform density or a different coordinate.

### Quantifying deviations

For row $`i`$ let $`[l_i,u_i]`$ be the interval for $`R_i`$. To fit within absolute error $`\epsilon`$, the prediction must lie between $`p_i=\max(0,l_i-\epsilon)`$ and $`q_i=\min(1,u_i+\epsilon)`$. Require $`p_i\le1`$. In the model $`f(a_i v_i)`$ take $`a_i=N_i^2\lambda_i`$ for common $`v_i=v`$, and $`a_i=N_i^2`$ for either common integrated flux or arbitrary nondecreasing $`v_i=v(\lambda_i)`$. A pair for which $`v_i\le v_j`$ then requires

```math
p_i a_j(1-q_j)\ \le\ q_j a_i(1-p_i).
```

This follows by inversion, allowing the limiting value $`v=\infty`$. Conversely, if these inequalities hold for all required pairs, the running maximum of the lower bounds on $`v_i`$ fits all upper bounds. Include both orders for ties and all orders for a common parameter. Hence bisection yields the infimum sup error, allowing interval values to vary independently. Allowing ratios above one as observations can itself force an error. The code also runs the calculation without statistical intervals.

For the two grids above, even allowing sampling uncertainty, the larger absolute error of any constant-density prediction is at least **0.2915**. The bound remains **0.2637** if the allowed length ranges are used independently. To see why testing the most extreme ratio suffices, use the constraint $`i=98,j=198`$. Increasing $`a_i/a_j`$ weakens it. The [model table](tables/models.csv) reports all-grid results and lower size cuts. Treat the length based on inverse participation separately, since its conversion to exponential scale depends on profile shape.

## 2. A direct flux computation from this map

An exit set does not specify a cantorus. Here is one way to obtain well-defined candidate partial barriers from the slow escape itself. Write $`E`$ for the exit, $`F`$ for one classical step, and define

```math
B_m=\{z:F^i z\notin E\text{ for }-m\le i\le m\},\qquad
 \Phi_m(\lambda)=\mu\{z\in B_m:Fz\notin B_m,\ 2|p_2(z)|<\lambda\}.
```

Use normalized Liouville volume. Thus $`B_0=E^c`$, and $`B_m`$ for larger $`m`$ discards increasingly many rapid recrossings. Each finite cut is a geometrical set bounded by pieces of preimages and images of the detector faces. These are candidate dividing sets, possibly disconnected. They need not be minimal-flux surfaces. The flux is an **absolute one-way volume per iterate**, without division by the volume of the surviving set. Total influx and outflux agree by invariance, but they need not agree within a strip.

For $`m=0`$ and $`0\le\lambda\le1`$ one gets

```math
\Phi_0(\lambda)=\lambda/8+\lambda^2/16.
```

At fixed $`p_2`$, unconditional post-step exit has probability $`1/4`$. Joint pre- and post-step exit has probability $`(1/4)(1/2-|p_2|)`$ since the $`x`$ overlap averages to $`1/4`$ over $`p_1`$, and the $`y`$ overlap is that of a half-circle and its translate. Subtract and integrate. As a normalization check, $`\Phi_0(1)=3/16`$ also equals $`h^2\operatorname{Tr}(P_EU Q_E U^\dagger)`$ on the chosen grids. All $`U`$ entries have modulus $`1/N`$ and the ranks are $`N^2/4,3N^2/4`$. This full one-step identity does not imply an occupation scaling law.

For general $`m`$, the event $`z\in B_m,Fz\notin B_m`$ requires $`w=F^{m+1}z\in E`$, with all $`2m+1`$ preceding steps outside $`E`$. Conversely this first-return condition suffices. Thus, writing $`\tau^-`$ for the first positive return time under the inverse map,

```math
\Phi_m(\lambda)=\tfrac14\,\Pr_{w\sim {\rm Unif}(E)}
 \{ \tau^-(w)>2m+1,\ 2|p_2(F^{-(m+1)}w)|<\lambda\}.
```

This identity gives a sampling algorithm with early termination at the first return. It also proves that $`\Phi_m(1)`$ is nonincreasing in $`m`$. We never use monotonicity in $`m`$ of a **restricted** flux.

[flux.cpp](flux.cpp) samples 400 million starts for each $`k`$. It records 4096 histogram cells for $`2|p_2|`$ at each of 13 depths through $`m=8192`$. For a strip ending within a bin, the displayed central estimate interpolates, but probability bounds use the neighboring cumulative counts rounded **outwards**. The $`m=0`$ predictions use the analytic answer after checking it against the sampled intervals. The resulting [flux table](tables/flux.csv) can be compared directly with the observed ratios. There is no free flux scale.

## 3. Every common depth fails a joint check

At $`k=.29`$ I additionally sampled every $`m=0,\ldots,128`$ in a new stream of 400 million starts. The two grids of Section 1 can choose lengths **independently anywhere in** $`[.01,.10]`$. Even this broad range covers all six exponential fits. For each common depth I used an upper flux bound for 98 based on strip width .101 and a lower bound for 198 based on .009. The extra bin in each direction adds slack. Denote the resulting upper and lower predictions by $`U_{98}`$ and $`L_{198}`$. The larger error is at least

```math
\max(0,l_{98}-U_{98},L_{198}-u_{198}).
```

The smallest such lower bound is $`0.046416\ldots`$ at $`m=14`$. For instance at this depth $`L_{198}\simeq.214903`$ exceeds $`u_{198}\simeq.168487`$. The [full table](tables/all_depths.csv) includes a second lower bound, valid at every subsequent depth. Use the upper bound on the **unrestricted** flux at depth $`m`$ for the 98 prediction and the above first-return inclusion. At $`m=128`$ this gives error at least $`0.4695`$ for all $`m>128`$. Thus no common integer $`m`$ escapes this check.

The sampling statements here use the joint classical and flux coverage described in the [main answer](proof.md). For the important all-depth exclusion, the longest inverse segment needed is just 257 steps, including for the tail inference. The intervals do not account for numerical orbit error. These conclusions concern the specified family and the measured length prescriptions. They neither identify a cantorus nor rule out a different geometry, an energy- or state-dependent channel, or a different weighting of the turnstile.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
