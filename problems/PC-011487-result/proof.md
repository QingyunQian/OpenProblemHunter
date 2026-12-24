# Milestone speed limits from a microscopic return kernel and a memory preparation test

Bounded last-label statistics for jump processes and Langevin dynamics. Gives conditions for a raw-change bound, a driven comparison bound and a zero-entropy obstruction for uncontrolled memory.

For an equilibrium-preserving evolution, prepare the last milestone conditionally as in equilibrium at the initial microscopic point. With $`\rho`$ the equilibrium maximal correlation between microscopic endpoints and $`A`$ the oscillation of the conditional expected label change, the squared mean change is bounded by $`A^2\Sigma/(1-\rho^2)`$. A forward and physical reverse kernel gives a driven version. The factor needs no gradient of the label and includes odd variables.

## Setup and an obstruction

On $`[0,T]`$ let $`X`$ be Markov, $`M`$ the last region hit, and $`Z=f(M_T)-f(M_0)`$ for bounded $`f`$. Use disjoint regions with unambiguous entrance, e.g. closed separated sets with continuous paths, or disjoint subsets on a finite jump chain. Assume a well-defined initial label with conditional law $`h(dm|x)`$ and no dependence of future microscopic dynamics on the label given $`x`$. Write $`a(x)=E[Z|X_0=x]`$, averaging this preparation and the future. It is computable by hitting probabilities or trajectory sampling. All bounds also apply to any bounded functional $`Z`$ of the time-stamped record with the indicated centering. An indicator $`f`$ gives a change of observed probability.

A symmetric unit-rate path $`A-B-C`$ with endpoints as milestones starts microscopically uniform. Label every start in $`B`$ by $`A`$, consistent with arrival from that side. Total microscopic entropy production is zero. Compared with the stationary preparation, the excess probability of label $`A`$ is initially $`1/6`$ and at time $`T`$ is $`e^{-2T}/6`$ by coupling until exit. Thus a nonzero raw change can cost zero entropy. Such a preparation can also be obtained by mixing past histories conditioned on the initial site and last visit. Any bound needs to address this memory.

## A general driven construction

Set Boltzmann's constant to one. Let $`P`$ be the microscopic forward transition kernel over the interval and $`R`$ the physical backward-protocol kernel, expressed in forward coordinates by reversing odd variables on both ends. Initialize the backward experiment with the parity image of the actual final law $`pP`$, where $`p`$ is the initial law. Under local detailed balance the total entropy $`\Sigma`$ is the relative entropy of forward and time-reversed backward microscopic path measures. This follows by summing log forward to reverse transition ratios (medium entropy) and adding the log endpoint density ratio (system entropy). For diffusions use the corresponding path likelihood identity, with even protocols reversed in time and odd fields sign reversed. It suffices that this relative entropy is at most $`\Sigma`$.

Choose invariant $`q`$ for $`K=PR`$ and suppose the Dobrushin coefficient $`\delta=\sup_{x,x'}\|K(x,\cdot)-K(x',\cdot)\|_{\rm TV}<1`$ with TV the supremum over events. This holds for strictly positive finite kernels. Data processing to the initial point and Pinsker give

```math
\|p-pK\|_{\rm TV}\le\sqrt{\Sigma/2}.
```

The triangle inequality and contraction give $`(1-\delta)\|p-q\|_{\rm TV}\le\sqrt{\Sigma/2}`$. Consequently

```math
|E_p Z-E_{q,h}Z|^2\le \frac{(\operatorname{osc}a)^2}{2(1-\delta)^2}\Sigma.
```

One may use any $`l`$ with $`\delta(K^l)<1`$ replacing the factor $`1/(1-\delta)`$ by $`l/(1-\delta(K^l))`$ by telescoping. The baseline uses the same forward dynamics and memory rule. When this calibrated record change vanishes the raw bound follows. For example label-exchange symmetry of the protocol, $`q`$ and preparation gives zero for an antisymmetric change. Both terms on the left can be obtained from milestone records alone. The crude choice $`\operatorname{osc}a\le 2\operatorname{osc}f`$ removes any need to estimate conditional label changes.

## A stronger equilibrium-reference bound including unbounded phase space

Suppose an equilibrium start $`q`$ produces a forward path law $`Q`$ whose physical reversed experiment, started from $`qP`$ with the parity convention above, reverses back to $`Q`$. This includes reversible jump and overdamped relaxation and conservative equilibrium Kramers dynamics. The actual initial law can be far from equilibrium. Assume $`p\ll q`$. With $`u=\sqrt{dp/dq}`$ and $`v=\sqrt{d(pP)/d(qP)}`$, the two actual path densities relative to $`Q`$ are $`u(X_0)^2`$ and $`v(X_T)^2`$. Relative entropy dominates squared Hellinger distance in the convention without a half, by $`-\log t\ge1-t`$ applied to the square-root ratio. Therefore

```math
\Sigma\ge E_Q[(u(X_0)-v(X_T))^2]\ge E_Q[\operatorname{Var}(u(X_0)|X_T)]\ge(1-\rho^2)\operatorname{Var}_q u.
```

Here $`\rho`$ is the norm on centered $`L^2`$ of conditional expectation from the first to the last microscopic state. The last step is total variance. Cauchy-Schwarz on $`(u-1)(u+1)`$ gives $`\|p-q\|_{\rm TV}^2\le1-(E_q u)^2=\operatorname{Var}_q u`$. Hence for $`\rho<1`$,

```math
|E_p Z-E_{q,h} Z|^2\le(\operatorname{osc}a)^2\Sigma/(1-\rho^2).
```

A natural zero-baseline preparation takes $`h`$ to be the stationary conditional last-hit law, obtained by sampling the equilibrium past given $`X_0`$. Require equilibrium visits to the union almost surely in the past. Reweighting stationary histories only by the present microscopic point preserves this preparation. It generally has to be checked again for a shifted observation interval.

For a time-homogeneous reversible generator with spectral gap $`\gamma`$ one has $`\rho\le e^{-\gamma T}`$ by spectral calculus. The numerator can exploit milestones through $`|a(x)|\le\operatorname{osc}f\,P(\text{update}|x)`$. For underdamped dynamics the past sampler reverses velocities, and the endpoint norm is a singular value, even when the equilibrium process is reversible after parity. For example in equilibrium units take

```math
dX=Vdt,\qquad dV=(-X-2V)dt+2dB.
```

The invariant covariance is identity by the Lyapunov equation. The endpoint regression matrix is $`G=e^{-T}\begin{pmatrix}1+T&T\\-T&1-T\end{pmatrix}`$. Orthogonal rotations diagonalize it by singular values. For the resulting independent Gaussian pairs, the conditional generating function of Hermite polynomials multiplies degree $`k`$ by the correlation to power $`k`$ (condition $`\exp(tx-t^2/2)`$). Products give a complete basis. Hence

```math
\rho=\|G\|_2=e^{-T}(\sqrt{1+T^2}+T)<1.
```

Here $`1-\rho^2\sim T^3/3`$, unlike the linear small-time gap in reversible overdamped relaxation. This example allows two position milestones separated by a gap and any velocity-dependent equilibrium past consistent with the stationary law. At no point is the backwards sequence of recorded labels identified with milestones of the reversed microscopic path.

## Context and sources

The question of kinetic hysteresis in 2412.02675 and transport bounds in 2403.00048 motivate the construction. See also 2512.07772 on coarse trajectories. The ingredient used here is the contraction of a microscopic round trip together with a precise preparation and centering condition. I found no earlier submission on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11487) · [arXiv 2412.02675](https://arxiv.org/abs/2412.02675) · [arXiv 2403.00048](https://arxiv.org/abs/2403.00048) · [arXiv 2512.07772](https://arxiv.org/abs/2512.07772)
