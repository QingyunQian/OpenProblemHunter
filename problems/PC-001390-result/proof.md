# Delayed innovations and a convergent slew-limited bound on extracted work

Tight finite-duration expected work for delayed diffusive feedback with amplitude and slope constraints.

The information term is the entropy Hessian at the predictor applied to the old innovation propagated through the actual delay line. A Bellman recursion gives attainable lower values and an explicit upper allowance vanishing linearly in mesh size.

## The released state

Put $`k_B=1`$ and write the ordinary conditional filter as

```math
d\rho_t=L_{u_t}(\rho_t)dt+G(\rho_t)dW_t,\quad L_u=-i[H(u),\cdot]+B_u+D,
```

with bath $`B`$, unconditional detector disturbance $`D`$ and normalized detector noise $`G`$ including efficiency. Sum the quadratic terms for multiple independent innovations. Filtering and subtracting the observation drift recovers innovations. Conversely they reconstruct observations recursively on intervals at most the delay long because controls there use only previous observations.

Set $`s=(t-\delta)_+`$ and let $`\Phi_{s,t}`$ propagate the unconditional equation along the realized controls. Those controls up to $`t`$ are known at $`s`$. The conditional mean given the usable record is thus $`\sigma_t=\Phi_{s,t}\rho_s`$. In the delayed filtration

```math
d\sigma_t=L_{u_t}\sigma_t\,dt+J_t\,dW_s,\qquad J_t=\mathbf1_{t>\delta}\Phi_{s,t}G(\rho_s).
```

The moving left endpoint contributes $`-\Phi_{s,t}L_{u_s}\rho_s\,ds`$ canceling the filter drift. The propagator has finite variation in its endpoints. Since slew-bounded controls have predictable derivatives up to null sets by left differences, expected work is unchanged on replacing the conditional plant by this predictor.

## Thermodynamic balance

For instantaneous Gibbs $`\pi_u`$ define

```math
P_B=-\operatorname{tr}(B_u\sigma)(\log\sigma-\log\pi_u),\quad I=\tfrac12\operatorname{tr}J D\log_\sigma[J],\quad C_D=\operatorname{tr}(D\sigma)(H(u)+T\log\sigma).
```

Traces enclose the whole product. The log derivative is the integral of $`(\sigma+r)^{-1}J(\sigma+r)^{-1}`$ over positive $`r`$. Relative entropy contraction gives $`P_B\ge0`$ if $`B_u\pi_u=0`$. Without that condition keep the same signed flux. Bath heat is $`\operatorname{tr} H B_u\sigma`$. Detector energy enters separately through $`C_D`$.

Itô's formula for $`\operatorname{tr}(\sigma H+T\sigma\log\sigma)`$ and the thermal start yield

```math
EW=E\left[-T D_{\rm rel}(\sigma_\tau\Vert\pi_0)+\int_0^\tau(T I+C_D-T P_B)dt\right].
```

Here $`I`$ is entropy reduction per unit time from arriving information relative to prediction alone. The commutator contributes zero. One can first stop at a positive eigenvalue cutoff. In the usual diffusive SME the unnormalized filter dominates the no-unobserved-jump term $`K\rho_0K^\dagger`$ (variation of constants leaves positive recycling terms). The linear stochastic propagator $`K`$, its inverse and the normalization have finite moments of every order on finite horizons by bounded coefficients and bounded observation drift. The unconditional delay segment likewise has an invertible no-jump propagator with bounded inverse. Thus inverse minimum eigenvalues have sufficient integrability to remove the cutoff.

## Sharp bound

Write $`U,V`$ for amplitude and slope limits. Use mesh $`h=\tau/N`$. At $`t_j`$ decide the next knot $`y`$ with

```math
|y|\le\min(U,V(\tau-t_{j+1})),\qquad |y-u_j|\le Vh.
```

Start at zero and interpolate. The state at a knot stores $`\rho_s`$ and the known control segments on $`[s,t_j]`$. Append the selected segment, advance the filter to $`(t_{j+1}-\delta)_+`$ using fresh innovations and the queue, then discard expired controls. This defines a transition kernel. Backwards maximize the conditional expectation of the integrated thermodynamic terms and the next value, with terminal value the negative relative entropy term. Equivalently telescope the free energy and use terminal zero with stage reward

```math
-\frac{y-u_j}{h}\int_{t_j}^{t_{j+1}}\operatorname{tr}(X\Phi_{s,t}\rho_s)dt.
```

Both give the same initial value $`V_h`$. The second has continuous bounded rewards and Feller transitions by filter stability. Interval actions are compact and vary continuously on reachable states, so measurable maximizing actions exist. The kernel uses all relevant history, proving optimality even over history-dependent grid policies.

Use Hilbert-Schmidt norm. Let $`L`$ bound drift Lipschitz dependence in the sum of state and control norms, $`K`$ the noise Lipschitz constant and $`M=\sup\|L_u\rho\|_2`$. Put $`A=2L+1+K^2`$, $`C=L\sqrt{\tau e^{A\tau}}`$. Then

```math
V_h\le\sup_u EW\le V_h+2Vh\,\tau\|X\|_2[M+UL(1+C)].
```

Approximate an arbitrary policy on its innovation space by knot $`j+1`$ equal to its value at $`t_j`$ clipped to the terminal cone. The interval endpoints move by at most $`Vh`$, so neighboring knots respect slew, and uniform error is bounded by $`e=2Vh`$. This is causal by simulating the original policy on the available innovations. Itô's inequality gives $`dE\|\Delta\rho\|_2^2/dt\le A E\|\Delta\rho\|_2^2+L^2e^2`$, hence RMS error at most $`Ce`$. Integration by parts with endpoints zero writes work in expectation as $`E\int u\,\operatorname{tr}(X L_u\rho)dt`$. Substitution proves the allowance.

Thus the exact bound is $`\lim_{h\downarrow0}V_h`$. A sufficient attainment condition is convergence in expected uniform norm of a subsequence of optimal grid controls on the same innovations. An almost surely uniformly convergent further subsequence gives an adapted Lipschitz limit, and boundedness and the same stability estimate give attainment. Even without it the grid policies approach the bound.

## Context and sources

Feedback thermodynamics in 2611.08564 and the context in 2504.20145 motivate the question. The addition here is to price only the innovation on release and close the optimization gap with a causal control approximation.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1390) · [arXiv 2611.08564](https://arxiv.org/abs/2611.08564) · [arXiv 2504.20145](https://arxiv.org/abs/2504.20145)
