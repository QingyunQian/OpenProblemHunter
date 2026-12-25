# [PC-1390 · Delayed work balance, an attained qubit optimum and a sharp dual from the released signal](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1390)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Partial result. For general bounded Lipschitz diffusive dynamics I give an exact balance per policy and a certified approximation to the optimum. For a specified diagonal monitored qubit I prove attainment and give a sharp dual in terms of the delayed signal and detector energy exchange.

In the qubit model thermal dephasing and a fixed noisy measurement instrument keep the conditional state diagonal. The usable predictor is independent of the drive. The detector exchanges energy at rate $`-rum`$, where $`m`$ is the delayed prediction of $`Z`$. A convex dual gives tight upper certificates using only the signal law, detector rate, delay and the two control limits. An optimum exists by weak compactness. A one-release policy gives a strictly positive lower bound for positive flip and information rates. I give a separate upper bound in terms of the released entropy information.

The grid limit alone does not give an independent thermodynamic bound. I withdraw the general full-solution claim. The qubit result includes an unobserved flip component of the detector disturbance. A tight policy-independent thermodynamic formula and a general attainment theorem for control-dependent information remain open.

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

## A convergent approximation to the general control problem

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

This proves convergence of the grid values to the supremum. It does not establish compactness of the general feedback class or supply a sharp, independently evaluable information bound for that class.

## Context and sources

Feedback thermodynamics in 2611.08564 and the context in 2504.20145 motivate the question. The addition here is to price only the innovation on release and close the optimization gap with a causal control approximation.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1390) · [arXiv 2611.08564](https://arxiv.org/abs/2611.08564) · [arXiv 2504.20145](https://arxiv.org/abs/2504.20145)

## Additional analysis for the revision

### A data condition that permits attainment

Consider a qubit with $`H_0=0`$, $`X=Z`$ the Pauli matrix, and thermal dephasing $`B_u(\rho)=b(Z\rho Z-\rho)`$ at positive temperature. This bath preserves every instantaneous Gibbs state, but is not primitive. Let the detector monitor $`Z`$ with dephasing strength $`k`$ and efficiency $`\eta`$. Its specified unconditional disturbance also has an unobserved symmetric bit flip of rate $`r/2`$,

```math
D\rho=k(Z\rho Z-\rho)+(r/2)(\sigma_x\rho\sigma_x-\rho),\qquad
G(\rho)=\sqrt{\eta k}\,(Z\rho+\rho Z-2\,\mathrm{tr}(Z\rho)\rho).
```

The added disturbance is charged to the detector. There is one scalar diffusive output. With the thermal initial state $`I/2`$ all trajectories stay diagonal. Put $`a=2\sqrt{\eta k}`$. The conditional polarization $`z`$ satisfies

```math
dz=-rz\,dt+a(1-z^2)dW,\quad z_0=0.
```

Neither the innovation law nor the observation filtration depends on the control. In the released filtration $`\mathcal F^d_t`$ the predictor $`m_t=\mathbb E_t^d z_t`$ is zero until $`\delta`$, then equals $`e^{-r\delta}z_{t-\delta}`$. Its released noise is $`j_t=e^{-r\delta}a(1-z_{t-\delta}^2)`$ after the delay and zero earlier.

Bath heat vanishes. The information and detector terms in the balance are

```math
I_t=\frac{j_t^2}{2(1-m_t^2)},\qquad C_D=-r m_t(u_t+T\operatorname{atanh}m_t).
```

For $`r,\delta>0`$ there is a uniform gap from $`|m_t|=1`$. Applying Itô to the binary relative entropy to $`I/2`$ shows that its expected derivative is $`\mathbb E[I_t-rm_t\operatorname{atanh}m_t]`$. The terminal relative entropy cancels this integral in the general balance. Hence

```math
\mathbb E W=-r\,\mathbb E\int_0^\tau m_t u_t\,dt.
```

This is the detector energy contribution, with no bath contribution. It also follows by integrating $`-m\,du`$ by parts. For $`r=0`$ that last argument gives zero expected work.

### A sharp, policy-independent dual

Write $`v=\dot u`$ and use the progressive real $`L^2(dt\,d\mathbb P)`$ space of the released filtration. Let $`(Kv)_t=\int_0^t v_sds`$ and $`Lv=(Kv)_\tau`$. These are bounded linear maps. Define

```math
b_t^*=-r\,\mathbb E_t^d\int_t^\tau m_sds=-(1-e^{-r(\tau-t)})m_t.
```

Then expected work is $`\langle b^*,v\rangle`$. The constraints are $`|v|\le V`$, $`|Kv|\le U`$, $`Lv=0`$. They define a nonempty bounded closed convex set, weakly compact in this Hilbert space. The objective is weakly continuous, so an adapted optimum exists. The primitive is pathwise Lipschitz and the almost-everywhere amplitude bound extends to all times by continuity. This uses the same observation law for every candidate. For a general drive-dependent filter that is exactly the step that may fail.

For any progressive square-integrable $`\lambda`$ and any $`\mathcal F^d_\tau`$-measurable square-integrable $`\xi`$, define

```math
\mathcal B(\lambda,\xi)=
V\mathbb E\int_0^\tau\left|b_t^*-\mathbb E_t^d\left(\xi+\int_t^\tau\lambda_sds\right)\right|dt
+U\mathbb E\int_0^\tau|\lambda_t|dt.
```

Then every $`\mathcal B`$ bounds the expected work, and **the infimum over these two prices equals the attained maximum**. No optimal controlled path enters a certificate.

To see this, introduce an independent variable $`w`$ with $`|w|\le U`$. On the product of the two weakly compact boxes for $`v,w`$ consider

```math
\langle b^*,v\rangle-\langle\lambda,Kv-w\rangle-\mathbb E[\xi Lv].
```

Maximizing separately gives the stated expression by conditional Fubini and pointwise signs. For equality take any real number $`c`$ strictly above the constrained optimum. At every box point some prices make this affine expression less than $`c`$, since a nonzero constraint residual can be penalized without bound. By weak compactness finitely many price pairs suffice to cover the box by these strict inequalities. The vector of the finitely many payoffs ranges over a compact convex subset of Euclidean space disjoint from the closed orthant $`[c,\infty)^m`$. Strict separation gives a nonnegative normal that can be normalized to sum one. Taking that convex combination of prices gives one certificate strictly below $`c`$. Let $`c`$ decrease to the optimum. Dual attainment is not needed.

### An explicit entropy budget and a nonzero attainable policy

With $`M_t=\min(U,Vt,V(\tau-t))`$, the variance equation for $`m`$ and Cauchy–Schwarz give

```math
\mathbb E W\le r\int_0^\tau M_t
\sqrt{2\int_0^t e^{-2r(t-s)}\mathbb E I_s\,ds}\,dt.
```

This simpler estimate need not be tight. For a numerical upper bound replace $`2I_s`$ under the integral by $`a^2 e^{-2r\delta}`$ after the delay **when bounding the original variance source** $`j_s^2`$ directly. There is no need to bound the larger entropy term by this constant.

Choose $`\delta<t_0<\tau`$. Stay at zero until $`t_0`$, then apply

```math
u_t=-\operatorname{sgn}(m_{t_0})\,\min(U,V(t-t_0),V(\tau-t)).
```

Conditional regression gives expected work $`r\mathbb E|m_{t_0}|`$ times the integral of this nonnegative tent height weighted by $`e^{-r(t-t_0)}`$ from $`t_0`$ to $`\tau`$. This is optimal among policies fixed at that single release after waiting at zero, by the pointwise amplitude envelope. For $`a,r,U,V>0`$ it is strictly positive. Indeed $`y=\mathbb E z^2`$ obeys $`y'\ge a^2-2(r+a^2)y`$, so

```math
\mathbb E|m_{t_0}|\ge e^{-r\delta}\frac{a^2}{2(r+a^2)}(1-e^{-2(r+a^2)(t_0-\delta)}).
```

The check uses exact integrals for the tent and compares with direct quadrature, also evaluating a conservative upper certificate. It does not claim that the single-release policy is optimal with continuous updates.

## References

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1390) · [Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1390) · [arXiv 2611.08564](https://arxiv.org/abs/2611.08564) · [arXiv 2504.20145](https://arxiv.org/abs/2504.20145)
