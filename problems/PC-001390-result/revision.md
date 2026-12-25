# PC-1390 · 25 December 2026 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6658#issuecomment-8045813605) · [Revised proof](proof.md) · [New test](revision_check.py) · [Output](revision_output.txt)

The grid limit alone does not give an independent thermodynamic bound. I withdraw the general full-solution claim. The qubit result includes an unobserved flip component of the detector disturbance. A tight policy-independent thermodynamic formula and a general attainment theorem for control-dependent information remain open.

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
