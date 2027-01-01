# PC-9552 · A passive contour test and converging time brackets for recovery of localized SQG errors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Conditions for delayed recovery of localized errors in SQG turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-009552/)

**Full solution**

Given the unperturbed history, a passive packet and its misalignment give sufficient inequalities for a multi-Lyapunov delay. Signed, passively propagated leakage gives an early-return test. I derive a convergent hierarchy with a uniform error bound that determines the first recovery, including grazing contacts, without fitting an error growth rate.

Conditional prediction from a measured or specified smooth background on the interval of interest. No universal threshold from the instantaneous vortex amplitude and no new DNS statistics. The nonlocal velocity tail must be included or bounded.

## Quantities to extract from the unperturbed flow

Normalize the prescribed error $w_0$ to unit rms and assume strict initial energy decay. Work on the zero-mean space. Set $R=\nabla^\perp(-\Delta)^{-1/2}$, an isometry into vector fields. Define the **passive** propagator $U(t,s)$ for transport by the measured $u$ with both dissipations but no active source. Put
$$
 B_s w=-(Rw)\cdot\nabla\theta_s,\quad G_s=\|\nabla\theta_s\|_\infty,\quad
 v_0(t)=U(t,0)w_0,\qquad m(t)=\|v_0(t)\|_2 .
$$
The source is mean zero by incompressibility. Use rms norms throughout. The following tests use no future *perturbed* fields.

Follow a disk $D_s$ about the packet centre transported by the background trajectory, allowing its shape to deform. Define $f_s=\|1_{D_s}Rv_0\|_2^2/m^2$, core maximum gradient $g_s$, and
$$
 a_s^2=\frac{\langle1_{D_s}|Rv_0|^2|\nabla\theta_s|^2\cos^2\alpha\rangle}
 {g_s^2 f_s m^2},
$$
where $\alpha$ is the angle of the induced passive velocity to the gradient. Use zero for vanishing numerator and denominator. Then
$$
 L_s=\|B_s v_0(s)\|_2\le m(s)\sqrt{g_s^2 f_s a_s^2+G_s^2(1-f_s)}.
$$
This distinguishes strength from tangency. The tail term matters even for a sharply localized scalar. Lifetime enters as the duration for which $f_s$ stays large and $g_s a_s$ small. Track strain through the passive transport, not through a fitted exponent. In Lagrangian coordinates of flow map $X_s$, the exact passive loss is
$$
 -\partial_s\log m=
 \frac{\nu\|(DX_s)^{-T}\nabla(v_0\circ X_s)\|_2^2+
 \mu\|(-\Delta)^{-1/2}v_0\|_2^2}{m^2}.
$$
Here $\dot{DX}=(\nabla u)(X_s,s)DX$. Pure rigid rotation leaves singular values one. Persistent strain can increase the loss and also spoil tangency. Core escape need not have the same effect on these two terms.

### Quantitative decisions

Let $d_*=\min_{k\ne0}(\nu |k|^2+\mu/|k|^2)>0$. The passive norm is bounded by $\exp[-d_*(t-s)]$ by the energy identity. For the actual linear error $w$, variation of constants for $w-v_0$ gives
$$
 \|w(t)-v_0(t)\|_2\le H(t)=
 \int_0^t L_s\exp\left[\int_s^t(G_r-d_*)dr\right]ds .
$$
Thus $m(t)+H(t)<1$ for every $0<t\le 3/\lambda$ certifies a delay beyond three Lyapunov times. For a useful lifetime threshold assume $m\le e^{-dt}, L\le l m,G-d_*\le M$ up to time $T_v$, with $d>0,M\ge0$. A sufficient test is
$$
 l<(M+d)\frac{e^{d T_v}-1}{e^{(M+d)T_v}-1}.
$$
Indeed integration gives $H\le l(e^{Mt}-e^{-dt})/(M+d)$ and the ratio on the right decreases with duration. This bound is conservative in strong cores.

For rapid return include **signed** leakage
$$
 v_{j+1}(t)=\int_0^t U(t,s) B_s v_j(s)\,ds,\qquad F_n=\sum_{j=0}^n v_j .
$$
Already $n=1$ tests constructive reinforcement through $2\operatorname{Re}\langle v_0,v_1\rangle$. Set $A_t=\int_0^t G_s ds$ and
$$
 e_n(t)=e^{-d_* t}\sum_{j>n} A_t^j/j! .
$$
The simplex integral of the product of $G_s$ gives $\|v_j\|\le e^{-d_*t}A_t^j/j!$ inductively. The series is the unique mild solution by the integral equation and Grönwall. Therefore $\|F_n(t)\|-e_n(t)\ge1$ anywhere before $0.2/\lambda$ certifies an early recovery by continuity. Replacing $m+H$ by $\|F_n\|+e_n$ sharpens the delay test as needed, with uniform convergence on every finite interval. One can restart on shorter intervals propagating a norm uncertainty by $\exp\int(G-d_*)$.

Even an isolated tangent return is characterized. Exclude an initial interval of strict decay ending at $t_b$ before recovery. On $[t_b,T]$ take the first point with $\|F_n\|+e_n\ge1$, infinity if absent. These lower estimates converge to the first return if present: they never miss it and on any earlier compact subinterval the true maximum is strictly below one. If absent they eventually give infinity. A strict crossing also yields converging upper estimates by the lower norm test. Temporal maxima here are continuous-time tests, so sampled data require interpolation error control.

This supplies thresholds for a specified flow history, including the eventual breakdown of a coherent vortex. An exactly tangent passive velocity gives no active growth while tangency lasts. Large central buoyancy alone bounds neither $L$ nor its propagated sign. This explains why a disrupted initially strong vortex can behave differently from a persistent one, as in Fig. 3 of the source.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009552/)

- [Localized perturbations and return-time data](https://arxiv.org/abs/2605.08244)
