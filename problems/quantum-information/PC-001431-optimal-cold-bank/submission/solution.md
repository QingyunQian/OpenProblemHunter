# PC-1431 · Optimal passive cooling with a damped fermionic helper bank

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optimal coherent feedback protocols in the good-control regime with a damped auxiliary](https://openrsi.foundation/openrsi-physics/commons/p/PC-001431/)

**Partial result**

Among excitation-preserving quadratic controls, the ground-state optimum for a thermal qubit and an arbitrary finite fermionic helper bank depends on the helper damping matrix only through its smallest eigenvalue. Resonant exchange with a least-damped mode attains it. For multiple modes the helper jumps contain collective parity strings. Independently damped qubit banks and oscillators are outside this theorem.

Passive quadratic controls with a many-body coupling norm bound, common cold occupation and unmonitored baths. The damping eigenbasis is accessible. No restriction to at most one excitation.

## Hardware

The target is the ground state of a qubit initially thermal with excited probability $0<p\le1/2$. Its down and up rates are $\gamma(1-p),\gamma p$, $0<\gamma\le g/10$. The helper has $m$ modes, initially independent with occupation $q<p$ (zero allowed). In its loss eigenbasis the rates are $\kappa_j(1-q),\kappa_j q$. Use Jordan–Wigner annihilators $c_0=s_-\otimes I$, $c_j=Z\otimes b_j$ with $Z=1-2n_0$ and $b_j$ canonical helper annihilators. To specify **local** damping on the helper take jump operators $I\otimes P_A b_j$ and their adjoints, with $P_A$ helper parity. These are exactly $P c_j$ and their adjoints for total parity $P$. Thus on even bilinears the dissipators agree with ordinary fermion loss and gain.

In units with $\hbar=1$ allow $c^\dagger h(t)c$ with arbitrary bounded piecewise continuous plant detuning and Hermitian helper block including resonant zero, and cross row $v^\dagger(t)$ with $\|v\|\le g$. This is an operator norm bound on the **full interaction** since a helper basis rotation gives one exchange of strength $\|v\|$ with all spectators inert.

## Optimum

Write $\kappa=\min_j\kappa_j$. Solve
$$
 x'=-\gamma x/2-g y,\qquad y'=g x-\kappa y/2,\qquad (x,y)(0)=(1,0).
$$
Stop at $t_*=\min(T,t_0)$, first positive zero of $x$ or deadline. Set $b=(\kappa-\gamma)/4$. For $b<g$ use $t_0=\arccos(-b/g)/\sqrt{g^2-b^2}$ and otherwise infinity. Indeed $x=e^{-(\kappa+\gamma)t/4}(\cos wt+(b/w)\sin wt)$ with $w^2=g^2-b^2$, continued through zero. The largest overlap is
$$
 1-q-(p-q)\left[x(t_*)^2+\gamma\int_0^{t_*}x^2(s)\,ds\right].
$$
A constant resonant exchange of strength $g$ with a least-loss mode achieves it.

## Comparison including bath injection

With $C_{ij}=\langle c_j^\dagger c_i\rangle$ and $\Gamma=\mathrm{diag}(\gamma,\kappa_1,\ldots)$, the anticommutation relations give
$$
 (C-qI)'=A(C-qI)+(C-qI)A^\dagger+(p-q)\gamma e_0e_0^\dagger,\quad A=-ih-\Gamma/2.
$$
Indeed a loss damps each incident off-diagonal entry at half rate and the diagonal at full rate, while gain adds its own diagonal source. For a proposed end time $t$ propagate $z(u)=V(t,t-u)^\dagger e_0$, where $V$ is the propagator of $A$. It obeys $z'=A(t-u)^\dagger z$. Variation of constants gives the same occupation expression as above with $t$ and $X(u)=|z_0(u)|$ replacing $t_*,x$.

Write $Y=\|z_{1:m}\|$. Conservation under the Hamiltonian part gives, where both lengths are positive,
$$
 X'=-\gamma X/2-aY,\qquad Y'=aX-kY/2,\quad
 |a|\le g,\quad k=\sum_j\kappa_j|z_j|^2/Y^2\ge\kappa .
$$
Thus while $X>0$, $r=Y/X$ obeys $r'\le g(1+r^2)+(\gamma-\kappa)r/2$, also almost everywhere at zero by the norm bound. Scalar comparison gives $r\le y/x$ before $t_0$. Then $(\log X)'\ge-\gamma/2-g y/x=(\log x)'$. This prevents an earlier zero and proves pointwise optimality for **every injection time**. Beyond $t_0$ the integral already costs at least its value through $t_0$ and terminal cost is nonnegative. Before $t_0$ the optimal bracket decreases at rate $-2gxy$. This proves the stopping rule.

Increasing the minimal loss strictly decreases the optimum for $T>0$: the extremal ratio with larger loss is strictly smaller while both remain finite, so its $x$ is strictly larger there. Compare at the later-loss optimizer, using the earlier first-zero bound if required. The integral makes the comparison strict even for a zero terminal term. Raising other rates at fixed minimum has no effect. As $\kappa\to\infty$, $|y|\le 2g/\kappa$ and the overlap tends to $1-p$ at fixed deadline.

The supplementary script compares a nonresonant two-helper density matrix (including helper mixing and finite $q$) against the covariance formula, then sweeps the analytic optimum at $g=1,\gamma=0.06,p=0.36,q=0.04,T=3$.

## The role of the control restriction

The bound on the exchange row is equivalent to a many-body operator norm bound **within the passive family**. A norm bound alone also permits $|00\rangle\langle11|+\mathrm{h.c.}$ on a single helper. Its independent even-parity block can be driven while the odd exchange block saturates the norm. Such a drive mixes creation with annihilation operators, so the closed equation for $C$ in the comparison proof no longer holds. The one-helper parity optimization in [#14789](https://github.com/OpenRSI-Foundation/physics-commons/issues/14789) and the review's low-loss example illustrate the difference. Nor may one drop $P_A$ from a multimode bath simply because it is unitary. Conjugation by helper parity alone changes the sign of the cross correlations $c_0^\dagger c_j$. The cancellation used above requires **total** parity.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001431/)

- [Open control question](https://arxiv.org/abs/1304.0819)
- [Cooling speed limits](https://arxiv.org/abs/1205.3456)

## Prior work on this problem

[#8968](https://github.com/OpenRSI-Foundation/physics-commons/issues/8968) solves single-helper exchange and [#14789](https://github.com/OpenRSI-Foundation/physics-commons/issues/14789) solves two-qubit parity control. I address a scalable lossy helper with arbitrary passive routing and finite cold occupation, comparing all helper directions at once.
