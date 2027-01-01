# PC-3402 · Uniform conditional chaos by local tracking feedback without an unobserved reset

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Uniform-in-time propagation of chaos and collective-noise mean-field limits for quantum feedback ensembles](https://openrsi.foundation/openrsi-physics/commons/p/PC-003402/)

**Full solution**

For pure chaotic limits, efficient informative local monitoring of a full qudit frame and general bounded mean-field pair Hamiltonians, a local tracking torque cancels the variance term in the overlap error. I get uniform expected k-site trace error of order sqrt(k/M) for product input above an explicit gain threshold, with policy transfer and an order-one collective Brownian rotation. The limiting shared-record filter is stochastic.

The feedback uses the true conditional marginal and a per-site reference driven by the same innovations. This is a sufficient regime. The collective homodyne quadrature is uninformative about the state, while its recorded rotation and all the local measurement signals are retained.

## System and policy

Take dimension $d$, permutation-invariant initial states with one-site marginal tending to a pure $p_0$ (this implies fixed-block chaos). Write $V=\sum_b A_b\otimes B_b$ symmetric Hermitian with Hermitian factors, $J=\sum_b\|A_b\|\|B_b\|$ in operator norms, and $v(m)=\sum_b A_b\operatorname{tr}(B_b m)$. Use interaction $M^{-1}\sum_{i<j}V_{ij}$.

Let $F_a$ be a Hilbert–Schmidt orthonormal traceless Hermitian basis. Monitor each local $\sqrt\kappa F_a$ efficiently with independent innovations $W_{ia}$. For a site the dissipative drift is $\kappa(I-dx)$ and noise $\sqrt\kappa G_a(x)$ with $G_a(x)=\{F_a,x\}-2\operatorname{tr}(F_ax)x$. On the whole system these are the usual local Lindblad terms and normalized innovations with $F_a^{(i)}$. Simultaneously monitor $-i\sum_i K^{(i)}$ for a fixed bounded Hermitian $K$, with **no** inverse-size prefactor. This adds the Stratonovich common rotation $-i[\sum_i K^{(i)},\rho]\circ dB$ (Itô drift minus half the double commutator). Its record is $B$ itself.

Run references $p_i$ from $p_0$ by
$$
dp_i=-i[h(p_i,m)+v(m),p_i]dt+\kappa(I-dp_i)dt+
\sqrt\kappa\sum_a G_a(p_i)dW_{ia}-i[K,p_i]\circ dB,\quad
m=E(p_i\mid B_{[0,t]}).
$$
Only the final integral is Stratonovich. Take any uniformly bounded Lipschitz Hermitian $h$ in the two density arguments. This conditional law equation is well posed. In the common rotating frame all other coefficients are uniformly Lipschitz on states. Iterating the conditional mean input gives the usual successive squared-difference bound $C_T\int_0^t E\|\Delta m_s\|_2^2 ds$ by Itô and Jensen, hence factorial convergence on finite intervals. Fixed-input equations preserve pure states by normalized linear filtering, or direct Itô differentiation of $p^2=p$. The references are iid given the common record. In particular $m$ satisfies the conditional mean of the displayed drift with the local noise removed and the same common rotation (the conditional law, rather than $m$ alone, is generally needed).

Write $r_i$ for the actual conditional reduced state. Apply the local Hamiltonian
$$
h(p_i,m)+i g[p_i,r_i],\qquad 2\kappa\le g\le g_{\max}.
$$
This is causal assuming access to the finite filter. Innovations are obtained by subtracting its predictable means. The finite state equation with this adapted control preserves positivity by the same normalized filtering construction. The policy equals the limiting policy on the reference manifold.

## Dissipation of mismatch

Let $x_i=\operatorname{tr}(r_i p_i)$, $u_i=\operatorname{tr}(r_i^2p_i)$ and $a=M^{-1}\sum E(1-x_i)$, with expectations here conditional on the common record. Remove the common rotation by conjugation throughout. The record becomes a deterministic rotation of coefficients and $W$ remains independent Brownian. The frame identities are unchanged.

The local measurement contribution to the drift of $x_i$, divided by $\kappa$, is
$$
2-2d x_i+2+2d x_i-4u_i-4x_i+4x_i^2
=4(1-x_i)-4(u_i-x_i^2).
$$
Indeed the reduced noise from its own site is exactly $G_a(r_i)$, and other sites' innovations have zero covariation with $p_i$. Contract the two noises using $\sum F_a X F_a=\operatorname{tr}(X)I-X/d$ and $p_i^2=p_i$. The torque contributes $2g(u_i-x_i^2)$ by tracing the double commutator. Thus feedback restores at least $4\kappa(1-x_i)$ of drift, including for entangled finite states. The common $h$ cancels.

## Controlling the Hamiltonian error

For each site define
$$
D_i=M^{-1}\sum_{j\ne i}V_{ij}-v(m)^{(i)} .
$$
On a purification $\Psi$ of the actual state the absolute overlap drift from this error is bounded by $2\|(1-p_i)\Psi\|\|D_i\Psi\|$ by expanding the commutator around the identity. We detail a conditional estimate
$$
(E\|D_i\Psi\|^2)^{1/2}\le J(4\sqrt a+4/\sqrt M).
$$
For each $B_b$ rescale to norm one. Subtract $b_j=\operatorname{tr}(B_b p_j)$ first. With $Q_j=1-p_j$, the terms $(B_b-b_j)Q_j$ in the average cost at most $2\sqrt a$ in root mean square by Cauchy. The remaining terms are $C_j=Q_j B_b p_j$. The diagonal terms in the squared norm of their average cost at most $1/M$. For $j\ne l$, in $\langle C_j\Psi,C_l\Psi\rangle$ insert $Q_l$ on the first input and $Q_j$ on the second, since the output ranges on the other sites already impose these projections. Hence the off-diagonal sum divided by $M^2$ costs at most $a$. The scalar average of $b_j-\operatorname{tr}(B_bm)$ costs at most $1/\sqrt M$ by conditional independence. The missing self term costs at most $1/M$. Triangle inequality gives the stated relaxed constants. This argument never factorizes the actual state.

Consequently
$$
a'\le -(4\kappa-12J)a+4J/M.
$$
Here the interaction cost $8J(a+\sqrt{a/M})$ was split by Young's inequality. For $\lambda=4\kappa-12J>0$ put $e_t=e^{-\lambda t}a_0+4J/(\lambda M)$. Conditional exchangeability and $1-\prod_{i\le k}p_i\le\sum_{i\le k}Q_i$ give
$$
E\left[\left\|\rho_{1:k}-\bigotimes_{i=1}^k p_i\right\|_1\mid B_{[0,t]}\right]\le 2\sqrt{k e_t}
$$
by the pure-state trace distance bound. Averaging inside the norm proves shared-record factorization toward $m^{\otimes k}$. Averaging outside gives the requested all-record coupling. The constants are uniform in deterministic time and in the policy class, without a supremum inside the expectation.

## Policy transfer

For a cost Lipschitz with constants $L_x,L_h$ in block trace norm and one selected site's applied operator norm, the finite/reference expected costs differ by at most
$(2L_x\sqrt{k}+4g_{\max}L_h)\sqrt{e_t}$,
since $\|[p_i,r_i]\|\le2\|r_i-p_i\|_1$. This also bounds any normalized positive time average using $\sup_t e_t$. A reference optimizer transferred with the stated stabilizer loses at most twice that uniform cost bound relative to the best finite policy in the same class, with an additive optimization tolerance if needed. The gain condition is sufficient and independent of a dissipative reset.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003402/)

- [Control and mean-field problem background](https://arxiv.org/abs/2609.06111)

## Prior work on this problem

[#276](https://github.com/OpenRSI-Foundation/physics-commons/issues/276) treats a QND model. [#666](https://github.com/OpenRSI-Foundation/physics-commons/issues/666) and [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2008) treat reset-stabilized qubits and informative shared readout. Here the stabilizer is feedback itself, the reference is pure, pair interactions need not commute, and shared backaction survives at order one in the limit. The overlap calculation differs from [my single-filter result](https://github.com/OpenRSI-Foundation/physics-commons/issues/17731) because the two processes use identical innovations, not identical observations.
