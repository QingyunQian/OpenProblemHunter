# PC-3403 · An exact current-covariance certificate and linear rate loss for sampled quantum feedback

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sampled-data closed-loop stability bounds for finite-bin quantum instrument feedback](https://openrsi.foundation/openrsi-physics/commons/p/PC-003403/)

**Partial result**

A two-moment certificate for a concave leakage function gives an explicit sampling period with linear rate loss under the relative scaling hypotheses. A switched qutrit has two allowed decay actions, neither of which stabilizes all inputs on its own. It satisfies the bound with K=4, J=2 and λ=1/6.

Assumptions include time-independent coefficients within each bin and bounded scaled generators for the relative guarantee. Without target compatibility the same method yields a practical bound. The constants are sufficient and conservative.

## Data and a checkable criterion

Let $P$ project onto the target, $Q=I-P$, $p=\operatorname{tr}(Q\rho)$ and $V(p)=p+c p(1-p)$ for $0<c<1$. In one bin of duration $h$ freeze the policy at the exact current posterior. Write $L$ for the held Lindbladian and $J_i X=C_i X+X C_i^\dagger$ for measured quadratures in independent unit shot-noise coordinates. Inefficiencies can be absorbed into $C_i$ with the remaining noise in $L$. Define
$$
a=\operatorname{tr} QL\rho,\quad b_i=\operatorname{tr}QJ_i\rho-p\operatorname{tr}J_i\rho .
$$
Assume the continuous policy has generator certificate
$$
V'(p)a-c|b|^2\le-\lambda V(p),\qquad\lambda>0 .
$$
This follows directly from the normalized innovations equation when testing the stated Lyapunov drift. Only the generator at the selected action matters. No derivative of the selection is used.

Let $S_h=e^{hL}$ and $D_i=\int_0^h S_{h-s}J_i S_s\rho\,ds$. For the exact increment vector $I$ and the next posterior leakage $p'$,
$$
m=E p'=\operatorname{tr}QS_h\rho,\qquad
w_i=\operatorname{Cov}(p',I_i)=\operatorname{tr}QD_i-m\operatorname{tr}D_i .
$$
The identities follow by differentiating the instrument characteristic function, or applying the Itô product rule to the unnormalized linear filter and its reference Brownian motion and weighting by trace. Conditioning on the increments retains these moments by the tower property.

Let $J$ bound the induced Hermitian trace norm of $\sum u_i J_i$ for every real unit vector $u$. Then
$\operatorname{Var}(u\cdot I)\le h+J^2h^2$.
Indeed the second moment is $h$ plus twice the integral over $0<s<t<h$ of $\operatorname{tr}J_u S_{t-s}J_u S_s\rho$, by the same product rule. Trace-norm contraction bounds that integrand by $J^2$. Projecting $p'$ onto the current in direction $w$ now gives the exact sufficient test
$$
E V(p')=V(m)-c\operatorname{Var}(p')
\le V(m)-c\,|w|^2/[h(1+J^2h)].                         \tag{1}
$$
One may replace the last quotient by $w^\top\operatorname{Cov}(I)^{-1}w$ when nonsingular. Every ingredient is a deterministic matrix integral. In particular a sampler may select any held action passing (1) at the current posterior for the desired contraction.

## Relative expansion and explicit sampling limit

For $p>0$ set $D=P+p^{-1/2}Q$, $\mathcal D X=DXD$. Require uniform induced Hermitian trace-norm bounds $K$ for both $L,\mathcal D L\mathcal D^{-1}$ and $J$ for both $J_u,\mathcal D J_u\mathcal D^{-1}$. Assume invariance at $p=0$. These are finite-dimensional bounds on the specified actions. For example write
$$
LX=G X+XG^\dagger+\sum_j R_j X R_j^\dagger,\qquad
G=-iH-\tfrac12\sum_j R_j^\dagger R_j .
$$
If $QGP,QR_jP,QC_iP$ have norms at most $g_G\sqrt p,g_j\sqrt p,f_i\sqrt p$ respectively, one may use
$$
K=2(3\|G\|+g_G)+\sum_j(3\|R_j\|+g_j)^2,\quad
J=2\sqrt{\sum_i(3\|C_i\|+f_i)^2}
$$
with uniform upper norms. Indeed conjugation by $D$ on a coefficient enlarges only the $QP$ block. For an invariant zero-control plant and Hamiltonian actuation bounded by $g\sqrt p$, the added off-block bound is $g$. These formulas exhibit explicitly the gain, measurement and plant scales.

For $hK\le1$, $\|\mathcal D\rho\|_1=2-p\le2$ and $\operatorname{tr}QX=p\operatorname{tr}Q\mathcal D X$. Exponential series therefore give
$$
|m-p-ha|\le eK^2h^2p,\quad |m-p|\le2eKh p,\quad
|b|\le3Jp .
$$
For any $u$, the scaled product of semigroups surrounding $J_u$ differs from $J_u$ in scaled norm by at most $J(e^{Kh}-1)$. This follows by expanding both factors and combining their binomial coefficients. Thus the $Q$-moment error after division by $h$ is at most $2eKJhp$. The ordinary trace moment error is at most $eKJh$ and the ordinary mean current has norm at most $J$. Splitting the product at $m-p$ gives
$$
|w/h-b|\le5eKJhp .
$$
The estimate $|v|^2\ge|b|^2-2|b||v-b|$ and $(1+J^2h)^{-1}\ge1-J^2h$ imply
$$
\frac{|w|^2}{h(1+J^2h)}\ge h|b|^2-h^2p^2(30eKJ^2+9J^4).
$$
Here the positive leading term and negative error are divided separately. By concavity $V(m)\le V(p)+V'(p)(m-p)$. Define
$$
C=(1+c)eK^2+c(30eKJ^2+9J^4),\quad
h_{\max}=\min\{1/K,1/\lambda,\lambda/C\},
$$
with inverse zero denominators interpreted as infinity. Substitution gives $E V(p')\le(1-\lambda h+Ch^2)V(p)$. At $p=0$ invariance and nonnegativity give zero leakage almost surely. Iteration yields
$$
E p_n\le e^{-(\lambda-Ch)nh}V(p_0)\qquad(0<h<h_{\max}).
$$
Markov and summability also give almost sure convergence at sample times. The between-sample mean is bounded by the last sample mean times $1+2eKh$ by the held semigroup estimate. This controls physical mean leakage even when only digitized data are available.

## Scope and a switched example

There is an important limitation for Hamiltonian actuation alone. On states supported in $Q$, $b_i=0$ and the Hamiltonian part of $a$ vanishes. The certificate therefore implies $a\le-\lambda/(1-c)$ on those states even with control off. If the uncontrolled target subspace is invariant, $L_0^\dagger Q$ has zero $PP$ and cross blocks: $0\le S_t^\dagger Q\le I$ and its compression to $P$ is zero, so its cross blocks vanish before differentiation. Consequently $L_0^\dagger Q\le-\lambda Q/(1-c)$. This excludes stabilization created solely by a Hamiltonian on a nonattracting invariant QND plant.

For an explicit different actuator take a qutrit with target $|0\rangle$, homodyne coupling $C_1=P=|0\rangle\langle0|$ and no Hamiltonian. The **only** two actions add one unmonitored jump $R_j=|0\rangle\langle j|$ for $j=1$ or 2 at unit rate. No simultaneous drive is available. Each constant action leaves the other excited eigenstate stationary. Choose the larger current posterior population, breaking ties toward 1. Then $a=-\rho_{jj}\le-p/2$. With $c=1/2$ we have $V'\ge1/2$ and $V\le3p/2$, giving $\lambda=1/6$ even without the covariance improvement. The two loss anticommutators are unchanged by the scaling and the selected jump term is multiplied by $p$ since $D R_jD^{-1}=\sqrt p R_j$. Thus each dissipator has induced norm at most 2 and $K=4,J=2$ suffice. Both actions preserve $P$. The formula gives $C=264e+72$ and $h_{\max}=1/[6(264e+72)]$.

In fact the selected level drains by $1-e^{-h}$ in conditional mean during a hold, so $E[p'\mid\rho]\le(1+e^{-h})p/2$ at every finite $h$. This stronger independent check also illustrates conservatism. It proves failure of each fixed action, not necessity of measurement compared with all time-dependent open-loop schedules.

## Disturbance and applicability

If the nominal drift has an additive residual $\epsilon$ and no scaling bound is available, use only ordinary norm bounds. All displayed remainder estimates remain valid on replacing the factors $p,p^2$ on their right sides by one, directly from $\|\rho\|_1=1$. Thus $\limsup E p_n\le(\epsilon+Ch)/\lambda$ for $0<h<\min(1/K,1/\lambda)$. Known variation inside a bin requires new ordered moments and a bound on the loss from averaging the signal. Rapidly rotating readout is not covered just by its amplitude. Equation (1) retains the actual bin information, unlike a contraction test based only on the unconditional state.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003403/)

- [Feedback problem and measurement setting](https://arxiv.org/abs/2609.06111)

## Prior work on this problem

Compare [#326](https://github.com/OpenRSI-Foundation/physics-commons/issues/326) on general Lyapunov estimates, [#511](https://github.com/OpenRSI-Foundation/physics-commons/issues/511) and [#4868](https://github.com/OpenRSI-Foundation/physics-commons/issues/4868) on missing frequency constraints, and [#1541](https://github.com/OpenRSI-Foundation/physics-commons/issues/1541) and [#1105](https://github.com/OpenRSI-Foundation/physics-commons/issues/1105) on qubit tests. Here the new certificate exploits a lower bound on Bayesian posterior variance. A leakage-dependent similarity transform yields a second-order relative one-step defect without requiring a smooth policy.
