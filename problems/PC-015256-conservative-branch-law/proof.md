# A conservative two-branch gravitational reduction law

**Claim (`partial / conditional phenomenological construction`):** This stochastic branch law is **nonlinear**, **depends on the prepared two-branch decomposition**, is **not a no-signalling completely positive dynamics**, and **uses gravity only to set the collapse rate $E_\Delta/\hbar$**—so it **avoids rather than resolves** the hypotheses of the diffusion no-go theorem in `arXiv:2209.09697`. In addition, the unequal-energy/momentum extension below defines $k(p)$ and $\alpha(p)$ as an explicit **bookkeeping prescription** canceling the energy and momentum totals by construction, rather than deriving them from a Hamiltonian interaction with identified physical degrees of freedom.

I give a conditional existence construction for the specified isolated two-packet problem. Conservation first means that the **total energy and momentum expectations are constant on every realization at every time**, not just on average over outcomes. I give a version preserving their entire joint distribution and explain a restriction on that stronger requirement. This is a phenomenological branch law. A universal state-independent translation-covariant localization channel is a stronger demand.

## Intrinsic gravitational clock

Take two orthonormal packet branches of a rigid body, with smooth smeared mass profiles and positive finite
$$
E_\Delta=\frac{G}{2}\iint\frac{(\rho_1-\rho_2)(x)(\rho_1-\rho_2)(y)}{|x-y|}\,dx\,dy .
$$
Let $\varphi_j$ be their Newtonian potentials. By integration by parts $\int|\nabla(\varphi_1-\varphi_2)|^2=8\pi G E_\Delta$. Use a vector-valued space-time white innovation $W$ and accumulate
$$
dY_t=(8\pi G\hbar)^{-1/2}\int\nabla(\varphi_1-\varphi_2)(x)\cdot dW_t(x)\,dx .
$$
Thus its clock is $s=[Y]_t=E_\Delta t/\hbar$. The fields are the initial reference profiles of the two alternatives. This specifies a memory of the initial split and fixes the law under common translations and rotations. The noise here is part of the stochastic postulate and carries no Hamiltonian energy. There is no prescribed classical force acting on the packet.

For initial branch weight $p_0\in(0,1)$ set $c=\Phi_{\rm N}^{-1}(1-p_0)$ using the standard normal CDF. Up to clock one take
$$
p_t=\Phi_{\rm N}\!\left(\frac{Y_t-c}{\sqrt{1-s}}\right).
$$
At and after one use $p_t=\mathbf1_{Y_{\hbar/E_\Delta}>c}$. This is precisely the conditional probability of the final event given the accumulated innovation. It is a continuous bounded martingale almost surely, converging to zero or one at the deterministic physical time $\hbar/E_\Delta$ with Born probabilities. Equivalently it solves a diffusion with coefficient $\phi_{\rm N}(\Phi_{\rm N}^{-1}(p_t))/\sqrt{1-s}$ against $dY_t$, by the backward heat equation. Exchanging the branch labels complements the outcome. The choice of this time profile is a model input.

## An isolated body with no energy reservoir

Take mass $M$, fixed smooth internal mass profile $\rho_*$ and the usual rigid-body Hamiltonian
$$
H=P^2/(2M)+E_{\rm int}+U_*,\quad
U_*=-\frac G2\iint \rho_*(x)\rho_*(y)/|x-y|\,dx\,dy .
$$
The Newtonian pair energy here is an operator evaluated on the same rigid configuration in both density factors. Translating that configuration leaves it constant. It is not the nonlinear gravitational energy of the mean density. In this model $E_\Delta$ fixes the noise covariance, not an amount of energy released.

Let $u_1,u_2$ be translates of a smooth compactly supported packet with separated supports. For initial relative phase $\theta$ the actual state law is
$$
\psi_t=e^{-itH/\hbar}
(\sqrt{p_t}\,u_1+e^{i\theta}\sqrt{1-p_t}\,u_2).
$$
Two disjoint connected lobes can be extracted from the initial wavefunction by restriction and normalization, requiring no external measurement. For each component of $P$ and for $H$ the cross matrix element vanishes by disjoint support and locality of derivatives, and the two diagonals agree by translation. These identities hold in the freely transported basis for **all** times by commutation, even when tails subsequently overlap. Hence the expectations are exactly constant for the entire diffusion, including the terminal instant. The same proof holds for every polynomial momentum moment. In particular there is no kinetic heating, friction or compensating kick hidden in the transient. Substituting any sample value of $p_t$ into the quadratic forms proves conservation directly, including every Itô correction. For visibly separated packets at completion take the spreading time long compared to $\hbar/E_\Delta$. The selected branch is exactly its freely propagated version.

## Unequal branch energies and recoil bookkeeping prescription

For arbitrary orthogonal smooth packets with different mean momenta or energies, the following **bookkeeping prescription** adjusts an auxiliary recoil coordinate and internal oscillator mode so that the totals cancel identically by construction, without deriving those compensations from a Hamiltonian interaction with physical degrees of freedom.

Introduce an auxiliary recoil coordinate of mass $m_R$ with momentum $K$ and a harmonic mode of frequency $\omega$, with reference energy functional $H+K^2/(2m_R)+\hbar\omega(a^\dagger a+1/2)$ and momentum $P+K$. Let $E(p),P(p)$ be the body expectations on the normalized two-branch combination above, **including** cross terms. In the interaction picture apply to a fixed centered recoil packet and coherent oscillator the $p$-dependent boost $e^{ik(p)\cdot X_R/\hbar}$ and real displacement $\alpha(p)$ prescribed by
$$
k(p)=k_0+P(p_0)-P(p),\quad
\alpha(p)^2=\alpha_0^2+
\frac{E(p_0)-E(p)+(|k_0|^2-|k(p)|^2)/(2m_R)}{\hbar\omega}.
$$
Take the positive root with $\alpha_0^2$ large enough to keep $\alpha(p)^2 > 0$ on $[0, 1]$, and apply the boost and displacement updates at every weight increment. By substitution, $E(p) + \langle K^2/(2m_R)\rangle + \hbar\omega(\alpha(p)^2 + 1/2)$ and $P(p) + k(p)$ remain constant by construction along every sample path. This prescription is nonlinear, depends on the prepared branch weights $p_t$, and is **not** derived from a physical Hamiltonian coupling between the body and the auxiliary registers.

## Stronger meaning of conservation

For the translated example add orthogonal degenerate internal labels to the two alternatives of the same body. All bounded functions of the joint energy and momentum act trivially on those labels. Their cross elements now vanish and the diagonal distributions coincide by translation. The same diffusion preserves the full joint spectral law, realization by realization, while reducing the coherent superposition of the two labeled configurations.

For an untagged pure translated cat one cannot in general require this stronger equality and end in an unchanged branch with no other degrees of freedom. In momentum space the initial distribution contains the interference factor $1+2\sqrt{p_0(1-p_0)}\cos(\theta-P\cdot a/\hbar)$ for separation $a$. A single translated packet lacks it. Equal polynomial moments of compact-support translates do not imply equal spectral laws. The distinction explains what is and is not conserved in each version.

These constructions use the branch data of the prepared superposition. For the specified initial weights the averaged unassisted coherence is bounded by its initial magnitude by concavity. The law is not a single no-signalling CP particle channel on arbitrary decompositions. In particular no conclusion about a universal completion or about a stochastic Schrödinger–Newton energy functional is inferred.
