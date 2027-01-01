# PC-9807 · No weak attraction to a fixed generalized SQG profile, even among rearrangements

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Existence of a smooth steady state with an open neighborhood of global smooth solutions in unforced generalized SQG](https://openrsi.foundation/openrsi-physics/commons/p/PC-009807/)

**Partial result**

Every nonzero smooth steady profile has infinite negative Hamiltonian index under compactly supported area-preserving rearrangements. Arbitrarily small such perturbations cannot return to the profile even in distributions along subsequences, including after arbitrary rigid alignment, as long as the solution remains smooth. This preserves all scalar Casimirs.

An energy obstruction to convergence gives no singularity. It concerns a fixed target. The rearrangement statement uses Sobolev or smooth neighborhoods. The unrestricted open-set obstruction also applies in the usual stronger Gevrey classes.

## Failure of even subsequential attraction on the rearrangement class

Let $0<\alpha\le1$, $s=1-\alpha/2$ and $G=\Lambda^{-2s}$. Write
$$
 \mathcal H(q)=\tfrac12\|q\|_{\dot H^{-s}}^2 .
$$
Take any nonzero smooth steady scalar $Q$ in the energy and high-regularity class of the question. The following obstruction to attraction is stronger than perturbing its amplitude or translating it.

**Theorem.** In arbitrarily small $H^m\cap\dot H^{-s}$ or smooth neighborhoods of $Q$, there are smooth data obtained from $Q$ by compactly supported area-preserving rearrangements, such that no global smooth solution from these data can return to $Q$ even distributionally along a sequence of times. Arbitrary time-dependent rigid motions of the scalar before testing convergence are allowed. In fact the second variation of $\mathcal H$ on the rearrangement orbit at $Q$ has infinite negative index. In the unrestricted neighborhoods, including stronger smooth or Gevrey classes with the usual continuous inclusion of band-limited Schwartz perturbations and continuous scalar multiplication, the obstruction holds on an open set of perturbations accumulating at zero.

This answers the convergence part negatively in the indicated energy class. It leaves open whether all sufficiently small perturbations of some profile stay smooth globally. In particular it does not infer a singularity from failure of convergence. The distinction matters for the question posed by [Castro, Faraco, Mengual and Solera](https://arxiv.org/abs/2502.10274).

### Local second variation

Put $\psi=GQ$. Only its gradient will be used. We have $\nabla\psi\in L^2$, since near zero $|\xi|^{2-4s}\le|\xi|^{-2s}$ and at high frequency $2-4s\le0$. Moreover,
$$
 \int \nabla Q\cdot\nabla\psi
 =\int |\xi|^{2-2s}|\widehat Q(\xi)|^2\,d\xi>0
$$
using unitary Fourier normalization. Thus for some coordinate unit vector $e$ there is a ball on which
$(e\cdot\nabla Q)(e\cdot\nabla\psi)>0$. The gradients are continuous there by smoothness (local elliptic regularity of the multiplier, or Sobolev embedding for smooth data). In fact the same proof works using a positive integral against a square cutoff. The low-frequency definition of $\psi$ is harmless as $s<1$ and Cauchy–Schwarz gives local Fourier integrability from the energy norm.

For smooth compactly supported divergence-free $X$ let $\Phi_\tau$ denote its flow, $Q_\tau=Q\circ\Phi_{-\tau}$ and $D=X\cdot\nabla$. This curve preserves the distribution of all scalar values, hence all defined Casimirs. Its increments and derivatives in $\tau$ have support in one compact set and depend smoothly in every finite Sobolev norm and $\dot H^{-s}$, the latter by the integrability of $|\xi|^{-2s}$ near zero. Differentiation gives
$$
 \mathcal H'(0)=-\int\psi DQ=0,\qquad
 \mathcal H''(0)=\|DQ\|_{\dot H^{-s}}^2-\int (D\psi)(DQ).        \tag{1}
$$
Indeed $X=\nabla^\perp f$ for a stream function, and the first variation is the pairing of $f$ with the vanishing Jacobian of $\psi,Q$ from the stationary equation, up to sign. For the second use $Q_0''=D^2 Q$ and integrate by parts once.

Choose a unit vector $k$ with $k^\perp=e$. For any real nonzero cutoff $\phi$ in the ball use
$$
 X_\ell=\nabla^\perp(\ell^{-1}\phi\sin(\ell k\cdot x))
 =e\,\phi\cos(\ell k\cdot x)+O(\ell^{-1}).
$$
The last integral in (1) converges to
$\frac12\int\phi^2(e\cdot\nabla Q)(e\cdot\nabla\psi)>0$
by oscillatory averaging. Meanwhile $X_\ell\cdot\nabla Q$ is bounded in $L^2$, has common compact support and converges weakly to zero. Its negative homogeneous norm tends to zero. Indeed on any fixed frequency ball use pointwise Fourier convergence, the common $L^1$ bound and $2s<2$. On the complement of radius $R$ the squared norm is bounded by $C R^{-2s}$. This proves negativity for large $\ell$.

For any prescribed finite dimension use disjoint smaller balls and one cutoff in each. On the span, the matrices of the second terms in (1) are diagonal with strictly positive limiting diagonal, and the first matrices tend to zero by Cauchy–Schwarz. Thus for a fixed large common frequency the entire Hessian on that span is negative definite. These directions also have linearly independent scalar derivatives, since a zero derivative would give a zero quadratic form. Taking the flow time sufficiently small after fixing the fields proves the asserted arbitrarily close rearrangements of strictly lower energy.

### Exclusion of every rigidly aligned weak return

Along a smooth solution in the stated phase space,
$$
 \frac{d}{dt}\mathcal H(\theta)
 =\int \theta\,v\cdot\nabla G\theta=0,
 \qquad v=-\nabla^\perp G\theta .
$$
For justification, $\partial_t\theta=-\operatorname{div}(\theta v)$ belongs locally in time to $\dot H^{-s}$ by the high spatial regularity and $\theta v\in H^{1-s}$, using the low-frequency bound on $v$ as above. The pairing is therefore legitimate by Fourier duality. Every rigid motion acts isometrically on $\dot H^{-s}$. If a sequence of aligned fields converged to $Q$ in distributions, weak compactness in that Hilbert space and uniqueness of the distributional limit would imply
$$
 \mathcal H(Q)\le\liminf \mathcal H(\theta(t_j))=\mathcal H(Q_\tau)<\mathcal H(Q).
$$
Equivalently, choose a single compactly supported smooth test function $\varphi$ with
$\langle Q,\varphi\rangle>\sqrt{2\mathcal H(Q_\tau)}\,\|\varphi\|_{\dot H^s}$
by duality and density. This strict test separates **every** aligned field at **every** smooth time from $Q$, independently of any spatial drift of the solution.

For unrestricted perturbations take a real Schwartz function $b$ with compact frequency support away from zero and $\langle Q,b\rangle_{\dot H^{-s}}>0$, available by density. The data $Q-\varepsilon b$ have strictly lower energy for small positive $\varepsilon$. Continuity of the energy supplies the relatively open sets in the stated topologies. Compactly supported rearrangements themselves are only asserted in Sobolev or smooth topology. For the zero profile, arbitrarily small nonzero smooth radial data with annular Fourier support are steady, so ordinary convergence to zero also fails on any open ball. No conclusion is claimed about attraction after changing the target to a different steady state depending on the initial data.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009807/)

[PC-009807, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/490.json) · [Castro, Faraco, Mengual and Solera](https://arxiv.org/abs/2502.10274) · [Castro, Fernández and García, nonradial stationary solutions](https://arxiv.org/abs/2608.00563)

## Prior work on this problem

The source poses convergence and global regularity questions together. Nearby amplitude rescalings already obstruct attraction to an exact fixed profile. The negative-index argument goes further by keeping the full scalar distribution fixed and ruling out even aligned distributional return.
