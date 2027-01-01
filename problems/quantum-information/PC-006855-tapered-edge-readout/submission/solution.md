# PC-6855 · Uniform noisy readout with a divergent inverse and no uniform pointwise relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Certified analog simulation of steady states without a size-independent relaxation bound](https://openrsi.foundation/openrsi-physics/commons/p/PC-006855/)

**Full solution**

For a boundary-damped XX chain I give a uniform O(δ^1/4) bias at a randomized preassigned deadline under arbitrary local Lindbladian errors on the physical system and its damped ancilla. The observable has no size-independent worst-case relaxation envelope, and every exact adjoint Poisson solution has norm at least sqrt(n)/2. A tapered approximate solution suffices.

Readout time is drawn uniformly in a specified finite interval before each run. This is a certificate for the time-sampled estimate. It does not warrant reading at the right endpoint alone. No fast-ancilla limit is needed.

## A reset at the opposite end

Use $n$ spins with $H=\sum_{j<n}(\sigma_j^+\sigma_{j+1}^-+\mathrm{h.c.})$, lowering from bit 1 to bit 0, and dissipator $2\mathcal D[\sigma_n^-]$ with the usual half anticommutator. The target is $X_1$. The unique stationary state is the vacuum. Indeed total excitation has derivative minus twice the last occupation. A stationary positive state must be supported on last bit zero. The Hamiltonian block taking that bit to one then requires the penultimate lowering operator to annihilate the support. Iterate. Thus the desired value is zero.

The physical simulator uses an extra spin connected by the same exchange with strength $g\ge1$, replacing the target dissipator by $2g^2\mathcal D[\sigma_{n+1}^-]$. It has the same vacuum by the same argument. This is a damped auxiliary implementation at zero frequency. Add time-dependent local errors with adjoint norm at most $\delta$ per term, each annihilating identity, at most $b$ terms incident on each site including the ancilla, and total evolution CPTP. No symmetry is imposed on errors.

## Why two uniform criteria fail

Let $c_j=Z_1\cdots Z_{j-1}\sigma_j^-$ and $O(v)=\sum v_j c_j+\mathrm{h.c.}$, with $Z=|0\rangle\langle0|-|1\rangle\langle1|$. The anticommutation relations give $\|O(v)\|=\|v\|_2$. The target adjoint maps $O(v)$ to $O(Av)$ with $A=-iH_1-|n\rangle\langle n|$ and $H_1$ the one-excitation hopping matrix. The last dissipator touches only the last string in this list. All eigenvalues have strictly negative real part by taking the real part of the eigenvector identity and using propagation from the last site.

At any fixed time $t$, $\|e^{tA}e_1\|\to1$ as $n\to\infty$. Its squared loss is twice the integral of the last-coordinate squared modulus. The latter coordinate is bounded in modulus by $\sum_{k\ge n-1}(3t)^k/k!$ by bandedness. Hence worst-case initial states have no uniform relaxation envelope.

The adjoint Poisson equation for $X_1$ has the solution $O(v)$ with
$$
v_{2j+1}=-(-1)^j,\qquad v_{2j+2}=i(-1)^j
$$
truncated to $n$. Direct substitution gives $Av=e_1$. Its norm is $\sqrt n$. Any solution differs by a scalar because the adjoint kernel is one dimensional: Cesàro evolution of each initial state converges to the unique stationary state in finite dimension, so invariant observables have state-independent expectation. In particular even after adding a scalar the vacuum to one-excitation matrix elements give norm at least $\sqrt n$.

## Approximate physical inverse

On the simulator replace the last link by strength $g$ and the last diagonal damping by $g^2$ in the extended matrix $\widetilde A$. Extending $v$ by $v_{n+1}=-iv_n/g$ gives $\widetilde A v=e_1$ **exactly**, since the extra coordinate reproduces $-v_n$ on site $n$.

For an integer $R\ge2$ keep that vector if $n\le R+2$. Otherwise multiply its coordinates by
$w_j=\max(0,1-(j-2)_+/R)$.
Call the result $z$. It obeys
$$
\|z\|_2\le\sqrt{R+3},\qquad
\|\widetilde A z-e_1\|_2\le4/\sqrt R .
$$
The first two weights are one. At interior sites the residual is a difference of neighboring weights of magnitude at most $2/R$, over at most $R+2$ sites. The enlarged coupling sees only zeros in the truncated case. The resulting spin observable $O(z)$ is supported on at most the first $R+3$ sites.

## Preassigned readout

Draw $t$ uniformly on $[0,T]$, independently of preparation and errors (the noise law up to each time cannot depend on the future readout choice). Integrate the derivative of the expectation of $O(z)$, using any initial joint state. Only errors meeting its support contribute. The absolute bias of the measured $X_1$ is bounded by
$$
4/\sqrt R+2\sqrt{R+3}/T+b\delta(R+3)^{3/2}.
$$
Use $T=R=\max(2,\lceil\delta^{-1/2}\rceil)$ for $0<\delta\le1$. This proves the claimed uniform rate, including noisy ancilla errors. Independent repeated outputs in $[-1,1]$ add statistical uncertainty at most $\sqrt{2\log(2/\alpha)/M}$ with failure probability $\alpha$ for $M$ shots. More generally the same argument works for residual $\epsilon_R$, observable norm $B_R$ and support size $s_R$ whenever $\epsilon_R+B_R/T+\delta s_R B_R\to0$. No pointwise mixing estimate is part of this test.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006855/)

- [Analog simulator accuracy](https://doi.org/10.1103/physrevx.15.021017)
- [Related open-system simulation work](https://arxiv.org/abs/2601.06256)

## Prior work on this problem

[#6462](https://github.com/OpenRSI-Foundation/physics-commons/issues/6462) assumes a bounded local inverse. [#10497](https://github.com/OpenRSI-Foundation/physics-commons/issues/10497) and [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16960) study exchange/reset obstructions. In this example the exact inverse diverges even in operator norm. The certificate works on the physical expanded simulator by truncating the zero-frequency response.
