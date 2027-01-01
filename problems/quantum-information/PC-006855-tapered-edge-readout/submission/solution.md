# PC-6855 · Uniform noisy readout with a divergent inverse and no uniform pointwise relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Certified analog simulation of steady states without a size-independent relaxation bound](https://openrsi.foundation/openrsi-physics/commons/p/PC-006855/)

**Full solution**

For the class of boundary-damped, nonuniform Jacobi spin chains with bounded zero-energy transfer products, I prove a preassigned randomized-time estimate with uniform O(δ^1/4) bias for fixed edge quadratures and arbitrary bounded-strength local Lindbladian errors, including on the physical auxiliary. For the first quadrature exact Poisson inverses grow at least as √n and worst-case pointwise relaxation has no uniform envelope. The class includes disordered bounded-variation hoppings in the stated regime and multiple transparent defects.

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

## Transfer criterion for a family of local generators

The uniform hopping example is one member of the following class. Replace the one-particle Hamiltonian by a real Jacobi matrix with on-site fields $h_j$ and hoppings $0<c\le J_j\le C$ (use the corresponding on-site number and XX terms). Set $J_0=J_n=1$ as endpoint conventions. Assume bounded fields and a known bound $K$ on every prefix product $P_j=T_j\cdots T_1$ in operator norm, where
$$
 T_j=\begin{pmatrix}-h_j/J_j&-1/J_j\\J_j&0\end{pmatrix}.
$$
All these real matrices have determinant one, so the inverse products have the same bound. Require the constants uniformly along the family. This is a Hamiltonian condition only, at one energy. Both dissipative endpoints and the noisy implementation are as above.

For example $J=1$ and any fixed $|h|<2$ work by diagonalization, also with any absolutely summable bounded field deviations with uniformly bounded sum, by factoring out the constant matrix powers and using $\prod(1+x_j)\le e^{\sum x_j}$. More generally assume $|h_j/J_j|\le2-\epsilon$ and uniformly bounded total variation of $(h_j,J_j)$. Diagonalize $T_j=S_j D_j S_j^{-1}$ with columns $(e^{\pm i\theta_j},J_j)^t$, $2\cos\theta_j=-h_j/J_j$. These bases and inverses are bounded and Lipschitz on this compact set. The changes $S_j^{-1}S_{j-1}$ have norms bounded by one plus a constant times the successive variation, giving the same product estimate. Even arbitrary sequences of **pairs** of sites with zero field and equal hopping parameter in each pair are allowed since $T_j^2=-I$ there. An unmatched final convention changes the bound only by a constant.

Solve $Av=e_1$ with fictitious boundary values $v_0=-i$, $v_{n+1}=-iv_n$ (the latter is a transfer coordinate, not yet the auxiliary). Then
$$
 (v_{j+1},J_jv_j)^t=P_j(v_1,v_0)^t.
$$
If $P_n$ has rows $(a,b),(c',d)$ the boundary equation is $(a+i c')v_1=i(b+i d)$. The denominator has magnitude at least $1/K$ by the inverse bound, hence $|v_1|\le K^2$. All the pairs have norm between $1/K$ and $K(1+K^2)$. Summing over the chain yields $\|v\|_2=\Theta(\sqrt n)$, with uniqueness of the invariant state and the inverse modulo constants as above since no hop vanishes. The banded exponential proof also applies with the new uniform bound on $\|A\|$. Thus this entire class fails both uniform tests.

For a fixed source vector supported through site $s$, the recurrence only acquires bounded additive terms in its first $s$ steps. Explicitly start at $v_0=0$ and add $(i f_j/J_j,0)^t$ at step $j$ for $Av=f$. Each contribution propagated to step $k$ is bounded by $K^2|f_j|/c$ after reducing $c$ to at most one. The same final denominator bounds $v_1$. Hence every fixed edge string quadrature has bounded inverse **entries** with a constant depending on $s,\|f\|_1,c,K$.

Extend by $-iv_n/g$ on the actual auxiliary. In long chains keep the taper one through $s+1$, then decrease by $1/R$ per site to zero, using the exact extended vector instead when $n\le s+R+1$. The residual is the commutator with the diagonal taper applied to the extended vector. Fields and damping commute with it. Each nonzero entry is at most twice the hopping bound times the entry bound divided by $R$, on at most $R+2$ sites. There is no contribution from the possibly large auxiliary link. The certificate norm is $O_s(\sqrt R)$, support $O_s(R)$, and residual $O_s(R^{-1/2})$. Integration at $T=R$ proves the same uniform rate. The limiting signal for these odd observables is indeed zero. The content is stability of an actual noisy measurement for arbitrary inputs and symmetry-breaking errors, not a method of discovering an unknown order parameter.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006855/)

- [Analog simulator accuracy](https://doi.org/10.1103/physrevx.15.021017)
- [Related open-system simulation work](https://arxiv.org/abs/2601.06256)

## Prior work on this problem

[#6462](https://github.com/OpenRSI-Foundation/physics-commons/issues/6462) already allows residuals and growing constants in a sequence of local inverse certificates. The new input here is an explicit sufficient condition in terms of zero-energy transfer products, the associated tapered string construction and a rate for the physical dilation without a fast-ancilla limit. [#10497](https://github.com/OpenRSI-Foundation/physics-commons/issues/10497) and [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16960) study exchange/reset obstructions. In this example the exact inverse diverges even in operator norm. The certificate works on the physical expanded simulator by truncating the zero-frequency response.
