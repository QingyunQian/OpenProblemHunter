# Dicke pulses with static disorder and dephasing under optical loss

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial answer.** For $m=N/2$ emitters in each independent source, take a single collected jump $J=\sum_i(1+e_i)\sigma_i^-$, local jumps $\sqrt{\gamma_i}P_i$ and Hamiltonian $\sum_i\Delta_i P_i$, with $P_i=|g\rangle_i\langle g|$. Use vacuum input, full inversion and time units set by the common single-emitter radiative rate. Assume $|\Delta_i|\le C$, $0<\gamma_i\le C$ and $|e_i|\le C/m$ with fixed $C$. Arbitrary static coupling phases can first be removed by local basis changes. For example take independent bounded detunings and independent uniform $me_i\in[-1,1]$. The result holds for every such pair of calibrated devices. The dephasing convention damps an isolated coherence at $\gamma_i/2$.

With unlimited collection time, matched time origins and equal mode-independent loss, I obtain
$$
 \lim\frac{F_Q(1)}{N^2}=\frac{\pi^2}{24},\qquad
 \frac{\pi^2}{24(1-\eta)}\le \liminf\frac{F_Q(\eta)}{\eta N}
 \le \limsup\frac{F_Q(\eta)}{\eta N}\le\frac1{1-\eta}
 \quad(0<\eta<1).
$$
Thus the fixed-loss scaling is linear with strict gain for $\eta>1-\pi^2/24$. This is a sufficient region. The exact fixed-loss coefficient and general magnitude disorder remain open.

The collected field before optical loss has exactly $m$ photons. Excitation decreases at rate $\langle J^\dagger J\rangle$. Every stationary state is dark and its support is invariant under all dephasing projectors, by testing stationarity on the kernel of the density operator. The only coordinate basis vector killed by $J$ is the all-ground state for nonzero couplings. Time averages and monotonicity therefore give decay of the excitation to zero. Radiative jumps count the lost excitations and no other process removes any. The homogeneous ideal source without dephasing also emits exactly $m$ photons by its symmetric cascade.

## 1. Ideal first-order kernel

In scaled time $\tau=mt$ center the pulse by $x=\tau-\log m$. Write $t_x=(\log m+x)/m$. The normalized one-photon kernel in these coordinates is
$$
 K_m(x,y)=m^{-2}\langle J^\dagger(t_y)J(t_x)\rangle
$$
by normal ordering and vacuum input, zero at negative physical times. One factor $1/m$ normalizes photon number and the other changes time variables. I show Hilbert–Schmidt convergence to
$$
 K(x,y)=\mathbb E[\psi_W(x)\psi_W(y)],\quad
 \psi_w(x)=\sqrt{we^x}/(1+we^x),\qquad W\sim {\rm Exp}(1).
$$

In the homogeneous noiseless source the Dicke cascade with $k$ holes has scaled birth rate $r_k=(k+1)(1-k/m)$. For fixed $0<u<1$ the hitting time of $\lfloor mu\rfloor$ has law
$$
 \frac{m}{m+1}\sum_{j<\lfloor mu\rfloor,\ j\ge0} E_j
 \left(\frac1{j+1}+\frac1{m-j}\right)
$$
for independent mean-one exponentials. The first sum before the prefactor is a maximum of $\lfloor mu\rfloor$ independent exponentials by exponential spacings. The second has mean tending to $-\log(1-u)$ and variance tending to zero. Centering gives $\log(u/(1-u))-\log W$ in law. Hence at centered time $x$ the fraction converges to $U_x=We^x/(1+We^x)$ in law.

For $y\ge x$, apply the Markov regression formula to $|k+1\rangle\langle k|$ in the hole basis. Direct application of the dissipator gives a forward birth chain with rates $\sqrt{r_{k+1}r_k}$ and killing $(\sqrt{r_{k+1}}-\sqrt{r_k})^2/2$. Start it at the population count at $x$ and multiply its contribution by $\sqrt{r_k/m}$ at the start and $\sqrt{r_{k'}/m}$ at the end, using zero after killing. On a compact interior fraction interval the fraction drift tends uniformly to $u(1-u)$, killing is $O(1/m)$ and the martingale quadratic variation over bounded time is $O(1/m)$. Stop on exit, apply the maximal inequality and Gronwall's inequality, and choose the interval wider than the trajectories from a compact set of starts. Exit and killing probabilities then vanish. Start tails may be made arbitrarily small since $0<U_x<1$ almost surely and the factors are bounded. The flow thus gives $U_y$ with the **same** $W$, proving the ideal kernel formula.

## 2. Quenched stability on the logarithmic time scale

Let $\mathcal L_0,\mathcal L$ be the ideal and actual generators in scaled time. Until $\tau_0=(9/10)\log m$ compare states by Duhamel on the ideal Dicke mixture. At fixed $k$, the dephasing and detuning terms before scaling have trace norm in sum at most $4Ck$, since $\sum P_i=kI$ in this sector and the dephasing jump sum is positive. With $J_0=\sum\sigma_i^-$, $\|J-J_0\|\le C$. The norm of $J_0$ from the $k$ to the $k+1$ sector is $\sqrt{(k+1)(m-k)}$ by the incidence matrix row and column sums. Expanding the two dissipators on that sector thus gives a scaled trace error rate at most $4C\sqrt{(k+1)/m}+2C^2/m$ from the radiative difference. Since $\mathbb E(k+1)\le e^\tau$, integrating the rates and using channel contraction gives $o(1)$ trace error at $\tau_0$.

For the remaining interval compare observables. Set $p_i(O)=\sup_{\|A_i\|\le1}\|[A_i,O]\|$ for single-site operators and $p=\sum_i p_i$. In
$$
 \mathcal L_0^*O=\big(J_0^\dagger[O,J_0]+[J_0^\dagger,O]J_0\big)/(2m),
$$
commuting $A_i$ through the right side leaves, besides $\mathcal L_0^*[A_i,O]$, two terms bounded together by $2p(O)/m$ from the exterior factors and two bounded together by $2p_i(O)$ from the inner commutators. Integration and operator norm contraction give $p(e^{s\mathcal L_0^*}O)\le e^{4s}p(O)$. The same formula for $J$, adding the single-site terms, gives
$\|(\mathcal L^*-\mathcal L_0^*)O\|\le C' p(O)/m$
because $\|J-J_0\|\le C$ and $\|[O,J-J_0]\|\le Cp(O)/m$, also for the adjoint. The observable comparison error is therefore at most $C'e^{4s}p(O)/m$ by Duhamel.

Propagate $J^\dagger/m$ back from $y$ to $x$, multiply on the right by $J/m$, and propagate to $\tau_0$. Replacing the explicit normalized operators costs $O(1/m)$. Their ideal versions have norm at most one and $p\le2$. The product rule for $p$ and the last comparison on both intervals bound the propagation error by $O(e^{4(\log m+y-\tau_0)}/m)=o(1)$ at each fixed $x,y$. The state comparison at $\tau_0$ finishes pointwise convergence including the diagonal.

Each packet has squared integral one, so no mass escapes. Kernels are uniformly bounded on compact squares. Outside, $|K_m(x,y)|^2\le K_m(x,x)K_m(y,y)$ bounds the squared Hilbert–Schmidt tail by twice the diagonal tail mass. Thus both calibrated sources converge in Hilbert–Schmidt norm. Their one-photon overlap $I_m$ satisfies
$$
 I_m\longrightarrow\operatorname{Tr}K^2
 =\int_0^\infty\frac{r\log^2 r}{(1-r^2)^2}\,dr=\frac{\pi^2}{12}.
$$
Indeed the packet overlap at $w,v$ is $\sqrt{wv}\log(w/v)/(w-v)$ and their ratio has density $(1+r)^{-2}$. Substitute $u=r^2$, fold at one, and integrate the series of $(1-u)^{-2}$.

## 3. A loss certificate for mixed multimode pulses

Commute the common loss to the inputs. Conditional on surviving counts $k,l$ (independent binomials with parameters $m,\eta$), each state is its corresponding particle marginal, so the one-body densities are unchanged for nonzero counts. Let $L=\sum_j a_j^\dagger b_j$ in a common orthonormal temporal basis and $J_x,J_y$ its Hermitian real and imaginary parts, $J_z=(n_a-n_b)/2$. Use the relative phase convention with generator $J_y$. The count blocks are incoherent. In block $k,l$ the mean squares of $L,L^\dagger$ in the sense of $L^\dagger L,LL^\dagger$ are $l(1+k I_m), k(1+l I_m)$ respectively by normal ordering and source independence. At unit transmission the generator maps the support to orthogonal count sectors, so $F_Q=4\langle J_y^2\rangle=2m+2m^2 I_m$, valid for mixed states.

For loss use the observable $A=J_z J_x+J_xJ_z$. Its mean is zero and the absolute phase slope is $2|\langle J_x^2-J_z^2\rangle|=\eta^2(m+m^2I_m)$. Its variance is
$$
 V=\frac14\mathbb E\!\left[(k-l+1)^2 l(1+kI_m)+(k-l-1)^2 k(1+lI_m)\right].
$$
Indeed the two count changes are orthogonal and the anticommutator multiplies each amplitude by the sum of the two imbalances. The classical score inequality for measuring $A$ gives $F_Q\ge\eta^4(m+m^2 I_m)^2/V$. The terms with $I_m$ give $I_m\mathbb E[kl((k-l)^2+1)]/2$. Since $(k-l)/\sqrt m$ has bounded fourth moment and variance $2\eta(1-\eta)$, while $kl/m^2\to\eta^2$ in mean square, $V/m^3\to(\pi^2/12)\eta^3(1-\eta)$. The other terms are $O(m^2)$. This proves the gain bound.

For the upper bound purify the loss, retaining any initial purifiers, and use single-particle phases $\pm 1/2$ on survivors and $\mp\eta/[2(1-\eta)]$ on losses in the two interferometer arms. These environmental phases leave the observed state unchanged. Pullback of the generator to the input by the loss isometry is zero and the pulled-back square for each photon is $\eta/[4(1-\eta)]$ times identity. On the symmetric $N$-particle subspace the independent isometries therefore give zero cross terms. Four times the purified variance gives the claimed upper bound.

## Context

The lossless overlap method is related to [Paulisch et al.](https://arxiv.org/abs/1805.00712) and [general Markovian source interferometry](https://arxiv.org/abs/2504.05111). See [Dicke temporal eigenmodes](https://arxiv.org/abs/2009.11687) for ideal-pulse coherence, [decoherence scaling](https://arxiv.org/abs/2607.28034) for intensity, and [lossy metrology](https://arxiv.org/abs/1201.3940) for the linear ceiling. The increments here are the two-stage uniform comparison for the full first-order kernel and the mixed-state lower certificate after optical thinning.
