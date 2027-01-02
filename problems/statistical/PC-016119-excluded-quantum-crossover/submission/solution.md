# From a continuum of velocities to a single heat field in a quantum file

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Microscopic specification

Start with nearest-neighbor hopping of strength $J>0$ subject to exclusion of adjacent occupied sites. Use open ends. In the sector with $N$ particles, write every configuration as a concatenation of empty blocks 0 and occupied blocks 10. Require a final empty site if a particle would otherwise terminate the chain. With $M$ blocks its physical length is $M+N$. Swapping 10 with a neighboring 0 moves a particle by one site exactly when allowed. Deleting the attached vacancy therefore maps the Hamiltonian to the free XX hopping matrix $h$ on $M$ sites, second quantized. The physical density and the current through a fixed physical cut are nonlinear rank observables. The unperturbed integrable occupations have a continuum of velocities in the infinite system.

The weak spatially homogeneous perturbation in this example is stochastic. In block coordinates add to the Hamiltonian increment $g\sum_j n_j\circ dW_j$, in Stratonovich convention, where
$$
\mathbb E\,dW_i dW_j=C_{ij}dt,\quad
C_{ij}=\delta_{ij}+\alpha\,{\bf1}_{|i-j|=1},\qquad |\alpha|<1/2 .
$$
Here $n_j$ is block occupation. Equivalently a physical particle of rank $i$ at $x_i$ sees noise at $x_i-i+1$. The law is homogeneous in the bulk. The perturbation is nonlocal in physical site variables. It is a genuine unitary Hamiltonian evolution for each noise realization. Write $\gamma=g^2$. Any common conserved operator in a number sector commutes with each occupation since the noise covariance is positive definite. It is diagonal and, by hopping connectivity, constant. Thus the surviving density is number. The perturbation breaks conservation of the other quasiparticle charges although a quadratic representation remains available.

Use the tracial state within each sector with sector weights from independent block filling $0<p<1$. Equivalently this is the product quasi-free state with one-particle covariance $pI$. It is invariant for each realization. The physical mean filling is $\rho=p/b$, $b=1+p$, and the compressibility per physical site is $\chi=p(1-p)/b^3$. The sector-dependent length is a boundary convention. All observations are in the bulk.

## Joint limit

Let $L\to\infty$, $g\to0$. Take finitely many physical cuts near $x_0=\lfloor bM/2\rfloor$ at offsets $\lfloor LX\rfloor$ and times $t_L\tau$. Choose $M$ with $L+t_L\ll M\ll L^2$, possible in both regimes below. Let $H(x,t)$ count physical particles through site $x$ from the left. Form centered differences of $H$ at any of these points, divided by $\sqrt L$. Equal-time differences are density counts. Minus a temporal difference at a fixed cut is the integrated current by number conservation. The limiting field is specified up to an additive constant. The joint characteristic functions of linear combinations converge to those of a classical centered Gaussian with stationary increments and variogram
$$
\mathcal V(X,\tau)=\chi\,\mathbb E|X-b Z_{|\tau|}| .
\tag{1}
$$
Polarization gives all covariances. This is a statement for the Heisenberg observables, with a common realization of the Hamiltonian noise. It does not insert intermediate projective measurements.

* If $t_L=L$ and $\gamma L\to\lambda<\infty$, then $Z_\tau=\int_0^\tau 2J\sin P_s\,ds$. The momentum starts uniform on the circle and jumps at rate $\lambda$ by angles with density $(1+2\alpha\cos u)/(2\pi)$. This includes pure ballistic motion at $\lambda=0$.
* If $\gamma L\to\infty$ and $t_L=\gamma L^2$, then $Z_\tau$ is centered Gaussian of variance $4J^2\tau/(1-\alpha)$. The density covariance is the heat kernel times $\chi$, with physical scaled diffusivity $2J^2 b^2/(1-\alpha)$. In microscopic units divide this diffusivity by $\gamma$. In particular the current variance crosses from linear growth in ballistic time to square-root growth in diffusive time.

The second case is the stationary Gaussian fluctuating heat equation for the density, since taking two spatial derivatives of (1) gives its two-point kernel (with the usual factor $1/2$). At a kinetic scale the momentum is still needed for a Markov description.

## Proof

### 1. Physical cuts

For block occupations $\eta_j$, let $N_m=\sum_{j\le m}\eta_j$ and $m$ be the largest index with $m+N_m\le x$. Then $H(x)=x-m$ since any partial next block contains one particle. If $u=\lfloor x/b\rfloor$,
$$
H(x)-\rho x=b^{-1}(N_u-pu)+o_{L^2}(\sqrt L).
\tag{2}
$$
Indeed $bH-x=N_m-pm+O(1)$. The inverse index differs from $u$ by $O(\sqrt M)$ in every fixed moment after scaling by $\sqrt M$, with sub-Gaussian tails by Hoeffding applied at $u\pm h$. The centered Bernoulli sums in a window of length $h$ to either side of $u$ have fourth moment of their maximum bounded by $C h^2$ by the martingale maximal inequality. Use windows of size $2^k\lceil\sqrt M\rceil$ and Cauchy–Schwarz on the successive tail events. This bounds the squared error by $O(\sqrt M)=o(L)$. At every time this diagonal estimate holds in the state's Hilbert-space norm by unitary invariance. For characteristic functions Duhamel's formula and traciality on number sectors bound the error by the same normalized root mean square. This estimate needs no independence between times.

### 2. Exact average propagator

For single-particle evolution $U_t$, set $P_t(j)=\mathbb E |(U_t)_{j0}|^2$ on the infinite block lattice. The averaged density matrix has Hamiltonian commutator and damping $-\gamma(1-C_{ij})A_{ij}$. In Fourier variables at momenta $p\pm k/2$ the commutator multiplies by the energy difference $4J\sin(k/2)\sin p$ times a signed $i$, while damping is a simultaneous shift of both momenta with the angle law above, at rate $\gamma$. Therefore
$$
\widehat P_t(k)=
\mathbb E\exp\left(i\,2\sin(k/2)\int_0^t 2J\sin P_s\,ds\right)
\tag{3}
$$
with rate $\gamma$ in microscopic time. A sign reversal has no effect by symmetry. This follows either from conditioning on jumps or solving the linear evolution with constant initial condition. The diagonal of a propagated cut is given by convolution with this kernel. The infinite-chain replacement at a bulk cut is valid even conditionally on noise. In the diagonal-noise interaction picture hops have absolute value $J$. The Dyson tail for distance $d$ is bounded by $\sum_{n\ge d}(2Jt)^n/n!$. Only paths crossing a cut contribute to differences of cut projections, so edges at distance of order $M\gg L+t_L$ have vanishing effect.

Equation (3) at $k/L$ immediately gives the first limit. For the second, in rate-one time the velocity $v(P)=2J\sin P$ has generator eigenvalue $-(1-\alpha)$. The additive-functional martingale has bounded corrector $v/(1-\alpha)$ and bracket rate in stationarity $2\langle v^2\rangle/(1-\alpha)=4J^2/(1-\alpha)$. The jump process has a positive spectral gap, so the bracket divided by time converges in probability to that constant. At microscopic time $\gamma L^2\tau$ the rate-one duration is $(\gamma L)^2\tau$ and the normalization for the integral is $\gamma L$. The martingale central limit theorem gives the second limit. In both cases second moments of the rescaled lattice displacement are bounded by differentiating (3) and using $\langle v_0 v_s\rangle=2J^2 e^{-\gamma(1-\alpha)s}$. This justifies absolute first moments in (1).

### 3. A covariance concentration step

Averaging a quantum two-point function is insufficient to establish a Gaussian limit. Conditional on noise, a block count at cut $u$ and time $t$ has one-body projector $U_t^*P_uU_t$, with $P_u$ now denoting the left-cut projection. For two such projectors the trace of their product reduces by unitarity to $\operatorname{Tr}(A U^* B U)$ with deterministic cut projections $A,B$ and an increment of duration $T$.

Let $B_s$ evolve by the averaged Heisenberg semigroup from $B$. The conditional expectation martingale of the product trace at intermediate time $w$ is $\operatorname{Tr}(U_w A U_w^* B_{T-w})$. Its instantaneous bracket is bounded by
$$
\gamma\|C\|_{\rm op}
\sum_j |[B_{T-w},U_w A U_w^*]_{jj}|^2
\le 4\gamma\|C\|_{\rm op}\|(B_{T-w})_{\rm off}\|_{\rm HS}^2.
$$
The diagonal part of $B_s$ has no effect on a diagonal commutator entry. The dissipation identity
$$
-\frac{d}{ds}\|B_s\|_{\rm HS}^2
=2\gamma\sum_{i\ne j}(1-C_{ij})|(B_s)_{ij}|^2
\ge2\gamma(1-|\alpha|)\|(B_s)_{\rm off}\|_{\rm HS}^2
$$
bounds the integrated bracket by $O(M)$ uniformly in duration. Consequently the trace divided by $L$ concentrates since $M=o(L^2)$. At zero noise it is deterministic. This is why no extra classical mixture of covariances survives.

For two cut projectors $A_t,B_s$, their mean squared trace distance $\mathbb E\operatorname{Tr}(A_t-B_s)^2$ equals the sum over transitions between opposite sides of the respective cuts, in both directions. At fixed displacement $j$ the number of mismatches is $|u-v-j|$ up to the sign convention for $j$. Thus after division by $L$ the limit is $\mathbb E|X/b-Z_{|\tau|}|$ for separation $(X,\tau)$. Equation (2) supplies $b^{-2}$, and the quasi-free covariance supplies $p(1-p)$. This proves (1) at second order, with the conditional covariance concentrated.

### 4. All linear combinations

Take any fixed linear combination of differences of the one-body projections, called $D$. Its operator norm is bounded, and $\operatorname{Tr}D^2=O_{\mathbb P}(L)$ with a deterministic limit after division by $L$, by the preceding polarization. Diagonalizing $D$ in the conditional product state gives the centered log characteristic function of its second quantization divided by $\sqrt L$ as
$$
-\frac{p(1-p)}{2L}\operatorname{Tr}D^2+
O\!\left(\frac{\|D\|_{\rm op}\operatorname{Tr}D^2}{L^{3/2}}\right).
$$
Indeed the eigenmodes have independent Bernoulli occupations. The remainder vanishes in probability and the characteristic functions have modulus at most one, permitting the final average. This proves the stated Gaussian field limit. Even ordered products of the corresponding exponentials have the same limit. The commutator of the normalized second quantizations has zero mean and root mean square bounded by a constant times $\|[D_1,D_2]\|_{\rm HS}/L=O_{\mathbb P}(L^{-1/2})$ for fixed differences. The product formula with integrated commutator error in the tracial norm then suffices.

## What is universal here?

The physical relaxation length is of order $2J b/[\gamma(1-\alpha)]$. Beyond it the equilibrium field is fixed by compressibility and diffusivity. Shorter-scale responses depend on the complete jump generator. For instance keep $\lambda(1-\alpha)$ fixed. The second velocity harmonic still decays at rate $\lambda$. In the ordered four-velocity expectation with consecutive gaps $u,v,w$, the result is
$$
(2J)^4 e^{-\lambda(1-\alpha)(u+w)}
\left(\tfrac14+\tfrac18 e^{-\lambda v}\right).
$$
Condition on the middle two momenta and use $\sin^2 p=(1-\cos2p)/2$. Integrating over the four times proves a difference in the displacement fourth moment at fixed velocity autocorrelation. The finite-wavelength density response therefore detects the perturbation. For example compare $\alpha=0$ and $1/3$ with the second jump rate multiplied by $3/2$.

For uniform jumps, renewing at the first jump in the kinetic limit gives the Laplace transform of the density propagator at physical Fourier wave number $k$,
$$
\left[\sqrt{(z+\lambda)^2+(2J b k)^2}-\lambda\right]^{-1}.
$$
The free-flight transform follows by averaging over a uniform momentum. The isolated diffusive pole at $-\lambda+\sqrt{\lambda^2-(2J b k)^2}$ reaches the angular continuum at $|2J b k|=\lambda$. The finite-time propagator remains analytic by the convergent jump expansion. This spectral change does not imply a finite-time dynamical phase transition.

The equilibrium fluctuation problem here has no shock sector. In the smooth kinetic description the squeezed occupations stream with bounded fixed velocities and a linear mixing operator. The physical length element is $(1+p(z,t))dz$ with $0\le p(z,t)\le1$, so its coordinate transformation cannot fold. No extension to genuinely nonlinear shock-forming perturbations is asserted.

[Exclusion mappings](https://arxiv.org/abs/0907.4228), [dephased-chain propagators](https://arxiv.org/abs/2501.13560), [kinetic crossover models](https://arxiv.org/abs/2603.02158) and [the classical vanishing-rate example](https://github.com/OpenRSI-Foundation/physics-commons/issues/8759) provide context. The new calculation combines physical-cut inversion with concentration before the quantum fluctuation limit. [The finite test](../kicks.py) checks (3) directly using a matrix Liouvillian and separately checks the uniform angular resolvent.
