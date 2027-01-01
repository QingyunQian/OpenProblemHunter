# PC-4618 · An interior vorticity test for Eulerian randomness and a dissipation floor at no-slip walls

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Implications between Eulerian spontaneous stochasticity and kinetic-energy dissipation anomalies in 3D turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-004618/)

**Partial result**

In a simply connected vessel, a nondegenerate resolved velocity law is equivalent to randomness on an interior vorticity test and forces order-one dissipation in a layer of thickness ν. For unchanged initial data and nonzero Euler wall trace, integrated dissipation is at least cν^(3/5), even without randomness. An exact channel shear exhibits a weak anomaly without stochastic separation.

A positive liminf gives a positive anomaly on any convergent dissipation subsequence. The proof does not assert existence of a separating stochastic layer or address turbulent regimes after Euler loses regularity. All estimates concern three spatial dimensions.

## What stochastic sheet separation must do

Use outer units, so $\nu=Re^{-1}$. Let $E$ be the smooth impermeable Euler solution on $[0,T]$ in a smooth bounded simply connected three-dimensional vessel. Consider random realizations of no-slip Leray–Hopf solutions $u$ with the same prescribed smooth large-scale force. The initial error satisfies $e_\nu=\mathbb E\|u(0)-E(0)\|_2^2=o(1)$. Take convergence in law of velocity on smooth spacetime tests, with a limiting divergence-free tangent $L^2$ velocity (weak energy-space limits have this property). Define
$$
 D_\delta=\nu\mathbb E\int_0^T\int_{\mathrm{dist}(x,\partial\Omega)<\delta}|\nabla u|^2,\quad D=D_\infty .
$$
The fixed time and volume normalization only change constants.

The limiting law is nondegenerate iff some smooth vector test $\psi$ compactly supported in the spacetime interior gives a nonconstant limit of $\langle\operatorname{curl}u,\psi\rangle$. Indeed curl is tested by velocity against $\operatorname{curl}\psi$. Conversely a countable separating family of curl tests determines velocity, since a curl-free divergence-free tangent difference is the gradient of a harmonic function with homogeneous Neumann data, hence zero. In a multiply connected domain one must additionally test harmonic components.

In particular, if the limiting interior vorticity consists of a deterministic background and random sheets, the criterion is randomness of the **signed vector distribution** that survives on at least one interior test. Independent copies differing on an interior patch with positive probability suffice. Random movement confined to shrinking wall strips with a deterministic interior distribution, or paired sheets that cancel distributionally, cannot by itself cause resolved spacetime randomness under these assumptions.

### Quantifying the wall implication

For any sufficiently small $\delta$ the Kato comparison gives
$$
 V=\mathbb E\operatorname*{ess\,sup}_{t\le T}\|u(t)-E(t)\|_2^2
 \le C\left[e_\nu+\delta+\nu+
 \sqrt{(\nu/\delta)D_\delta}+(\delta/\nu)D_\delta\right]. \tag{1}
$$
Here are details for the dependence on $\delta$. In the collar write $s$ for inward distance, $N=\nabla s$ and extend the tangential Euler trace $b$ constantly along normals. With a smooth cutoff $\chi$ equal to one near zero and supported in $[0,1)$ use
$$
 w_i=\partial_j[s\chi(s/\delta)(b_iN_j-N_i b_j)] .
$$
This is solenoidal, equals $E$ on the wall, and has $\|w\|_2+\|\partial_t w\|_2\le C\sqrt\delta$, $\|w\|_\infty+\delta\|\nabla w\|_\infty\le C$. Subtract the cross term obtained by testing with $E-w$ from the two energy balances. The Euler transport remainder is bounded by $C\int_0^t\|u-E\|_2^2$ and $\nu\int\nabla u:\nabla E$ costs half the viscous term plus $C\nu$. Endpoint pairings with $w$ cost an arbitrarily small fraction of the squared error plus $C\delta$, by splitting $u=E+(u-E)$ and using the collar volume. Time derivative pairings obey the same integrated estimate. The force pairing with $w$ is $O(\delta)$. Cauchy–Schwarz gives the square-root term for $\nu\int\nabla u:\nabla w$. Finally
$$
\left|\int_0^t\!\int u_i u_j\partial_j w_i\right|
 \le C\delta^{-1}\int_0^t\!\int_{s<\delta}|u|^2
 \le C\delta\int_0^T\!\int_{s<\delta}|\nabla u|^2
$$
by no slip. Apply Gronwall pathwise, average, and use Jensen's inequality. This proves (1).

Suppose the limiting interior test has variance $\sigma^2>0$. Lower semicontinuity for its squared deviation from the Euler test gives
$$
 \sigma^2\le T\|\operatorname{curl}\psi\|_{L^2_{t,x}}^2\liminf V.
$$
With $\delta=\nu$, (1) implies $\liminf D_\nu\ge c_\psi\min(\sigma^4,\sigma^2)>0$. Therefore every convergent dissipation subsequence has a strong anomaly. In a periodic box the same relative energy proof with $w=0$ gives $V+D\le C(e_\nu+\nu)$, excluding such randomness there in this regime.

### A separate lower bound even for deterministic flow

Suppose $\|E\|_{L^2((0,T)\times\partial\Omega)}>0$ and $e_\nu=O(\nu^{2/5})$, as for unchanged data. Then
$$
 D\ge c\nu^{3/5}. \tag{2}
$$
Indeed the multiplicative trace inequality for $u-E$, integrated in time and probability, gives $0<c_E\le C\sqrt{V}\sqrt{V+1+D/\nu}$. If $D=o(\nu^{3/5})$ along a subsequence, take $\delta=\nu^{4/5}$ in (1). The square-root term and last term are each $o(\nu^{2/5})$, so $V=O(\nu^{2/5})$ and the trace bound is impossible. This excludes every subsequence with ratio tending to zero. In particular if dissipation vanishes, it is nevertheless anomalous in the weak sense of the question.

### The weak converse fails for smooth fixed data

In the periodic channel $\mathbb T^2\times(0,\pi)$ start from rest with constant unit tangential force. The exact velocity is $(v(z,t),0,0)$ with $v_t-\nu v_{zz}=1$ and homogeneous Dirichlet data. For positive odd $m$ the sine coefficients are $4(1-e^{-\nu m^2t})/(\pi m\,\nu m^2)$. With height average,
$$
\nu\int_0^T \overline{|v_z|^2}\,dt
 \sim \sqrt\nu\,\frac{4}{\pi^2}\int_0^\infty\!\!\int_0^T
 \frac{(1-e^{-s^2t})^2}{s^4}\,dt\,ds .
$$
This follows by Parseval and the odd mesh $s=m\sqrt\nu$ of spacing $2\sqrt\nu$, with integrable bound $\min(T^2,s^{-4})$ on the integrand. The coefficient is finite and positive. Velocity converges to $t$ in spacetime $L^2$ by dominated convergence on modes. Even an added bounded random sign times $\nu\sin z$ in the initial shear gives the same limit and leading dissipation, since the added mode decays by $e^{-\nu t}$ and has integrated dissipation $O(\nu^3)$. There is no separating random sheet.

The wall test is conditional on a smooth comparison Euler solution. It leaves the formation of macroscopic stochastic sheets, a general converse for strong anomalies, and rough Euler or long-time limits unresolved.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004618/)

[Official PC-004618](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/230.json) · [Timing correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3623) · [Kelliher on Kato’s conditions](https://math.ucr.edu/~kelliher/papers/KatosVorticity.pdf) · [Posed context](https://arxiv.org/abs/2512.24469) · [Two-dimensional wall simulations](https://arxiv.org/abs/2611.15239)

## Prior work on this problem

Kato’s wall criterion already implies convergence if wall dissipation vanishes. I quantify a random interior-sheet implication and use a thicker corrector and the trace inequality to obtain a separate power-law floor. The finite-window normalization follows the corrected problem after challenge #3623. I found no matching solution issue.
