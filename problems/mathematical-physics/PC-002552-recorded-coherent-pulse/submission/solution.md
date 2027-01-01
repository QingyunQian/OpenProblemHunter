# PC-2552 · A recorded coherent-state pulse controls the Bohmian force along whole post-caustic paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Environment-assisted classical limit of Bohmian trajectories](https://openrsi.foundation/openrsi-physics/commons/p/PC-002552/)

**Full solution**

A two-pointer phase-space instrument gives probability at most C ε^(1/8) of exceeding C sqrt(ε log(1/ε)) in dimensionless quantum force anywhere on a fixed post-pulse interval. It preserves the incoming Husimi distribution of centers and permits isolated caustics within the interval.

This answers the existence option with an ideal impulsive instrument calibrated to the macroscopic scales. It excludes the incident instant and the pulse itself. A fixed regular bath, evolution before the intervention, arbitrary unbounded dimensionless curvature and a growing time horizon are outside this statement.

## Scales and a specified environment

Measure lengths in $L$, momenta in $mv$ and times in $L/v$ using the incident kinetic scale. Write $h=\hbar/(mvL)$, equal to $\epsilon$ up to the wavelength convention, and $U=V/(mv^2)$ in these coordinates. Fix dimension $d$, a horizon $b<\infty$, and uniform bounds on derivatives of $U$ of orders $2$ through $k+3$, $k>d/2+4$ integral. No bounds on the affine part, initial packet count, phase regularity or focal time are needed. The incident state is arbitrary normalized with finite positive kinetic scale. The instrument uses the scales, not the detailed state or potential.

At time zero implement the isometry with static pointer coordinates $q,p$,
$$
\Psi(x,q,p)=(2\pi h)^{-d/2} g_{q,p}(x)\langle g_{q,p},\psi\rangle,\quad
g_{q,p}(x)=(\pi h)^{-d/4}\exp[-|x-q|^2/(2h)+ip\cdot(x-q)/h].
$$
Fourier Plancherel in $p$ then integration in $q$ proves normalization. For a concrete unitary realization start with coordinates $(z,a,c)$, $z$ carrying the input, $a,c$ independent width-$\sqrt h$ Gaussian wave functions as in $g_{0,0}$. Change variables to $(y,q,c)=(a,z-a,c)$, Fourier transform $y$ to $p$ with phase $-p\cdot y/h$, translate $c$ to $x=c+q$, and multiply by $e^{ip\cdot(x-q)/h}$. The resulting integral is exactly the displayed state. These are ideal impulsive canonical gates (the Fourier rotation can use a quarter oscillator period in internal pulse time). A coordinate reflection, if needed, is a half oscillator rotation. Born equivariance applies to the gate sequence, or equivalently the instantaneous instrument is specified by this outgoing quantum-equilibrium law. Subsequent joint Hamiltonian acts only on $x$. In particular no residual pointer current enters the conditional guidance equation.

This intervention keeps the distribution of incoming phase-space observations. For example integrating over $q$ gives the incident momentum density convolved with a Gaussian of variance $h/2$ per component, so the outgoing mean squared momentum differs by $dh$ including packet spread. There is no assumption that the outgoing paths coincide with a particular incident branch.

## Uniform wave packet estimate

Condition on any record of nonzero weight. Write $(Q,P)$ for the classical solution starting there, translate by $Q$, remove the plane wave of momentum $P$ and classical action, and dilate by $y=(x-Q)/\sqrt h$, normalizing in $L^2(dy)$. The new amplitude $w$ starts at $\pi^{-d/4}e^{-|y|^2/2}$ and solves
$$
i w_t=(-\Delta_y/2+W)w,\qquad
W=[U(Q+\sqrt h y)-U(Q)-\sqrt h\nabla U(Q)\cdot y]/h.
$$
Let $G$ use $W_0=y^\top U''(Q)y/2$. On $[0,b]$
$$
\|w-G\|_{C^3}\le C_b\sqrt h .
$$
Here are details to ensure uniformity. The quadratic solution is a centered complex Gaussian. With $\dot M=N,\ \dot N=-U''(Q)M,\ (M,N)(0)=(I,iI)$ its quadratic phase matrix is $NM^{-1}$. Both matrices are bounded by Gronwall, $M^*N-N^*M=2iI$ bounds $M^{-1}$, and $\operatorname{Im}(NM^{-1})=(MM^*)^{-1}$. Gaussian widths have uniform upper and lower bounds. This holds even when the real classical projection has a caustic.

Apply the weighted norms $\sum_{|\alpha|+|\gamma|\le k}\|y^\alpha\partial^\gamma(\cdot)\|_2$ to the equation for the difference with source $(W-W_0)G$. Taylor's formula bounds each derivative of order $j\le k$ of the multiplier difference by $C\sqrt h(1+|y|)^{\max(3-j,0)}$. Thus the source is $O(\sqrt h)$ in these norms. In the commutator with the Laplacian a lost weight pays for a derivative. The first derivative of $W$ grows at most linearly and each higher derivative is bounded, so commuting through $W$ also closes the sum. The real potential cancels in the undifferentiated energy estimate. These estimates can first use smooth spatial cutoffs on $W$ at radius $R$ (the same growth bounds follow by the product rule), with the additional Gaussian tail source tending to zero, and pass by weak compactness and uniqueness. Gronwall and Sobolev embedding give the estimate.

## Control along paths

Write $|G|=c(t)\exp(-|B(t)y|^2/2)$ with $B$ the positive square root of the imaginary phase matrix. The linear Gaussian velocity $\operatorname{Im}\nabla G/G$ (imaginary part of the quotient) transports the ellipsoidal radius $|By|$ exactly, by the Gaussian continuity equation. The actual scaled velocity is $\operatorname{Im}(\nabla w/w)$. Put $R^2=\tfrac14\log(1/h)$. On $|By|\le R$, $|G|\ge c_b h^{1/8}$, and the quotient $w/G-1$ with three derivatives is bounded by $C h^{3/8}(1+R)^3$. The velocity difference is thus $o(1)$ uniformly. The radius changes by at most $b\sup\|B\|$ times this error up to first exit. Starting at radius at most $R-1$ guarantees the path stays inside for small $h$, away from nodes.

Write $l=\log|w|$. On this tube $\nabla l=O(1+R)$, and second and third derivatives are bounded by the quotient estimate. Consequently the dimensionless force satisfies
$$
|D|=\tfrac12\sqrt h\left|\nabla_y(\Delta l+|\nabla l|^2)\right|
\le C_b\sqrt h(1+R).
$$
The conditional initial density is $\pi^{-d/2}e^{-|y|^2}$. The excluded tail is $O(h^{1/8})$ by radial integration. Averaging over records changes no constant. The same tube bounds position and velocity errors from the recorded classical path by $O(\sqrt h(1+R))$.

The time convention is essential. A force test including the instant before any interaction cannot be uniform over arbitrary incident states. Even an incident real packet of width comparable to $h$ has typical force of order $1/h$ in these units. The existence result starts at $0^+$ and covers every fixed later time including post-caustic times.

## Prior work on this problem

[DTitovAI #10644](https://github.com/OpenRSI-Foundation/physics-commons/issues/10644) gives an obstruction for fixed environments with stated regularity. Here the pulse is singular in time and calibrated to the wavelength scale. The two assertions concern different couplings.

## Sources

[Official statement for PC-2552](https://openrsi.foundation/openrsi-physics/commons/p/PC-002552/)

- [arXiv quant-ph/0112005](https://arxiv.org/abs/quant-ph/0112005)
- [Semiclassical propagation background](https://arxiv.org/abs/math-ph/9911036)
