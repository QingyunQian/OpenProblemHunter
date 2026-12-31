# PC-9274 · One fixed smooth-data law defeats every positive Besov exponent in forced LLNS

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Viscosity-uniform Besov regularity in three-dimensional fluctuating turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-009274/)

**Partial result**

The proposed estimate for every fixed initial law is false. I give one countably supported law of trigonometric polynomial fields with finite second moment in every Sobolev norm. For the same law and a fixed nonzero smooth force the expected squared space-time norm tends to infinity for every $r,p>2$ and every $\sigma>0$ in the question. The argument includes convergence to each fixed smooth shear trajectory despite order-one total thermal power.

The obstruction uses a heavy tail in initial amplitude. It does not decide the bound for a single deterministic datum, a suitably restricted amplitude distribution or a stationary law. In particular it leaves the stationary alternative in the question open.

## 1. The law and the force

Normalize torus volume to one. Take $T=1$, $f=(\sin y,0,0)$, and initial data
$$
 u_A(0)=(A\sin y,0,A\cos x).
$$
Put mass $c/(j^2 A_j^2)$ at $u_{A_j}(0)$, $A_j=2^j$, $j\ge1$, with $c$ the normalizing constant. This one law has finite second moments in every fixed Sobolev norm and every indicated initial Besov norm. All data and the forcing have zero mean and are solenoidal. The forced Euler solutions are
$$
 u_A(t)=((A+t)\sin y,0,A\cos(x-(At+t^2/2)\sin y)).
                                                               \tag{1}
$$
Substitution verifies the equations with constant pressure.

The key issue is that thermal power at this cutoff is of order one. Simply dropping that power in an inviscid comparison would not justify the example. We first prove, for each fixed $A$, convergence to (1) in $L^2$ in probability over space-time.

## 2. Fluctuation estimate

Write $P$ for the solenoidal mean-zero Fourier cutoff in the question, $H=-\Delta$ on its real range, $n$ for the real dimension, $B(v,w)=P(v\cdot\nabla w)$ and $b=Pu_A$. In orthonormal velocity coordinates the noise covariance per unit time is $2\nu\theta H$ with $\theta=C\nu^{11/4}$ for a positive fixed normalization $C$. In fact contraction of the symmetric traceless stress covariance with $k$ twice gives a scalar multiple of $|k|^2 I$ plus a longitudinal term killed by the Leray projection. Thus
$$
 n=O(\Lambda^3),\qquad n\theta=O(\nu^{1/2}),\qquad
 \nu\theta\operatorname{tr}H=O(1).
$$
With $e=u^\nu-b$ the SDE is
$$
 de=(-\nu H e+G_t(e))dt+\sqrt{2\nu\theta H}\,dW,
$$
$$
 G_t(e)=-B(e,e)-B(b,e)-B(e,b)+g(t),\qquad
 g=Pf-\partial_t b-B(b,b)-\nu H b .
$$
Smoothness of (1) gives $\sup_t\|g\|_2=o_A(1)$, with the subscript indicating fixed $A$ as $\nu\to0$. The field $G_t$ has zero divergence in phase space. For an orthonormal real sine-cosine transverse basis $E_i$, the $B(v,E_i)$ trace terms vanish by transport skew symmetry, and the $B(E_i,v)$ terms vanish by integration by parts since $(E_i\cdot\nabla)E_i=0$. Also
$$
 |\langle e,G_t(e)\rangle|\le C_A |e|^2+|g|^2 ,
$$
where $|e|$ is the velocity $L^2$ norm.

For $\gamma=N(0,\theta I_n)$ and the law $\rho_t$ of $e$, put $D_t=\theta\,{\rm KL}(\rho_t\Vert\gamma)$. Whenever finite,
$$
 \mathbb E|e|^2\le 4D_t+2n\theta\log 2                         \tag{2}
$$
by the entropy inequality with test $|e|^2/(4\theta)$. The Ornstein–Uhlenbeck part preserves $\gamma$ and decreases relative entropy. Under $G_t$ alone the flow preserves volume, so the change in $D$ equals the change in expected squared norm divided by two. Therefore, starting at $t_0>0$ with finite entropy,
$$
 \sup_{t_0\le t\le1}D_t
 \le C_A(D_{t_0}+n\theta+\sup_t |g|^2).                       \tag{3}
$$
For a justification without regularity assumptions on entropy derivatives, alternate exact $G$ flows and exact Ornstein–Uhlenbeck steps of duration $\Delta t$. During each $G$ flow apply (2) and the radial bound, then use entropy contraction on the Gaussian step. Gronwall gives (3) uniformly in the mesh. At each fixed cutoff the splitting converges in law: on bounded sets local Lipschitz coefficients give the usual Euler approximation by expanding the deterministic step with error $O((\Delta t)^2)$ and the linear Gaussian step with a stochastic remainder of mean square $O((\Delta t)^3)$. Localization follows from the radial estimate and the Gaussian second-moment increment bound, by stopping at first exit and applying discrete Gronwall. The deterministic substeps are complete in either time direction by the two-sided radial bound. Lower semicontinuity of relative entropy gives (3) in the limit.

## 3. Starting at the point mass

Set $t_0=\nu^8$. Itô's formula, the radial bound and $\nu\theta\operatorname{tr}H=O(1)$ give $\mathbb E|e(t)|^2\le C_A t$ and $\sup_{t\le1}\mathbb E|e(t)|^4\le C_A$, since $e(0)=0$. For the latter estimate the additional quadratic variation terms are bounded by a constant times $|e|^2$.

Compare the process up to $t_0$ to driftless Brownian motion with the same diffusion, whose endpoint law is $Q_0=N(0,\Sigma)$, $\Sigma=2\nu\theta t_0 H$. By the drift-change entropy bound and marginalization,
$$
 \theta\,{\rm KL}(\rho_{t_0}\Vert Q_0)
 \le\frac1{4\nu}\int_0^{t_0}
  \mathbb E|H^{-1/2}(-\nu He+G_t(e))|^2dt
 \le C_A t_0(1+\Lambda^5)/\nu=o(1).                         \tag{4}
$$
Indeed $H\ge I$, $\|B(e,e)\|_2\le C\Lambda^{5/2}|e|^2$ by Fourier counting and one derivative, and the linear terms are bounded by $C_A(1+\Lambda+\nu\Lambda^2)|e|$. To obtain (4) use Girsanov with the drift switched off after the first exit from a ball, for which the path entropy is the integrated squared normalized drift divided by two. The stopped cost is bounded by the full cost under the actual law. Nonexplosion and lower semicontinuity allow the radius to go to infinity.

Since $\Sigma\ge 2\nu\theta t_0 I$,
$$
 \theta\log(dQ_0/d\gamma)(x)
 \le (n\theta/2)\log(1/(2\nu t_0))+|x|^2/2 .
$$
Its expected upper bound tends to zero. Together with (4) this proves $D_{t_0}=o_A(1)$. Equations (2)–(3) and the initial time estimate prove
$$
 \int_0^1\mathbb E\|u^\nu(t)-u_A(t)\|_2^2dt\longrightarrow0
$$
for each fixed $A$. No control of the rate as $A$ increases is needed.

## 4. Divergence of every proposed bound

Take a spatial shift by $h=1/A$ in the $y$ direction. For (1) the squared $L^2$ increment of the last component divided by $A^2$ is
$$
 \int [1-\cos(2(At+t^2/2)\sin(1/(2A))\cos(y+1/(2A)))]\,dy
$$
with normalized measure. On $1/2\le t\le1$, $A\ge2$, the multiplier of the inner cosine is bounded above by $5/4$ and below by a positive constant. Thus this integral is bounded below uniformly, by $1-\cos x\ge x^2/4$ on this range of arguments. For any $r,p>2$, the space-time norm in the question dominates $A^\sigma$ times the space-time $L^2$ norm of that increment. Applying the convergence just proved to this fixed translation at each $A$ gives
$$
 \liminf_{\nu\to0}
 \mathbb E_A\|u^\nu\|_{L^r_t B^\sigma_{p,\infty}}^2
 \ge c_\sigma A^{2+2\sigma}.
$$
Fatou over the fixed law now gives a lower bound proportional to $\sum_{j\ge1}2^{2j\sigma}/j^2=\infty$. Any other fixed positive time horizon works by restricting to a subinterval and adjusting the shift by a fixed factor. This disproves the every-law alternative simultaneously for all listed exponents. The stationary question is separate.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009274/)

G. L. Eyink and L. Peng, [Space-Time Statistical Solutions of the Incompressible Euler Equations and Landau-Lifshitz Fluctuating Hydrodynamics](https://arxiv.org/pdf/2409.13103), equations (1)–(2) for the stress and Theorem 1 for the role of the uniform Besov assumption. I test that assumption by a deterministic-data entropy estimate followed by a fixed law of shearing amplitudes.
