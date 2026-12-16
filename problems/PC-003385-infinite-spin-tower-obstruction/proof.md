# PC-003385 · A higher-point obstruction for two infinite spin towers

## 1. Result and scope

For $c>0$, $m>0$, $s+t+u=0$ consider
$$
A_{su}=\frac{cm^4}{(m^2-s)(m^2-u)},\qquad
A_{stu}=\frac{cm^6}{(m^2-s)(m^2-t)(m^2-u)}.
$$
We address the [problem's](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3385) alternative of deriving an obstruction under specified physical assumptions.

* In a mixed five-point tree a massless exchange forces a nonzero overlapping residue. This fixes a potential pole in the decay angle of a massive pair. The continuation in §5.1 proves that it survives at generic energies, including in three spacetime dimensions.
* Square summability of production amplitudes would force a holomorphic strip in that angle. The pole lies inside the strip at generic $s>(2\sqrt2-1)m^2$, contradicting a finite inclusive two-body cut. The proof uses inverse spin weights. Ordinary square integrability alone gives no such contradiction on the short interval below $2m^2$. At $2m^2$ we require a surviving angular pole. No conclusion is drawn at the lower threshold.
* Separately, the leading two-scalar contribution to $m_J\Gamma_J$ in the four-dimensional identical channel, for an isolated state carrying the pole, is $cm^2 Q_J(3)/(24\pi)$ for even $J$. This lower bound on the total decreases as $J^{-1/2}(3-\sqrt8)^J$.

Thus a stable unitary completion **with the perturbative expansion below** is obstructed. Reorganizing the spectrum, treating the tower solely as unstable resonances outside the perturbative state sum, or abandoning the specified analyticity or channel hypotheses could evade the argument. The loop examples in §7 are separate diagnostics and supply no independent exclusion.

## 2. Assumptions

**A1. Physical channel.** Work in a Poincaré invariant theory in $d\ge3$ with mostly-minus metric. At leading order the chosen physical massless two-scalar channel has the stated tree amplitude and a positive diagonal residue kernel in the forward variable of §3. Its mass-$m$ sector consists of orthonormal spin multiplets with finite or countable degeneracy. We use the ordinary spherical harmonics including both modes on the circle for $J>0$. The fully symmetric amplitude describes identical scalars. The $su$ case requires a physical distinguishable channel with $z_u$ forward, or an equivalent normalized physical projection with the same kernel and factorization. Positivity of a single color ordering is not presumed.

**A2. Analytic tree factorization.** Mixed amplitudes admit meromorphic continuation on the connected on-shell charts and complex angular curves used in §§4–5. Singularities there are simple propagator divisors at mass zero or $m$, allowing products at intersections. At the chosen triple intersection no additional divisor is present. The $s_{P3}=0$ pole has the scalar product of §4.1, for example with a single massless species of the requisite charge. In a multichannel realization require that this product is not canceled and that the right four-point amplitude has the stated assignment of invariants. At the $45$ pole, whenever the production vector has finite norm or the residue contraction converges normally, ordinary on-shell factorization holds on regular real arcs as the contraction in §4.2. These hypotheses do not forbid analytic contact terms.

**A3. Perturbative unitarity.** The massive states may be used as external and intermediate states order by order. The mixed tree transitions in §5 enter the positive, incoherent two-particle state sum with their usual phase space, with the same mass for each spin at this order. Require a finite forward absorptive coefficient, or even just a finite contribution of this channel on a compact regular angular patch at generic physical energies. The latter formulation avoids using unrelated forward infrared divergences. For the one-loop terminology take the usual weak-coupling counting with cubic vertices of order $g$ and four-point trees of order $g^2$, $c$ of order $g^2$.

**A4. Separate width statement.** Section 6 additionally uses the standard two-body normalization and, for an individual width, an isolated weakly coupled pole at fixed spin. Its potential example has an extra local matching assumption. Neither assumption is needed for the obstruction in §5.

---

## 3. Exact All-$d$ Partial-Wave Spectrum & Universal Decay Rate

At the $s$-channel pole $s = m^2$, we parameterize the center-of-mass scattering cosine by $z = 1 + 2t/m^2 \in [-1, 1]$ ($z_u = 1 + 2u/m^2 = -z$):
$$R_{su}(z_u) \equiv \lim_{s \to m^2}(m^2 - s) A_{su}(s, u) = \frac{2c m^2}{3 - z_u}, \qquad R_{stu}(z) \equiv \lim_{s \to m^2}(m^2 - s) A_{stu}(s, t, u) = \frac{4 c m^2}{9 - z^2} = \frac{2c m^2}{3}\!\left(\frac{1}{3-z} + \frac{1}{3+z}\right).$$

Let $\{Y_{J,\lambda}(\hat n)\}_{\lambda=1}^{N_J^{(d)}}$ be an orthonormal basis of spin-$J$ spherical harmonics on $S^{d-2}$ ($\int_{S^{d-2}} Y_{J,\lambda}^* Y_{J',\lambda'}\,d\Omega_{d-2} = \delta_{JJ'}\delta_{\lambda\lambda'}$), satisfying the addition theorem $\sum_{\lambda=1}^{N_J^{(d)}} Y_{J,\lambda}^*(\hat n_1) Y_{J,\lambda}(\hat n_2) = \frac{N_J^{(d)}}{\Omega_{d-2}} \mathcal{P}_J^{(d)}(\hat n_1 \cdot \hat n_2)$, where $\mathcal{P}_J^{(d)}(z) = C_J^{(\frac{d-3}{2})}(z) / C_J^{(\frac{d-3}{2})}(1)$ for $d \ge 4$ and $\mathcal{P}_J^{(3)}(z) = T_J(z) = \cos(J\arccos z)$ for $d = 3$. By $SO(d-1)$ invariance, the spin-$J$ residue matrix for arbitrary degeneracy $a = 1,\dots,n_J$ is
$$\sum_{a=1}^{n_J} \tilde g_{J,a}^{(d)} (\tilde g_{J,a}^{(d)})^* \sum_{\lambda=1}^{N_J^{(d)}} Y_{J,\lambda}(\hat n_1) Y_{J,\lambda}^*(\hat n_2) = \frac{N_J^{(d)}}{\Omega_{d-2}} |\tilde g_J^{(d)}|_{\mathrm{eff}}^2\, \mathcal{P}_J^{(d)}(\hat n_1 \cdot \hat n_2),$$
where orthogonality of Gegenbauer polynomials on $[-1,1]$ with weight $(1-z^2)^{\frac{d-4}{2}}$ yields:
$$|\tilde g_J^{(d)}|_{\mathrm{eff}}^2 \equiv \sum_{a=1}^{n_J} \bigl|\tilde g_{J,a}^{(d)}\bigr|^2 = \Omega_{d-3} \int_{-1}^1 R_4(z)\, \mathcal{P}_J^{(d)}(z)\, (1 - z^2)^{\frac{d-4}{2}}\, dz,$$
with $\Omega_0 = 2$ ($d=3$), $\Omega_1 = 2\pi$ ($d=4$), $\Omega_2 = 4\pi$ ($d=5$), $\Omega_3 = 2\pi^2$ ($d=6$).

### Exact Closed Forms & All-$d$ Positivity / Decay Theorem

Because $R_{stu}(z) = \frac{1}{3}[R_{su}(z) + R_{su}(-z)]$, all spin weights of $R_{stu}$ are $\frac{2}{3}$ of those of $R_{su}$ for even $J$ and vanish identically for odd $J$. For $R_{su}$ (all $J \ge 0$), exact integration yields:

- **$d = 3$** ($\mathcal{P}_J^{(3)}(\cos\theta) = \cos(J\theta)$, $\Omega_0 = 2$):
  $$|\tilde g_J^{(3)}|_{\mathrm{eff}}^2 = 4 c m^2 \int_0^\pi \frac{\cos(J\theta)}{3 - \cos\theta}\,d\theta = \pi\sqrt{2}\, c m^2\, (3 - 2\sqrt{2})^J > 0.$$
- **$d = 4$** ($\mathcal{P}_J^{(4)}(z) = P_J(z)$, $\Omega_1 = 2\pi$): Using $Q_J(z_0) = \frac{1}{2}\int_{-1}^1 \frac{P_J(z)}{z_0-z}\,dz$ at $z_0 = 3$,
  $$|\tilde g_J^{(4)}|_{\mathrm{eff}}^2 = 8\pi c m^2\, Q_J(3) > 0, \qquad Q_J(3) = u_J \ln 2 + v_J \in \mathbb{Q}(\ln 2),$$
  determined exactly by $(J+1)Q_{J+1}(3) = 3(2J+1)Q_J(3) - J Q_{J-1}(3)$ with $Q_0(3) = \frac{1}{2}\ln 2$, $Q_1(3) = \frac{3}{2}\ln 2 - 1$.
- **$d = 5$** ($\mathcal{P}_J^{(5)}(\cos\theta) = \frac{\sin((J+1)\theta)}{(J+1)\sin\theta}$, $\Omega_2 = 4\pi$): Using $\sin((J+1)\theta)\sin\theta = \frac{1}{2}[\cos(J\theta) - \cos((J+2)\theta)]$ and $1 - (3-2\sqrt{2})^2 = 4\sqrt{2}(3-2\sqrt{2})$,
  $$|\tilde g_J^{(5)}|_{\mathrm{eff}}^2 = \frac{8\pi^2 c m^2}{J+1}\,(3 - 2\sqrt{2})^{J+1} > 0.$$
- **$d = 6$** ($\mathcal{P}_J^{(6)}(z) = \frac{2 P'_{J+1}(z)}{(J+1)(J+2)}$, $\Omega_3 = 2\pi^2$): Integrating by parts against $\frac{d}{dz}[\frac{1-z^2}{3-z}] = 1 - \frac{8}{(3-z)^2}$ and using $Q'_{J+1}(3) = \frac{J+1}{8}(3 Q_{J+1}(3) - Q_J(3))$,
  $$|\tilde g_J^{(6)}|_{\mathrm{eff}}^2 = \frac{16\pi^2 c m^2}{J+2}\bigl(Q_J(3) - 3 Q_{J+1}(3)\bigr) > 0.$$

For **all $d\ge3$**, put $\alpha=(d-4)/2$. The normalized Jacobi polynomial with parameters $(\alpha,\alpha)$ is precisely $\mathcal P_J^{(d)}$, including the Chebyshev case. Applying Rodrigues' formula in the projection and integrating by parts $J$ times gives for $su$
$$
G_J^2=|\tilde g_J^{(d)}|_{\mathrm{eff}}^2
=2cm^2\Omega_{d-3}\frac{J!}{(\alpha+1)_J}
\int_{-1}^1\frac{(1-z^2)^\alpha}{3-z}
\left(\frac{1-z^2}{2(3-z)}\right)^J dz .
$$
Here $(a)_J$ is the rising factorial. Boundary terms vanish since the exponent left at an endpoint after at most $J-1$ derivatives is at least $\alpha+1>0$. The measure is finite and positive, and the prefactor has $J$th root tending to one. The factor raised to the $J$th power is maximal at $q=3-\sqrt8$, where it equals $q$. Bounding it from above by $q$ and from below by $q-\varepsilon$ on a neighborhood of that maximum proves
$$
G_J>0,\qquad \lim_{J\to\infty,\ J\ {\rm active}}G_J^{1/J}=\sqrt q=\sqrt2-1 .
$$
For $stu$ use the even-spin factor $2/3$ in $G_J^2$. In particular the positive spin-zero coefficient selects a scalar $X_0$ coupled to the chosen massless pair. Denote its constant on-shell three-point amplitude, including the constant harmonic, by $g_0\ne0$.

---

## 4. Theorem 1 — The overlapping residue and the production vector

### 4.1 A mixed five-point test

Use all incoming momenta $P,p_3,p_4,p_5,p_6$ with zero sum, $P^2=M=m^2$, $p_j^2=0$. Write $s_{ij}=(p_i+p_j)^2$ and $s=s_{P3}$. Consider the mixed tree $B=A_5(X_0(P),\phi_3,\phi_4,\phi_5,\phi_6)$, with conjugations chosen as required. In particular this pole does not require any three-massless-scalar interaction. Factorization at $s=0$ gives
$$
[(-s) B]_{s=0}=g_0 A_4(P+p_3,p_4,p_5,p_6).
$$
Here the denominators of $A_{su}$ involve $s_{45},s_{56}$ and the third denominator of $A_{stu}$ involves $s_{46}=s-s_{45}-s_{56}$. Thus at $s=0$, $s_{45}=s_{56}=M$, after removing the three poles,
$$
[(-s)(M-s_{45})(M-s_{56}) B] =
g_0cm^4\begin{cases}1 & su,\\1/3 & stu.\end{cases}
$$
The factor $1/3$ follows from $M-s_{46}=3M$. Section 5.1 exhibits an on-shell point with independent selected denominators, so the order of stripping the poles is immaterial there. Any extra term regular at $s=0$ after removal of the two massive poles contributes zero to this product. This proves a nonzero meromorphic double residue on the component through that point. It does not fix its value at every energy.

### 4.2 Physical kinematics and spin coefficients

Let $q_j=-p_j$ for $j=4,5,6$. At $s_{45}=M$, in the rest frame of $P_{45}=q_4+q_5$, take $q_{4,5}=(m/2)(1,\pm\hat n_4)$ and $q_6=E(1,e)$, $E=(s-M)/(2m)$. For fixed two-body kinematics $\Theta$ of $i=X_0(P)\phi_3(p_3)\to P_{45}+q_6$ set
$$
f_\Theta(\hat n_4)=[(M-s_{45}) B]_{s_{45}=M},\qquad
s_{56}=\frac{s-M}{2}(1+z),\quad z=e\cdot\hat n_4,\quad z_*=\frac{3M-s}{s-M}.
$$
The $56$ pole is at an interior real angle for $s>2M$. Where its residue is regular and nonzero and no other divisor meets it, the local square integral contains $\int |z-z_*|^{-2}dz$ with smooth positive density. A physical three-pair coincidence at $s=3M$ is only a kinematic illustration and cannot establish isolation.

Write $B_{J,a,\lambda}=A_4^{\rm tree}(i\to X_{J,a}^{\lambda}\phi_6)$. Choose polarization and phase conventions so the $45$ residue in A2 takes the form
$$
f_\Theta(\hat n_4)=\sum_{J,\lambda} c_{J,\lambda}(\Theta)Y_{J,\lambda}(\hat n_4),\qquad
c_{J,\lambda}=\sum_a(\tilde g_{J,a}^{(d)})^* B_{J,a,\lambda}.
$$
Only the finite-norm hypothesis to be contradicted is needed to invoke this equality. Define the coefficients by the contraction, with no projection of a potentially nonintegrable function. Cauchy–Schwarz gives $\sum_\lambda |c_{J,\lambda}|^2\le G_J^2\sum_{a,\lambda}|B_{J,a,\lambda}|^2$. This inequality and the decay in §3 are sufficient for the continuation argument.

---

## 5. Theorem 2 — A weighted spin bound and the two-body cut

Write $M=m^2$, $\tau=\log(1+\sqrt2)$ and $s_{\rm crit}=(2\sqrt2-1)M$. Assume the mixed factorization of §4.1, including its nonzero massless-channel product, and the positive physical channel of A3 with initial state $i=X_0\phi_3$. For a flavored or ordered ansatz this requires the indicated couplings and pole in a physical channel to which the positive sum applies. A formal color ordering alone gives no such positivity statement.

**Claim.** In every $d\ge3$, for generic energies $s>s_{\rm crit}$ there is an open set of two-body scattering angles on which the inclusive tree sum for $i\to X_{J,a}^\lambda\phi_6$ diverges. Here generic allows isolated exceptional energies. At any fixed $s>s_{\rm crit}$ the same conclusion holds wherever the angular pole specified below survives. In particular the endpoint $s=2M$ is covered conditionally on that pole, even in dimensions where it is square integrable.

### 5.1 A continuation on the double-pole locus

Work in the $P_{45}$ rest frame of §4.2. Fix real orthonormal spatial vectors $e,u$, put $\hat n_6=e$, and fix the incoming direction $w=\hat p_3$. Set
$$
E=\frac{s-M}{2m},\qquad q_6=E(1,e),\qquad T=(m,\mathbf 0)+q_6,\qquad
p_3=\frac{s-M}{2[m+E(1-w\cdot e)]}(1,w),\qquad P=T-p_3 .
$$
Then $T^2=s$, $P^2=M$ and $p_3^2=0$. For real $s>M$ these are physical two-body momenta. Vary only the decay direction $\hat n_4=e\cos\theta+u\sin\theta$ when testing the residue $f_\Theta$. On the locus $s_{56}=M$ a useful complex parametrization is
$$
s=M(2+v^2),\qquad \cos\theta=z_*=\frac{1-v^2}{1+v^2},
\qquad \sin\theta=b=\frac{2v}{1+v^2}.
$$
Positive real $v$ gives $s>2M$. For $M<s<2M$ take $v=i\sqrt{2-s/M}$, so $\theta=i\operatorname{arcosh}z_*$. The continuation concerns the decay angle only at each physical two-body point.

Consider the restriction of $H=(-s)(M-s_{56})f_\Theta$ to this locus after removing the displayed propagators, initially with $w=u$. It is meromorphic in $v$ away from singularities of the parametrization by A2. At $v=i\sqrt2$ we have $s=0$, $p_3=-m(1,u)$, $z_*=-3$ and $b=-2i\sqrt2$. With $p_j=-q_j$ for $j=4,5,6$, the other pair invariants in units of $M$ are
$$
(s_{46},s_{34},s_{35},s_{36},s_{P4},s_{P5},s_{P6})/M
=(-2,1-b,1+b,-1,1+b,-2-b,3).
$$
None equals $0$ or $1$. The three selected denominators are independent locally. Indeed one may vary $s_{45}$ by replacing $m$ in the rest momentum of $P_{45}$ by $\sqrt{s_{45}}$ and taking $E=(s-s_{45})/(2\sqrt{s_{45}})$, with $p_3$ fixed by $2T\cdot p_3=s-M$. Then $\partial_\theta s_{56}=-(s-s_{45})\sin\theta/2\ne0$ at this point. Thus the local product in §4.1 gives $H=g_0cm^4$ for $A_{su}$ or $H=g_0cm^4/3$ for $A_{stu}$, both nonzero.

This one-variable continuation works also for $d=3$. The rational parametrization omits at most finitely many parameter poles, leaving a connected complex domain. The identity theorem now excludes an interval of zeros of $H$ on either physical-energy segment. Its zeros, poles and coincidences with other propagators are isolated there. Away from these exceptions and $v=0$, $\sin\theta\ne0$, so the restricted $f_\Theta$ has a genuine simple pole in $\theta$. By continuity it persists for $w$ in a real open neighborhood of $u$ at the same $s$. This gives positive two-body angular measure for a fixed incident beam. The boost from this rest frame to the total center of mass acts by a smooth invertible map on massless directions, fixes the $e$ axis, and a common rotation can then align the incoming direction with the beam.

At $v=0$ the angular map is ramified and $s_{46}=0$ also holds. If the stripped residue is regular and nonzero there, $M-s_{56}=M(1-\cos\theta)/2$ produces a double pole in $\theta$. More generally the proof below needs only a nonremovable angular pole. The continuation from $s=0$ alone does not rule out an exceptional cancellation at a specified energy.

### 5.2 Finite production norm implies angular analyticity

At fixed two-body kinematics write
$$
G_J=|\tilde g_J^{(d)}|_{\rm eff},\qquad
C_J^2=\sum_\lambda |c_{J,\lambda}(\Theta)|^2,\qquad
M_J^2=\sum_{a,\lambda}|A_4^{\rm tree}(i\to X_{J,a}^\lambda\phi_6)|^2 .
$$
If any $M_J$ is infinite the pointwise sum already diverges. Otherwise §4.2 gives $C_J\le G_J M_J$ even for countable degeneracy. Inactive spins have $C_J=0$. The relevant inequality retains the spin dependence,
$$
\sum_J M_J^2\ \ge\ \sum_{J:\,G_J>0}\frac{C_J^2}{G_J^2}.
$$
For clarity, the exponential upper bound needed here has an elementary proof. Set $r=3-2\sqrt2=e^{-2\tau}$. Summing a geometric series on $z=\cos\theta$ gives
$$
\frac{1}{3-z}=\frac{1}{\sqrt8}\left(1+2\sum_{k\ge1}r^k T_k(z)\right).
$$
In the projection of §3 all terms of degree $k<J$ vanish. On $[-1,1]$ both $|T_k|$ and $|\mathcal P_J^{(d)}|$ are at most one, the latter by the addition theorem and Cauchy–Schwarz. The integration weight has finite mass for every $d\ge3$. Thus $G_J^2\le K r^J$ with $K$ independent of $J$, also for the reflected sum in $A_{stu}$.

Let $F_J(\hat n)=\sum_\lambda c_{J,\lambda}Y_{J,\lambda}(\hat n)$. The addition theorem gives $\sup_{\hat n}|F_J|\le C_J\sqrt{N_J^{(d)}/\Omega_{d-2}}$ on the real sphere. On the chosen great circle $F_J$ is a trigonometric polynomial of degree at most $J$ since each harmonic restricts a homogeneous polynomial. Each Fourier coefficient is bounded by this real supremum, hence
$$
|F_J(e\cos\theta+u\sin\theta)|
\le(2J+1)\sqrt{N_J^{(d)}/\Omega_{d-2}}\, C_J e^{J|\operatorname{Im}\theta|}.
$$
The prefactor grows at most polynomially for fixed $d$. A finite weighted sum would give $C_J\le {\rm const}\,e^{-\tau J}$, uniform convergence on the real sphere and locally uniform holomorphic convergence on $|\operatorname{Im}\theta|<\tau$. By factorization the sum agrees with $f_\Theta$ on regular real arcs. Even if equality is initially almost everywhere on the sphere, continuity of both functions on the regular open set makes it pointwise there before restriction to the circle.

The pole above has distance from the real axis
$$
t_*=\begin{cases}
\operatorname{arcosh}[(3M-s)/(s-M)] & M<s<2M,\\
0 & s\ge 2M .
\end{cases}
$$
Since $\cosh\tau=\sqrt2$, one has $t_*<\tau$ exactly for $s>s_{\rm crit}$. A surviving pole there contradicts uniqueness of meromorphic continuation from a regular real arc. Thus the weighted sum diverges. More precisely, if $\limsup_{J\ {\rm active}} M_J^{1/J}<e^{\tau-t_*}$, the same estimates would give $C_J\le {\rm const}\,e^{-(t_*+\epsilon)J}$ for some $\epsilon>0$, again impossible. In this last contradiction A2 is used for the absolutely convergent residue series on regular arcs. Consequently, assuming the same factorization whenever this contraction converges normally there, for finite individual spin blocks
$$
\limsup_{\substack{J\to\infty\\J\ {\rm active}}} M_J^{1/J}
\ \ge\ e^{\tau-t_*}>1 .
$$
This is a subsequence bound. It allows even-spin selection and makes no assertion at $s=s_{\rm crit}$.

For $s_{\rm crit}<s<2M$ this particular pole is outside the real sphere. At $s=2M$ a simple pole in $z$ with regular nonzero numerator contributes locally as $\int^{1}(1-z)^{(d-8)/2}\,dz$, finite for $d\ge7$. Neither case requires divergence of the unweighted Parseval sum. The strip argument uses the full inverse weights throughout.

### 5.3 Consequence for perturbative unitarity

The two-body phase space $d\Phi_2(P_{45},q_6)$ has positive smooth angular density for $s>M$ and is independent of $J$ because all tower masses are $m$. At each energy with a surviving pole on a positive-measure set of two-body angles, monotone convergence and A3 give
$$
2\operatorname{Im} A_{\rm 1\text{-}loop}(i\to i;t=0)
\ \ge\ \int d\Phi_2(P_{45},q_6)\sum_J M_J^2=+\infty .
$$
Thus no finite forward one-loop cut in this channel is compatible with the stated tree factorization and positive perturbative state sum. This argument assumes that the massive states enter that sum order by order. It establishes no separate pure-scalar two-loop identity or nonperturbative theorem for a reorganized spectrum.

---

## 6. Theorem 3 — Elastic normalization and the leading width constraint in four dimensions

### (1) Scope of the high-spin argument

The spin $J$ of an outgoing $X_J$ in Section 5 labels a species. A unitarity bound on a scattering partial wave applies at fixed **total** angular momentum. A lower bound on a limsup over species can exhibit nonuniformity of the tree expansion without giving a spin above which every exact scattering partial wave violates unitarity. In particular, solving $c(1+\sqrt{2})^J=1$ only locates the crossing of this illustrative sequence. The argument gives no universal finite-coupling threshold $J_*(c)$.

### (2) Elastic projection and width

Take a physical elastic channel of two massless scalars, with $z$ the cosine between the incoming particle and its outgoing counterpart. Use the full angular range and let $\sigma=2$ for identical particles, $\sigma=1$ for distinguishable particles. In the usual relativistic normalization the two-body measure before the symmetry factor is $d\Phi_2=d\Omega/(32\pi^2)$, obtained by integrating $\delta(\sqrt{s}-2|\mathbf p|)\,d|\mathbf p|\,d\Omega/(16\pi^2)$. Set
$$
 A(s,z)=16\pi\sigma\sum_{J\ge0}(2J+1)f_J(s)P_J(z),\qquad
 f_J(s)=\frac{1}{32\pi\sigma}\int_{-1}^1 P_J(z)A(s,z)\,dz .
$$
The elastic term in $2\,\mathrm{Im}\,A$ is the angular convolution of $A$ with its adjoint using $d\Phi_2/\sigma$. The addition theorem makes the convolution of $P_J$ and $P_K$ with $d\Omega$ equal to $\delta_{JK}\,4\pi P_J/(2J+1)$. Thus $\mathrm{Im}\,f_J\ge |f_J|^2$ and $|f_J|\le 1$. In particular, a physical elastic partial wave cannot retain an uncancelled pole of nonzero residue on the open physical interval.

Write $a_J$ here for the **coefficient of $P_J$** in $R(z)=\lim_{s\to m^2}(m^2-s)A^{\rm tree}(s,z)$. The normalization $\int_{-1}^1P_J^2\,dz=2/(2J+1)$ gives the projected pole coefficient
$$
 r_J=\lim_{s\to m^2}(m^2-s)f_J^{\rm tree}(s)
     =\frac{a_J}{16\pi\sigma(2J+1)} .
$$
For identical scalars, take $z=1+2t/s$ and $x=1+2m^2/s$. Since $(m^2-t)+(m^2-u)=2m^2+s$, partial fractions and the integral for $Q_J$ give, for even $J$,
$$
 f_{J,stu}^{\rm tree}(s)=\frac{cm^6 Q_J(x)}{8\pi s(s+2m^2)(m^2-s)},\qquad
 a_{J,stu}=\frac{4cm^2(2J+1)}{3}Q_J(3) .
$$
Odd $J$ vanish. If $A_{su}$ itself is a distinguishable elastic amplitude with forward cosine $z=1+2u/s$, then
$$
 f_{J,su}^{\rm tree}(s)=\frac{cm^4 Q_J(x)}{8\pi s(m^2-s)},\qquad
 a_{J,su}=2cm^2(2J+1)Q_J(3) .
$$
A color-ordered component or a flavor-changing matrix element alone carries no such diagonal elastic bound.

For an isolated spin-$J$ state carrying the entire coefficient, its two-scalar contribution satisfies $m_J\Gamma_{J\to 2}=r_J$ at leading order at fixed $J$. Indeed, at coincident directions the sum of squared decay amplitudes over polarizations is $a_J P_J(1)=a_J$. Average over $2J+1$ polarizations, integrate $d\Phi_2$ to $1/(8\pi)$, and multiply by $1/(2m_J\sigma)$. Other open channels add nonnegative contributions. Hence the **leading-order** lower bounds are
$$
 \boxed{m_J\Gamma_J\ \ge\ \frac{a_{J,stu}}{32\pi(2J+1)}
       =\frac{cm^2}{24\pi}Q_J(3)}\quad(J\ {\rm even}),\qquad
 m_J\Gamma_J\ \ge\ \frac{a_{J,su}}{16\pi(2J+1)}
       =\frac{cm^2}{8\pi}Q_J(3)
$$
in their respective physical channels. Equivalently, for the pure single-pole model $f_J=r_J/(m_J^2-s-i m_J\Gamma_J)$ the inequality $m_J\Gamma_J\ge r_J$ follows exactly at the peak from $|f_J|\le1$. The tree input fixes only the leading coefficient of the elastic contribution in a weak-coupling interpretation. Equality for the total width requires saturation by that channel at the order considered.

With degeneracy, the residue sums the strengths of all states at fixed $J$. In an orthonormal basis of this subspace, the two-scalar width matrix times $m$ at leading order is the positive outer product of the channel couplings divided by $64\pi^2\sigma$, using the spherical-harmonic normalization of Section 3. Its trace is $r_J$ since $a_J=(2J+1)\sum_a|\tilde g_{J,a}^{(4)}|^2/(4\pi)$. This remains finite for a square-summable coupling vector. A bound for an individual isolated state uses its own strength. Assigning the full trace to every mass eigenstate would overcount the residue.

To see the large-spin behavior, integrate Rodrigues' formula by parts $J$ times to obtain
$$
 Q_J(3)=\frac12\int_{-1}^{1}\frac{h(z)^J}{3-z}\,dz,\qquad
 h(z)=\frac{1-z^2}{2(3-z)} .
$$
The unique maximum occurs at $q=3-\sqrt8$ with $h(q)=q$ and $(\log h)''(q)=-1/(q\sqrt8)$. Thus $0<Q_{J+1}(3)<q\,Q_J(3)$, and Laplace's method gives
$$
 Q_J(3)\sim\sqrt{\frac{\pi q}{2\sqrt8\,J}}\ q^J .
$$
Stage 4 checks the norm and pole coefficients exactly through $J=40$ and compares both off-pole projections with quadrature. For identical scalars $r_J/(cm^2)$ falls from $4.59657500\times10^{-3}$ at $J=0$ to $1.53090636\times10^{-34}$ at $J=40$. The decreasing lower bound leaves the total widths and mass shifts uncontrolled. It implies neither pole accumulation nor degeneracy lifting.

### (3) Low-energy sign

The identical-scalar tree amplitude gives $A_{stu}(0,0,0)=c$. If it matches a regular local scalar potential with interaction $\lambda\phi^4/4!$ and no other zero-momentum contributions, then $\lambda_{\rm tree}=-c$. If the quartic is the first nonconstant term, the tree potential decreases away from the origin. A statement about the exact vacuum needs control of the effective potential beyond this tree matching. An ordered $A_{su}$ alone also does not determine a real-scalar quartic.

---

## 7. Appendix · What the one-loop examples test

The following diagnostics concern the formulas considered in the earlier submission for [Calisto and Cheung](https://arxiv.org/abs/2606.26450). The obstruction above does not use them.

For $0<x=p^2/m^2<1$ the comparison function is
$$
I_2(x)=\frac{\ln(1-x)}{x}+\frac{2}{\sqrt{x(1-x)}}\arctan\sqrt{\frac{x}{1-x}} .
$$
Stage 5 compares this expression to a parameter integral and samples its continuation with imaginary part $\pi(1/\sqrt{x(x-1)}-1/x)$ at $x>1$. It also compares that threshold behavior to an illustrative truncated sum proportional to $(x-1)\sum_{J\le44,\ J\ {\rm even}}a_J(x-1)^{2J}/x$. The latter makes a particular choice of off-shell couplings. On-shell four-point residues do not determine those form factors. Neither the difference between these two functions nor the sign of an unsubtracted two-point correction determines the physical mass or vacuum stability.

Stage 6 checks pairwise momentum thresholds for three routings at $(s,t,u)=(10,-6,-4)m^2$. For example, the real momenta with $k_1+k_2=p_1-p_3$ have invariant $-t=6m^2$. Meeting this kinematic condition alone does not establish a nonzero physical-sheet discontinuity of the summed amplitude. A proof would also have to analyze the prescription, pinches and possible cancellations. The earlier proposed independent refutation using these examples is withdrawn.

## 8. Checks and limitations

Run `python3 -IS verify_all.py` without optimization. Stages 1 and 2 compare low-dimensional projections, test rational kinematics and sample a polynomial-residue benchmark. Stage 3 checks the complex on-shell point exactly over $\mathbb Q(\sqrt{-2})$, tests the angular thresholds and illustrates the difference between weighted and unweighted sums. Stage 4 checks Legendre normalization and the residue coefficients through spin 40 with rational arithmetic and $\log 2$, plus numerical projection tests. The last two stages are described in §7. See [output](verification_output.txt) for tested values. Finite checks support the calculations. Analytic continuation, unitarity and infinite-spin statements require the arguments in §§2–6.

## 9. References from the original investigation

1. Justin Berman and Nicholas Geiser, *Analytic bootstrap bounds on masses and spins in gravitational and non-gravitational scalar theories*, [arXiv:2412.17902](https://arxiv.org/abs/2412.17902).
2. Justin Berman, Henriette Elvang, and Carolina Figueiredo, *Splitting Regions and Shrinking Islands from Higher Point Constraints*, [arXiv:2506.22538](https://arxiv.org/abs/2506.22538).
3. Francesco Calisto and Clifford Cheung, *An Ultraviolet Finite Theory of Scalars*, [arXiv:2606.26450](https://arxiv.org/abs/2606.26450).
4. Long-Qi Shao and Alessandro Vichi, *Analytic Boundaries of Infinite-Spin-Tower Amplitudes from Hidden Zero*, [arXiv:2607.27300](https://arxiv.org/abs/2607.27300).
5. Yu-tin Huang, Shi-Lin Wan, Zhuo-Hui Wang, and Shuang-Yong Zhou, *Infrared Consistency and the Uniqueness of String Amplitudes*, [arXiv:2610.02124](https://arxiv.org/abs/2610.02124).
