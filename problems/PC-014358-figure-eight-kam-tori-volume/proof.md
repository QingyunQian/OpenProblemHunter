# Certified Volume of Invariant Two-Tori Near the Equal-Mass Figure-Eight Orbit (`PC-14358` / `PC-014358`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## 1. Main Theorem

Consider the planar Newtonian three-body problem with equal unit masses $m_1 = m_2 = m_3 = 1$, gravitational constant $G = 1$, zero centre-of-mass momentum, zero total angular momentum $M = 0$, and fixed energy
$$h = -1.292970857 = -\frac{1292970857}{10^9}.$$
Let $(q_1, q_2, q_3, p_1, p_2, p_3)$ be the Whittaker reduced canonical coordinates used by Kapela and Simó (`arXiv:1105.3235`), let $\Sigma^+ = \{ q_3 = 0,\, p_3 > 0 \}$ be the Poincaré section of collinear configurations crossed with the triangle's signed area $\mathcal{A}_{\triangle} = \frac{1}{2} q_1 q_3$ strictly increasing, equipped with the canonical Darboux coordinates $(q_1, q_2, p_1, p_2)$, let $P : \Sigma^+ \to \Sigma^+$ be the first-return map to $\Sigma^+$, and let $F = P^3$ be the full-period four-dimensional symplectic return map fixing the figure-eight choreography $x_* \in \Sigma^+$.

Let $\zeta = (\zeta_{q,1}, \zeta_{q,2}, \zeta_{p,1}, \zeta_{p,2}) = M^{-1}(x - x_*)$ ($M \in \mathrm{Sp}(4, \mathbb{R})$) be linear canonical coordinates in which $DF(x_*)$ is a product of two Euclidean rotations $R(\alpha_1) \oplus R(\alpha_2)$, and let
$$B_r := \big\{ \zeta \in \mathbb{R}^4 : \|\zeta\|_2 \le r \big\}, \qquad \mathrm{vol}_4(B_r) = \frac{\pi^2}{2}\, r^4.$$

> **Remark 1.1 (Canonical uniqueness of $B_r$).** Because $DF(x_*) \in \mathrm{Sp}(4, \mathbb{R})$ has four distinct eigenvalues $e^{\pm i\alpha_1}, e^{\pm i\alpha_2}$ on the unit circle with $\sin\alpha_1, \sin\alpha_2 \neq 0$, its two real symplectic invariant 2-planes $E_1, E_2$ are uniquely determined. On each $E_j$, any matrix $S \in \mathrm{Sp}(2, \mathbb{R})$ commuting with $R(\alpha_j)$ ($\sin\alpha_j \neq 0$) satisfies $S = a I + b J_2$ with $\det S = a^2 + b^2 = 1$, hence $S \in \mathrm{SO}(2)$ is a Euclidean isometry. Therefore the Euclidean norm $\|\zeta\|_2$ and the ball $B_r$ are canonically unique, independent of the choice of $M$.

**Theorem 1.2 (Certified Volume of Invariant Two-Tori in $B_r$).**
*Set*
$$r_0 := 10^{-63}, \qquad c(r) := 1 - 1.5 \times 10^{12}\, r^{1/5} \qquad (0 < r \le r_0).$$
*Then $c(r) > 0$ for every $0 < r \le r_0$ (with $c(r_0) > 0.623$), $\lim_{r \to 0^+} c(r) = 1$, and for every $0 < r \le r_0$, the union $\mathcal{K}_r \subset B_r$ of real-analytic $F$-invariant two-tori contained strictly inside $B_r$ and carrying minimal quasiperiodic motion satisfies*
$$\frac{\mathrm{vol}_4(\mathcal{K}_r)}{\mathrm{vol}_4(B_r)} \ge c(r) = 1 - 1.5 \times 10^{12}\, r^{1/5}.$$

Every numerical enclosure and algebraic inequality in the proof is certified from scratch using outward-rounded interval arithmetic (`mpmath.iv`) in `verify_all.py`, and every analytical step of the quantitative real-analytic KAM theorem and Lebesgue measure bound is proved completely below with explicit constants and zero unproved external constants.

---

## 2. Exact Symplectic Reduction and One-Sixth-Period Factorization $F = P^3 = G_6^6$

### 2.1 Whittaker Canonical Reduction and Poincaré Section

Following Whittaker and Kapela–Simó (`arXiv:1105.3235`, Section 3.1), let $\mathbf{q}_1, \mathbf{q}_2, \mathbf{q}_3 \in \mathbb{R}^2$ and $\mathbf{p}_1, \mathbf{p}_2, \mathbf{p}_3 \in \mathbb{R}^2$ be the positions and momenta of the three unit masses in the centre-of-mass frame $\sum_{a=1}^3 \mathbf{q}_a = 0$, $\sum_{a=1}^3 \mathbf{p}_a = 0$. Passing to relative coordinates $\mathbf{u}_1 = \mathbf{q}_1 - \mathbf{q}_3$, $\mathbf{u}_2 = \mathbf{q}_2 - \mathbf{q}_3$ (with conjugate momenta $\mathbf{p}_1, \mathbf{p}_2$) and eliminating the overall rotation angle $q_4 = \arg(\mathbf{u}_1)$ via the canonical point generating function yields the conjugate coordinates $(q_1, q_2, q_3, p_1, p_2, p_3)$ on the domain $q_1 = |\mathbf{u}_1| > 0$, where:
- $q_1 = |\mathbf{q}_1 - \mathbf{q}_3| > 0$,
- $(q_2, q_3)$ are the projections of $\mathbf{q}_2 - \mathbf{q}_3$ along the unit vector $\mathbf{e}_1 = (\mathbf{q}_1 - \mathbf{q}_3)/q_1$ and its $90^\circ$ counterclockwise rotate $\mathbf{e}_2 = \mathbf{e}_1^\perp$,
- $p_1 = \mathbf{p}_1 \cdot \mathbf{e}_1$, $p_2 = \mathbf{p}_2 \cdot \mathbf{e}_1$, $p_3 = \mathbf{p}_2 \cdot \mathbf{e}_2$,
- $p_4 = M = \sum_{a=1}^3 \mathbf{q}_a \wedge \mathbf{p}_a$ is the conserved total angular momentum.

Setting $M = p_4 = 0$, the reduced 3-DOF Hamiltonian is
$$H(q_1, q_2, q_3, p_1, p_2, p_3) = p_1^2 + p_2^2 + p_3^2 + p_1 p_2 - \frac{p_3}{q_1} L + \frac{L^2}{q_1^2} - \frac{1}{q_1} - \frac{1}{r_2} - \frac{1}{r_3},$$
where
$$L := q_2 p_3 - q_3 p_2, \qquad r_2 := (q_2^2 + q_3^2)^{1/2}, \qquad r_3 := \big((q_1 - q_2)^2 + q_3^2\big)^{1/2}.$$
The signed area of the triangle $(\mathbf{q}_3, \mathbf{q}_1, \mathbf{q}_2)$ is $\mathcal{A}_{\triangle} = \frac{1}{2} (\mathbf{q}_1 - \mathbf{q}_3) \wedge (\mathbf{q}_2 - \mathbf{q}_3) = \frac{1}{2} q_1 q_3$. Since $q_1 > 0$, collinear configurations are given precisely by $q_3 = 0$. On $q_3 = 0$, Hamilton's equation gives
$$\dot q_3\Big|_{q_3=0} = \frac{\partial H}{\partial p_3}\Big|_{q_3=0} = 2 p_3 \left(1 - \frac{q_2}{q_1} + \frac{q_2^2}{q_1^2}\right).$$
Because $1 - u + u^2 = (u - \frac{1}{2})^2 + \frac{3}{4} \ge \frac{3}{4} > 0$ for all $u \in \mathbb{R}$, we have $\dot{\mathcal{A}}_{\triangle} = \frac{1}{2} q_1 \dot q_3 > 0 \iff p_3 > 0$ on $q_3 = 0$. Moreover, solving $H(q_1, q_2, 0, p_1, p_2, p_3) = h$ for $p_3 > 0$ yields the unique real-analytic lift
$$p_3(q_1, q_2, p_1, p_2) = \sqrt{\frac{h - p_1^2 - p_2^2 - p_1 p_2 + \frac{1}{q_1} + \frac{1}{|q_2|} + \frac{1}{|q_1 - q_2|}}{1 - \frac{q_2}{q_1} + \frac{q_2^2}{q_1^2}}}.$$
Thus $\Sigma^+ = \{ q_3 = 0,\, p_3 > 0 \}$ and $\Sigma^- = \{ q_3 = 0,\, p_3 < 0 \}$ are transverse real-analytic codimension-1 sections on $\{H = h\}$ with local coordinates $x = (q_1, q_2, p_1, p_2)$.

### 2.2 Exact Symplecticity and the One-Sixth-Period Symmetry Map $G_6$

**Lemma 2.1 (Poincaré–Cartan exact symplecticity).**
*Let $U \subset \Sigma^+$ be a simply connected open domain on which the first crossing map $\Phi_1 : U \to \Sigma^-$ of the Hamiltonian flow $\varphi_t$ on $H = h$ is well-defined and real-analytic with smooth crossing time $\tau : U \to (0, \infty)$. Then $\Phi_1$ is exact symplectic:*
$$\Phi_1^*(p_1\,dq_1 + p_2\,dq_2) - (p_1\,dq_1 + p_2\,dq_2) = d\mathcal{A}, \qquad \mathcal{A}(x) := \int_0^{\tau(x)} \sum_{j=1}^3 p_j(t)\,\dot q_j(t)\,dt.$$

*Proof.* Along any smooth one-parameter family of trajectories $(q(t; s), p(t; s))$ on $H = h$ with $q_3(0; s) \equiv 0$ and $q_3(\tau(s); s) \equiv 0$, the first variation of the abbreviated action $\mathcal{A}(s) = \int_0^{\tau(s)} (\sum_{j=1}^3 p_j \dot q_j - H + h)\,dt$ satisfies
$$\frac{d\mathcal{A}}{ds} = \left[ \sum_{j=1}^3 p_j \frac{\partial q_j}{\partial s} \right]_0^{\tau} + \big(h - H\big|_{t=\tau}\big)\frac{d\tau}{ds} + \int_0^\tau \sum_{j=1}^3 \left[\left(\dot q_j - \frac{\partial H}{\partial p_j}\right)\frac{\partial p_j}{\partial s} - \left(\dot p_j + \frac{\partial H}{\partial q_j}\right)\frac{\partial q_j}{\partial s}\right] dt.$$
The integral vanishes by Hamilton's equations, $h - H|_{t=\tau} = 0$ on $H = h$, and $p_3 \partial_s q_3$ vanishes at both endpoints $t = 0, \tau$ because $q_3 \equiv 0$ on $\Sigma^\pm$. Hence $d\mathcal{A} = \Phi_1^*(p_1 dq_1 + p_2 dq_2) - (p_1 dq_1 + p_2 dq_2)$. $\square$

**Lemma 2.2 (Exact one-sixth-period discrete symmetry).**
*On the unreduced equal-mass planar 3-body phase space, define the commuting spatial reflection $R(x,y) = (x,-y)$ and cyclic particle permutation $\sigma(1,2,3) = (3,1,2)$:*
$$\mathcal{S}_6(\mathbf{q}_1, \mathbf{q}_2, \mathbf{q}_3;\, \mathbf{p}_1, \mathbf{p}_2, \mathbf{p}_3) := (R\mathbf{q}_3, R\mathbf{q}_1, R\mathbf{q}_2;\, R\mathbf{p}_3, R\mathbf{p}_1, R\mathbf{p}_2).$$
*Then:*
1. *$\mathcal{S}_6$ is an exact symplectomorphism of order $6$ ($\mathcal{S}_6^6 = \mathrm{Id}$) preserving the centre-of-mass constraints, the Hamiltonian $H$, and the zero-angular-momentum manifold $M = 0$ (as $M \mapsto -M$), while reversing the triangle's signed area ($\mathcal{A}_{\triangle} \mapsto -\mathcal{A}_{\triangle}$).*
2. *Because $R g R = g^{-1}$ for every $g \in \mathrm{SO}(2)$, $\mathcal{S}_6$ descends to a real-analytic involution-free order-6 diffeomorphism $\widehat S_6$ of the collision-free reduced phase space $\{ q_1 > 0, r_2 > 0, r_3 > 0, M = 0 \}$ that commutes with the reduced Hamiltonian flow $\varphi_t$ and swaps $\Sigma^- \leftrightarrow \Sigma^+$.*
3. *On the open component $\Sigma^-_{\mathrm{ord}} := \{ q_3 = 0,\, q_1 > 0,\, q_2 > q_1,\, p_3 < 0 \} \subset \Sigma^-$, the map $\widehat S_6$ restricts to the exact constant integer symplectic transformation $S_6 \in \mathrm{Sp}(4, \mathbb{Z})$:*
$$S_6(q_1, q_2, p_1, p_2) = (q_2,\; q_2 - q_1,\; p_1 + p_2,\; -p_1),$$
*which satisfies $S_6^T J S_6 = J$, $S_6^6 = I_4$, and preserves the canonical 1-form identically: $S_6^*(p_1 dq_1 + p_2 dq_2) = p_1 dq_1 + p_2 dq_2$.*

*Proof.* Properties (1) and (2) are immediate from $\sigma^3 = \mathrm{id}$, $R^2 = \mathrm{id}$, $R\sigma = \sigma R$, $\det R = -1$, and the $\mathrm{O}(2) \times S_3$ invariance of $H$. For (3), at any point of $\Sigma^-_{\mathrm{ord}}$, the bodies in the $q_4 = 0$ frame satisfy $\mathbf{q}_1 - \mathbf{q}_3 = (q_1, 0)$ and $\mathbf{q}_2 - \mathbf{q}_3 = (q_2, 0)$ with $q_2 > q_1 > 0$, while $\mathbf{p}_1 = (p_1, -\frac{q_2}{q_1}p_3)$, $\mathbf{p}_2 = (p_2, p_3)$, $\mathbf{p}_3 = (-p_1 - p_2, (\frac{q_2}{q_1} - 1)p_3)$. Under $\mathcal{S}_6$:
- $\mathbf{u}_1'' = R(\mathbf{q}_3 - \mathbf{q}_2) = (-q_2, 0)$, so $q_1'' = |\mathbf{u}_1''| = q_2 > 0$ with frame $\mathbf{e}_1'' = (-1, 0)$, $\mathbf{e}_2'' = (0, -1)$;
- $\mathbf{u}_2'' = R(\mathbf{q}_1 - \mathbf{q}_2) = (q_1 - q_2, 0)$, so $q_2'' = \mathbf{u}_2'' \cdot \mathbf{e}_1'' = q_2 - q_1 > 0$ and $q_3'' = 0$;
- $\mathbf{p}_1'' = R\mathbf{p}_3$, $\mathbf{p}_2'' = R\mathbf{p}_1$, so $p_1'' = (R\mathbf{p}_3)\cdot(-1, 0) = p_1 + p_2$, $p_2'' = (R\mathbf{p}_1)\cdot(-1, 0) = -p_1$, and $p_3'' = (R\mathbf{p}_1)\cdot(0, -1) = -\frac{q_2}{q_1} p_3 > 0$.

Finally, $p_1'' dq_1'' + p_2'' dq_2'' = (p_1 + p_2)\,dq_2 + (-p_1)\,(dq_2 - dq_1) = p_1\,dq_1 + p_2\,dq_2$, and direct matrix multiplication confirms $S_6^T J S_6 = J$ and $S_6^6 = I_4$. $\square$

**Proposition 2.3 (Reduction of Theorem 1.2 to $G_6$).**
*Let $U \subset \Sigma^+$ be a simply connected neighborhood of $x_*$ on which $\Phi_1(U) \subset \Sigma^-_{\mathrm{ord}}$, and define the real-analytic exact symplectic map*
$$G_6 := S_6 \circ \Phi_1 : U \to \Sigma^+.$$
*Suppose $G_6(x_*) = x_*$ and $DG_6(x_*)$ is elliptic with eigenvalues $e^{\pm i\beta_1}, e^{\pm i\beta_2}$ such that $e^{\pm 6i\beta_1}, e^{\pm 6i\beta_2}$ are distinct and not equal to $\pm 1$. Then:*
1. *For every $x \in U$ whose iterates $G_6^k(x)$ stay in $U$ for $k = 0, 1, \dots, 5$, we have $F(x) = P^3(x) = G_6^6(x)$.*
2. *Every linear canonical matrix $M \in \mathrm{Sp}(4, \mathbb{R})$ putting $DG_6(x_*)$ into $R(\beta_1) \oplus R(\beta_2)$ also puts $DF(x_*) = (DG_6(x_*))^6$ into $R(6\beta_1) \oplus R(6\beta_2)$, hence defines the exact canonical ball $B_r$.*
3. *Every $G_6$-invariant two-torus $\mathcal{T} \subset B_r \subset U$ on which $G_6|_{\mathcal{T}}$ is analytically conjugate to a Diophantine rotation $\theta \mapsto \theta + \omega$ ($\omega \in \mathcal{D}_{\gamma, 3}$) is automatically an $F$-invariant two-torus ($F(\mathcal{T}) = G_6^6(\mathcal{T}) = \mathcal{T}$) carrying minimal quasiperiodic rotation $\theta \mapsto \theta + 6\omega$.*

*Proof.* Let $\Phi_2 : \Sigma^- \to \Sigma^+$ denote the first crossing from $\Sigma^-$ to $\Sigma^+$, so $P = \Phi_2 \circ \Phi_1$. Because $\widehat S_6$ commutes with the flow and swaps $\Sigma^+ \leftrightarrow \Sigma^-$, we have $\Phi_2 \circ \widehat S_6 = \widehat S_6 \circ \Phi_1$ and $\Phi_1 \circ \widehat S_6 = \widehat S_6 \circ \Phi_2$. Inductively, for any $x \in U$ with $G_6^k(x) \in U$ ($k \le 5$), $G_6^2(x) = \widehat S_6^2(P(x))$, $G_6^4(x) = \widehat S_6^4(P^2(x))$, and $G_6^6(x) = \widehat S_6^6(P^3(x)) = P^3(x) = F(x)$. In particular, if $G_6(\mathcal{T}) = \mathcal{T} \subset B_r \subset U$, then $G_6^k(\mathcal{T}) = \mathcal{T} \subset U$ for all $k \ge 0$, so $F|_{\mathcal{T}} = (G_6|_{\mathcal{T}})^6$. If $k \cdot (6\omega) = 2\pi m$ for $(k, m) \in \mathbb{Z}^2 \times \mathbb{Z}$ with $k \neq 0$, then $(6k) \cdot \omega = 2\pi m$ with $6k \neq 0$, contradicting $\omega \in \mathcal{D}_{\gamma, 3}$; thus $6\omega$ is rationally independent with $2\pi$ and $F|_{\mathcal{T}}$ is minimal quasiperiodic. $\square$

---

## 3. Validated Fixed Point, 3-Jet, Birkhoff Normal Form, and Complex-Polydisk Enclosure

All interval enclosures in this section are rigorously computed in `verify_all.py` using outward-rounded `mpmath.iv` interval arithmetic.

### 3.1 Validated Taylor ODE Integration and Krawczyk Fixed-Point Certification

For any real or complex autonomous ODE $\dot y = f(y)$ ($y \in \mathbb{R}^d$ or $\mathbb{C}^d$), a single validated Taylor step of order $p$ over step size $h > 0$ proceeds in two rigorous steps:
1. **A priori Picard–Lindelöf enclosure:** Given an initial box $[y_0]$, construct a candidate box $[Y]$ and verify the strict inclusion $[y_0] + [0, h] \cdot f([Y]) \subset [Y]$ componentwise (for complex boxes, on real and imaginary parts separately, since real-time evolution of a holomorphic vector field is a real ODE on $\mathbb{R}^{2d}$). By the Banach fixed-point theorem on $C([0, h], [Y])$, the unique solution $y(t)$ exists for all $t \in [0, h]$ and satisfies $y(t) \in [Y]$.
2. **Lagrange Taylor remainder:** Compute the Taylor coefficients $y^{[k]}([y_0])$ ($k = 0, \dots, p$) and $y^{[p+1]}([Y])$ by automatic differentiation (using the exact recurrence $k a^{[0]} v^{[k]} = -\sum_{j=1}^k (k + j/2) a^{[j]} v^{[k-j]}$ for $v = a^{-3/2}$). Applying Lagrange's remainder theorem componentwise (to real and imaginary parts separately) certifies $y(h) \in \sum_{k=0}^p y^{[k]}([y_0]) h^k + y^{[p+1]}([Y]) h^{p+1}$.

Fixing the 40-digit rational reference point
$$x_{\mathrm{mid}} = \begin{pmatrix} 1.9909837699178052008343971410462763239647 \\ 0.9954918849589026004171985705231382202551 \\ -0.3479019649631019587898715320691098953983 \\ 0.6958039299262039175797430641382197662503 \end{pmatrix},$$
we certify in Stage 1 (`nsteps=96, order=22, dps=46`) that $\|G_6(x_{\mathrm{mid}}) - x_{\mathrm{mid}}\|_\infty \le 3.8389 \times 10^{-24}$. Setting $X_* := x_{\mathrm{mid}} + [-10^{-21}, 10^{-21}]^4$ and integrating the 20 univariate degree-3 directional jets $s \mapsto G_6(x + s v)$ ($v \in \{ e_i,\; e_i \pm e_j,\; e_i + e_j + e_k \}$) over $X_*$ (`nsteps=72, order=16, dps=34`) with exact degree-3 implicit crossing time $\tau(s) = \tau_0 + \tau_1 s + \tau_2 s^2 + \tau_3 s^3$ certifies the full 3-jet $(DG_6(X_*), D^2 G_6(X_*), D^3 G_6(X_*))$ by exact polarization.

For $H(x) := G_6(x) - x$ and preconditioner $R := (DG_6(x_{\mathrm{mid}}) - I)^{-1}$, the interval Krawczyk operator $K(X_*) := x_{\mathrm{mid}} - R H(x_{\mathrm{mid}}) + (I - R\, DH(X_*))(X_* - x_{\mathrm{mid}})$ is certified in Stage 2 to satisfy
$$\|I - R\, DH(X_*)\|_\infty \le 3.907 \times 10^{-12} < 1, \qquad \|K(X_*) - x_{\mathrm{mid}}\|_\infty \le 6.167 \times 10^{-24} < 10^{-21}.$$
By the Krawczyk fixed-point theorem, $G_6$ (and hence $F = G_6^6$) possesses a unique fixed point $x_* \in X_*$, and $D^k G_6(x_*) \in D^k G_6(X_*)$ for $k = 1, 2, 3$.

### 3.2 Symplectic Diagonalization, Birkhoff Normal Form, and Twist Matrix

Because $A := DG_6(x_*) \in \mathrm{Sp}(4, \mathbb{R})$, its characteristic polynomial is palindromic: $\det(\lambda I - A) = \lambda^4 - \tau_1 \lambda^3 + \tau_2 \lambda^2 - \tau_1 \lambda + 1$, where $\tau_1 = \mathrm{tr}(A)$ and $\tau_2$ is the sum of its six $2 \times 2$ principal minors. In the reduced variable $\rho = \lambda + \lambda^{-1}$, the roots satisfy $\rho^2 - \tau_1 \rho + (\tau_2 - 2) = 0$. Stage 2 certifies
$$\rho_1 \in [-1.01523803643,\; -1.01523803642], \qquad \rho_2 \in [0.419730247085,\; 0.419730247095],$$
proving $-2 < \rho_1 < \rho_2 < 2$ and hence that all four eigenvalues $\mu_j^{\pm 1} = \cos\beta_j \pm i\sin\beta_j$ are distinct and lie on the unit circle.

**Lemma 3.1 (Symplectic eigenbasis).** *Let $v_1, v_2 \in \mathbb{C}^4$ be eigenvectors of $A \in \mathrm{Sp}(4, \mathbb{R})$ with distinct unit-circle eigenvalues $\lambda_1, \lambda_2$ ($\lambda_1 \neq \lambda_2^{\pm 1}$), ordered by conjugation so that $v_j^T J \bar v_j = i c_j$ with $c_j < 0$. Setting $u_j := \sqrt{2/(-c_j)}\,\Re v_j$, $w_j := \sqrt{2/(-c_j)}\,\Im v_j$, the real matrix $M = [u_1, u_2, w_1, w_2]$ satisfies $M^T J M = J$ and $M^{-1} A M = R(\beta_1) \oplus R(\beta_2)$ with $e^{i\beta_j} = \bar\lambda_j$.*

*Proof.* Since $A^T J A = J$, any two eigenvectors $x, y$ with eigenvalues $\mu, \nu$ satisfy $x^T J y = \mu\nu\, x^T J y$, so $x^T J y = 0$ whenever $\mu\nu \neq 1$. Applying this to $\{v_1, \bar v_1, v_2, \bar v_2\}$ shows $v_j^T J v_j = 0$ and all cross pairings between modes 1 and 2 vanish identically. Moreover $u_j^T J w_j = \frac{2}{-c_j} \Re(v_j)^T J \Im(v_j) = -\frac{1}{-c_j}\Im(v_j^T J \bar v_j) = 1$, giving $M^T J M = J$. From $A(u_j + i w_j) = (\cos\beta_j - i\sin\beta_j)(u_j + i w_j)$, we obtain $A u_j = \cos\beta_j\, u_j + \sin\beta_j\, w_j$ and $A w_j = -\sin\beta_j\, u_j + \cos\beta_j\, w_j$, i.e., $M^{-1} A M = R(\beta_1) \oplus R(\beta_2)$. $\square$

In the rotated canonical coordinates $\zeta = M^{-1}(x - x_*)$ and complex coordinates $z_j = (\zeta_{q,j} + i\zeta_{p,j})/\sqrt{2}$ (with Poisson bracket $\{f, g\} = -i \sum_{j=1}^2 (\partial_{z_j} f\,\partial_{\bar z_j} g - \partial_{\bar z_j} f\,\partial_{z_j} g)$ and linear part $\Lambda = \mathrm{diag}(e^{i\beta_1}, e^{i\beta_2}, e^{-i\beta_1}, e^{-i\beta_2})$), Stage 2 certifies the order-4 non-resonance condition
$$\min_{0 < |k_1| + |k_2| \le 4} \big| e^{i(k_1 \beta_1 + k_2 \beta_2)} - 1 \big| \ge 0.02646 > 0.$$

**Lemma 3.2 (Hamiltonian Birkhoff generators and symmetric twist matrix).** *Let $\widehat G_6(\zeta) = D_{\mathrm{lin}} \zeta + S_2(\zeta) + S_3(\zeta) + O(\|\zeta\|^4)$ be a real-analytic symplectic map whose linear part $D_{\mathrm{lin}} = R(\beta_1) \oplus R(\beta_2)$ is non-resonant up to order 4. Then there exist unique real homogeneous polynomials $W_3(\zeta)$ (degree 3) and $W_4(\zeta)$ (degree 4) and a unique real symmetric $2 \times 2$ matrix $B = (b_{jk})$ such that the exact symplectomorphism $\Phi_{\mathrm{BNF}} := \varphi_1^{W_3} \circ \varphi_1^{W_4}$ conjugates $\widehat G_6$ into fourth-order Birkhoff normal form:*
$$\widetilde G(\zeta) := (\Phi_{\mathrm{BNF}}^{-1} \circ \widehat G_6 \circ \Phi_{\mathrm{BNF}})(\zeta) = N(\zeta) + O(\|\zeta\|^4),$$
*where $N(\zeta)$ is the entire integrable twist map sending $(z_1, z_2) \mapsto \big(e^{i(\beta_1 + b_{11}|z_1|^2 + b_{12}|z_2|^2)} z_1,\; e^{i(\beta_2 + b_{21}|z_1|^2 + b_{22}|z_2|^2)} z_2\big)$.*

*Proof.* Write $D\widehat G_6(\zeta)^T J D\widehat G_6(\zeta) = J$. Expanding to degree 1 in $\zeta$ gives $D S_2(\zeta)^T J D_{\mathrm{lin}} + D_{\mathrm{lin}}^T J D S_2(\zeta) = 0$. The unique homogeneous quadratic vector field $Q_3$ solving $D_{\mathrm{lin}} Q_3 + S_2 = Q_3 \circ D_{\mathrm{lin}}$ (obtained by dividing each Fourier/monomial coefficient by $\lambda^k - \lambda_j \neq 0$) therefore satisfies $D(Q_3 \circ D_{\mathrm{lin}} - D_{\mathrm{lin}} Q_3)^T J D_{\mathrm{lin}} + D_{\mathrm{lin}}^T J D(Q_3 \circ D_{\mathrm{lin}} - D_{\mathrm{lin}} Q_3) = 0$. Setting $C(\zeta) := D Q_3(\zeta)^T J + J D Q_3(\zeta)$, this reads $D_{\mathrm{lin}}^T C(D_{\mathrm{lin}} \zeta) D_{\mathrm{lin}} = C(\zeta)$. Because $D_{\mathrm{lin}}$ has no resonances of order $\le 3$, the only homogeneous degree-1 matrix polynomial invariant under this action is $C(\zeta) \equiv 0$. Thus $J Q_3$ is curl-free, so $Q_3 = X_{W_3}$ for a unique real homogeneous cubic polynomial $W_3$ (reality follows from uniqueness and $\overline{Q_3(\bar\zeta)} = Q_3(\zeta)$).

Conjugating by the exact symplectomorphism $\varphi_1^{W_3}$ eliminates all quadratic terms: $\tilde S := (\varphi_1^{W_3})^{-1} \circ \widehat G_6 \circ \varphi_1^{W_3} = D_{\mathrm{lin}} + \tilde S_3 + O(4)$ is symplectic, so $D\tilde S_3(\zeta)^T J D_{\mathrm{lin}} + D_{\mathrm{lin}}^T J D\tilde S_3(\zeta) = 0$. Splitting $\tilde S_3 = \tilde S_3^{\mathrm{res}} + \tilde S_3^{\mathrm{nr}}$ into unavoidable resonant monomials ($|z_1|^2 z_j, |z_2|^2 z_j$) and non-resonant monomials, the exact same argument shows: (i) the non-resonant homological solution $Q_4$ satisfies $D Q_4^T J + J D Q_4 = 0$, hence $Q_4 = X_{W_4}$ for a unique real homogeneous quartic polynomial $W_4$; and (ii) the resonant part $\tilde S_3^{\mathrm{res}}$ is Hamiltonian with respect to a real function of $(|z_1|^2, |z_2|^2)$ alone, i.e., $D_{\mathrm{lin}}^{-1} \tilde S_3^{\mathrm{res}} = X_{H_4}$ with $H_4 = \frac{1}{2} I^T B I$ ($I_j = |z_j|^2$), forcing $B = B^T \in \mathbb{R}^{2 \times 2}$. Finally, $N(\zeta)$ agrees with $D_{\mathrm{lin}}\zeta + \tilde S_3^{\mathrm{res}}(\zeta)$ through degree 3 since $e^{i(BI)_j} = 1 + i(BI)_j + O(\|\zeta\|^4)$. $\square$

Stage 2 certifies the exact enclosures for $B = B_{G_6}$ (in radians per unit action $I_j = \frac{1}{2}(\zeta_{q,j}^2 + \zeta_{p,j}^2)$):
$$b_{11} \in [-39.38433487,\; -39.3842279], \qquad b_{12} = b_{21} \in [3.675747833,\; 3.675750885],$$
$$b_{22} \in [0.08497139876,\; 0.0849729199], \qquad \det B \in [-16.8577465,\; -16.85765507] < 0,$$
with Kapela–Simó cross-check $\det\!\big(\frac{6}{2\pi} B\big) \in [-15.37242146,\; -15.37233808] \subset [-15.373, -15.372]$, together with the certified vector-field norm bounds
$$\|X_{W_3}(\zeta)\|_\infty \le A_3 \|\zeta\|_\infty^2 \quad (A_3 = 101.688), \qquad \|X_{W_4}(\zeta)\|_\infty \le A_4 \|\zeta\|_\infty^3 \quad (A_4 = 1247.08),$$
and twist matrix norms $\|B\|_\infty \le 43.0601$, $\|B^{-1}\|_\infty \le 2.55433$, $|\det B| \ge 16.8577$, and Euclidean diameter factor $D_B := \frac{1}{2}\max(\|B e_1\|_2, \|B e_2\|_2, \|B(e_1 - e_2)\|_2) \le 21.6048$.

### 3.3 Complex-Polydisk QR-Lohner Enclosure and 1D Cauchy Remainder Bound

Let $D_\rho := \{ \zeta \in \mathbb{C}^4 : \|\zeta\|_\infty \le \rho \}$. In Stage 3, we enclose the complexified flow $\varphi_t(x_* + M\zeta)$ for all $\zeta \in D_{\rho_0}$ ($\rho_0 = 5 \times 10^{-5}$) over $t \in [0, t_{\mathrm{mid}}]$ using a 64-step QR-Lohner affine representation $y(t_n; u) \in c_n + C_n u + B_n [q_n]$ ($u \in ([-1, 1] + i[-1, 1])^4 \supset D_1$, with $B_n$ updated by QR orthogonalization and certified Neumann-series interval inverse $[B_n^{-1}]$), certifying collision clearance ($\Re q_1 \ge 0.99358$, $\Re r_2^2 \ge 0.99073$, $\Re r_3^2 \ge 0.45842$) throughout the complex tube and entry into $\Sigma^-_{\mathrm{ord}}$.

At $t = t_{\mathrm{mid}}$, we solve $q_3(t_{\mathrm{mid}} + \delta\tau(\zeta); \zeta) = 0$ via the complex Newton operator $T_\zeta(\sigma) := \sigma - q_3(t_{\mathrm{mid}} + \sigma; \zeta)/v_3$ ($v_3 = \dot q_3(c_N)$) on the Banach space of bounded holomorphic functions on $D_{\rho_0}$ centered at the linear approximation $\tau_1(\zeta)$. Stage 3 certifies contraction factor $\kappa_\tau \le 0.095099 < 1/2$ and self-mapping radius $R_\tau \le 4.2741 \times 10^{-4}$, yielding a unique holomorphic return time $\tau : D_{\rho_0} \to \mathbb{C}$ and the certified nonlinear $C^0$ enclosure
$$\sup_{\zeta \in D_{\rho_0}} \big\| \widehat G_6(\zeta) - D_{\mathrm{lin}} \zeta \big\|_\infty \le M_{\mathrm{nl}} = 0.0112861.$$

**Lemma 3.3 (Comparison bounds for polynomial flows $\varphi_{\pm 1}^{W_3}, \varphi_{\pm 1}^{W_4}$).**
*For any $\zeta \in \mathbb{C}^4$ with $\|\zeta\|_\infty \le \rho$:*
1. *If $A_3 \rho < 1$, then $\varphi_t^{W_3}(\zeta)$ exists and is holomorphic for $|t| \le 1$ with $\|\varphi_{\pm 1}^{W_3}(\zeta)\|_\infty \le \frac{\rho}{1 - A_3 \rho}$ and $\|\varphi_{\pm 1}^{W_3}(\zeta) - \zeta\|_\infty \le \frac{A_3 \rho^2}{1 - A_3 \rho}$.*
2. *If $2 A_4 \rho^2 < 1$, then $\varphi_t^{W_4}(\zeta)$ exists and is holomorphic for $|t| \le 1$ with $\|\varphi_{\pm 1}^{W_4}(\zeta)\|_\infty \le \frac{\rho}{\sqrt{1 - 2 A_4 \rho^2}}$ and $\|\varphi_{\pm 1}^{W_4}(\zeta) - \zeta\|_\infty \le \frac{A_4 \rho^3}{(1 - 2 A_4 \rho^2)^{3/2}}$.*

*Proof.* Along $t \in [0, 1]$, $u(t) := \|\varphi_{\pm t}^{W_3}(\zeta)\|_\infty$ satisfies the right upper Dini derivative inequality $D^+ u(t) \le \|X_{W_3}(\varphi_{\pm t}^{W_3}(\zeta))\|_\infty \le A_3 u(t)^2$ with $u(0) \le \rho$, integrating to $u(t) \le \frac{\rho}{1 - A_3 \rho t}$; then $\|\varphi_{\pm 1}^{W_3}(\zeta) - \zeta\|_\infty \le \int_0^1 A_3 u(t)^2\,dt \le \frac{A_3 \rho^2}{1 - A_3 \rho}$. For $W_4$, $D^+ u \le A_4 u^3$ integrates to $u(t) \le \frac{\rho}{\sqrt{1 - 2 A_4 \rho^2 t}}$, and $\int_0^1 A_4 u(t)^3\,dt \le \frac{A_4 \rho^3}{(1 - 2 A_4 \rho^2)^{3/2}}$. $\square$

**Lemma 3.4 (1D Cauchy remainder bound).** *If $F : D_{\rho_1} \to \mathbb{C}^4$ is holomorphic, vanishes through degree $3$ at $\zeta = 0$, and satisfies $\sup_{D_{\rho_1}} \|F\|_\infty \le M$, then for all $\zeta \in D_{\rho_1 / 2}$:*
$$\|F(\zeta)\|_\infty \le \frac{2 M}{\rho_1^4}\, \|\zeta\|_\infty^4.$$

*Proof.* Fix $\zeta \in D_{\rho_1/2} \setminus \{0\}$ and define $g(t) := F(t \zeta)$ on $|t| \le R := \rho_1 / \|\zeta\|_\infty \ge 2$. Since $g(t) / t^4$ is holomorphic on $|t| \le R$, Cauchy's integral formula at $t = 1$ gives $g(1) = \frac{1}{2\pi i} \oint_{|t|=R} \frac{g(t)}{t^4 (t - 1)}\,dt$, whence $\|F(\zeta)\|_\infty = \|g(1)\|_\infty \le \frac{M}{R^3(R - 1)} \le \frac{2 M}{R^4} = \frac{2 M}{\rho_1^4} \|\zeta\|_\infty^4$ because $R - 1 \ge R/2$. $\square$

Applying Lemmas 3.3–3.4 at $\rho_1 = 3 \times 10^{-5}$ (and using the 1D Schwarz bound $\|\widehat G_6(\zeta) - D_{\mathrm{lin}} \zeta\|_\infty \le M_{\mathrm{nl}}(\|\zeta\|_\infty / \rho_0)^2$ on $D_{\rho_0}$), Stage 3b certifies $\Phi_{\mathrm{BNF}}(D_{\rho_1}) \subset D_{\rho_0}$, $\|\widetilde G\|_{D_{\rho_1}} \le 7.61994 \times 10^{-3}$, $\|N\|_{D_{\rho_1}} \le 4.24264 \times 10^{-5}$, and hence for all $\zeta \in D_{\rho_1 / 2}$:
$$\|\widetilde G(\zeta) - N(\zeta)\|_\infty \le \widetilde C_4 \|\zeta\|_\infty^4 \qquad (\widetilde C_4 \le 1.89194 \times 10^{16}),$$
together with the real Euclidean ball distortion bound (via $\|\cdot\|_\infty \le \|\cdot\|_2 \le 2\|\cdot\|_\infty$):
$$\|\Phi_{\mathrm{BNF}}(\tilde\zeta) - \tilde\zeta\|_2 \le C_{\mathrm{BNF}} \|\tilde\zeta\|_2^2 \qquad (C_{\mathrm{BNF}} \le 204.148).$$
In particular, any real $\tilde\zeta \in \mathbb{R}^4$ with $\|\tilde\zeta\|_2 \le r(1 - C_{\mathrm{BNF}} r)$ satisfies $\Phi_{\mathrm{BNF}}(\tilde\zeta) \in B_r$.

---

## 4. Rescaled Action-Angle Coordinates and Initial Generating Function

Fix $\alpha := \frac{1}{5}$ and $0 < r \le r_0 = 10^{-63}$. Introduce the **rescaled action** $\hat I := I / r^2$ (so $I = r^2 \hat I$ and $\mu := r^2$), the explicit scaling parameters
$$\delta(r) := c_\delta\, r^{1/5} \;\; \Big(c_\delta = \frac{1}{10}\Big), \qquad \delta_{\mathrm{out}}(r) := c_{\mathrm{out}}\, r^{1/5} \;\; \Big(c_{\mathrm{out}} = \frac{1}{40}\Big), \qquad \gamma(r) := c_\gamma\, r^{11/5} \;\; \big(c_\gamma = 10^{10}\big),$$
and the **interior rescaled action triangle**
$$\hat\Delta_r := \Big\{ (\hat I_1, \hat I_2) \in \mathbb{R}^2 : \hat I_1 \ge \delta(r),\; \hat I_2 \ge \delta(r),\; \hat I_1 + \hat I_2 \le \frac{1}{2} - \delta_{\mathrm{out}}(r) \Big\}.$$
Its area relative to the full ball's action triangle $\hat\Delta_{\mathrm{full}} = \{ \hat I_1 \ge 0, \hat I_2 \ge 0, \hat I_1 + \hat I_2 \le \frac{1}{2} \}$ (area $\frac{1}{8}$) is exactly
$$\frac{\mathrm{vol}_2(\hat\Delta_r)}{\mathrm{vol}_2(\hat\Delta_{\mathrm{full}})} = \big(1 - 4\delta(r) - 2\delta_{\mathrm{out}}(r)\big)^2.$$

Define the action-angle map $\Phi_{\mathrm{AA}}(\theta, r^2 \hat I) := (\sqrt{2 r^2 \hat I_j}\cos\theta_j,\; \sqrt{2 r^2 \hat I_j}\sin\theta_j)_{j=1,2}$. A direct computation gives the exact canonical 1-form identity
$$p \cdot dq + I \cdot d\theta = d\!\left(\frac{1}{2}\, q \cdot p\right), \qquad \det D\Phi_{\mathrm{AA}} \equiv 1.$$
Therefore, the conjugated map $\widehat F_0(\theta, \hat I) = \big(\theta + \beta + r^2 B \hat I + f_0(\theta, \hat I),\; \hat I + \hat g_0(\theta, \hat I)\big)$ in rescaled action-angle coordinates is **exact symplectic**: $\widehat F_0^*(\hat I\,d\theta) - \hat I\,d\theta = d\hat{\mathcal{A}}_0$, with single-valued periodic primitive $\hat{\mathcal{A}}_0$.

Fix $s_0 := 2$ and consider the complex domain $\widehat D(s_0, \frac{1}{4}\delta) := \{ |\Im\theta|_\infty \le s_0,\; \mathrm{dist}_\infty(\hat I, \hat\Delta_r) \le \frac{1}{4}\delta(r) \}$. On $\widehat D(s_0, \frac{1}{4}\delta)$, we have $\Re\hat I_j \ge \frac{3}{4}\delta$, $|\hat I_j| \le \frac{1}{2}$ (as $\delta_{\mathrm{out}} = \frac{1}{4}\delta$), and $\|\Phi_{\mathrm{AA}}(\theta, r^2\hat I)\|_\infty \le \cosh(s_0)\, r \le \rho_1 / 2$. Setting $\Delta\zeta := \widetilde G(\zeta) - N(\zeta)$, we have $\|\Delta\zeta\|_\infty \le E_4 r^4$ ($E_4 := \widetilde C_4 \cosh^4 s_0$) and $|\Im \Omega_j| \le r^2 \|B\|_\infty \frac{1}{4}\delta \le 0.01$, yielding:
1. **Action perturbation:** Using $\hat g_{0,j} = \frac{1}{2r^2}\big((\zeta'_{q,j})^2 - (\zeta^N_{q,j})^2 + (\zeta'_{p,j})^2 - (\zeta^N_{p,j})^2\big)$ and $a^2 - b^2 = (a-b)(2b + a - b)$,
$$\|\hat g_0\|_{s_0, \delta/4} \le C_{\hat g}\, r^3, \qquad C_{\hat g} := E_4 \big(2\cosh(s_0 + 0.01) + E_4 r_0^3\big).$$
2. **Angle perturbation:** Using $w_j = (\zeta_{q,j} + i\zeta_{p,j})/\sqrt{2} = \sqrt{I_j} e^{i\theta_j}$ and $\tilde w_j = (\zeta_{q,j} - i\zeta_{p,j})/\sqrt{2} = \sqrt{I_j} e^{-i\theta_j}$ (valid for all complex $(\theta, I)$), the ratio $e^{2i f_{0,j}} = (w'_j/w^N_j)/(\tilde w'_j/\tilde w^N_j)$ cancels $\sqrt{I'_j/I_j}$ identically. Since $|w'_j - w^N_j|, |\tilde w'_j - \tilde w^N_j| \le \sqrt{2} E_4 r^4$ and $|w^N_j|, |\tilde w^N_j| \ge \sqrt{\frac{3}{4}\delta}\, r\, e^{-(s_0 + 0.01)}$, certifying $\eta_f := \frac{\sqrt{2} E_4 e^{s_0+0.01}}{\sqrt{3/4}} \frac{r^3}{\sqrt{\delta}} \le \frac{1}{4}$ and using $|\log(1+z)| \le \frac{4}{3}|z|$ for $|z| \le \frac{1}{4}$ gives
$$\|f_0\|_{s_0, \delta/4} \le C_f\, \frac{r^3}{\sqrt{\delta(r)}}, \qquad C_f := \frac{4\sqrt{2}\, E_4\, e^{s_0 + 0.01}}{3\sqrt{3/4}}.$$

**Lemma 4.1 (Initial exact symplectic generating function $\hat S_0$).**
*On $\widehat D(s_0, \frac{1}{8}\delta)$, the map $\widehat F_0$ is generated by $\hat S_0(\theta, \hat I') = \theta \cdot \hat I' + \hat h_0(\hat I') + \hat u_0(\theta, \hat I')$, where $\hat h_0(\hat I') := \beta \cdot \hat I' + \frac{r^2}{2} \hat I'^T B \hat I'$ and $\hat u_0$ is holomorphic, $2\pi$-periodic in $\theta$, and satisfies*
$$\|\hat u_0\|_{s_0, \delta/8} \le \varepsilon_0^{\mathrm{ub}}(r) := C_{u_0} c_\delta^{-1/2}\, r^{29/10},$$
*with $C_{u_0} := 2(\pi + s_0) C_{\hat g} \sqrt{\delta(r_0)} + C_f + r_0^2 \|B\|_\infty C_{\hat g} \sqrt{\delta(r_0)}$.*

*Proof.* By Cauchy's estimate on $\widehat D(s_0, \frac{3}{16}\delta)$, $\|D_{\hat I}\hat g_0\|_\infty \le \frac{32 C_{\hat g} r^3}{\delta} \le \frac{1}{2}$ (certified in Stage 4), so $\hat I + \hat g_0(\theta, \hat I) = \hat I'$ uniquely defines a holomorphic inverse $\hat I(\theta, \hat I')$ on $\widehat D(s_0, \frac{1}{8}\delta)$ with $|\hat I - \hat I'|_\infty \le C_{\hat g} r^3$. Because $\widehat F_0$ is exact symplectic, the 1-form $\alpha_0 := (\hat I - \hat I')\,d\theta + (\theta' - \theta - \omega_0(\hat I'))\,d\hat I'$ is closed; moreover, on any loop $\gamma$ of constant $\hat I'$ in $\mathbb{T}^2$, $\oint_\gamma (\hat I - \hat I')\,d\theta = \oint_\gamma \hat I\,d\theta - \oint_\gamma \hat I'\,d\theta' = 0$ because $\theta'(\theta, \hat I') - \theta$ is $2\pi$-periodic in $\theta$. Thus $\alpha_0 = d\hat u_0$ for a single-valued $2\pi$-periodic holomorphic function $\hat u_0$ normalized by $\hat u_0(0, \hat I_c) = 0$ at the centroid $\hat I_c = (\frac{1}{6}, \frac{1}{6}) \in \hat\Delta_r$. Integrating $\alpha_0$ along the two-segment path $(0, \hat I_c) \to (\theta, \hat I_c) \to (\theta, \hat I')$ (which remains inside the convex domain $B_{\mathbb{C}}(\hat\Delta_r, \frac{1}{8}\delta)$, with $|\hat I'_j - \frac{1}{6}| \le \frac{1}{2}$ and $|\theta_j| \le \pi + s_0$ on the fundamental domain $|\Re\theta_j| \le \pi$) yields the stated bound. $\square$

---

## 5. Self-Contained Quantitative Generating-Function KAM Theorem

Let $\tau := 3$, and define the Diophantine frequency set inside $\Omega_r := \beta + r^2 B(\hat\Delta_r)$:
$$\Omega^* := \big\{ \omega \in \Omega_r : |m \cdot \omega - 2\pi \ell| \ge \gamma(r)\, |m|_1^{-3} \;\;\forall\, m \in \mathbb{Z}^2 \setminus \{0\},\; \ell \in \mathbb{Z} \big\}, \qquad \hat\Omega^* := r^{-2}(\Omega^* - \beta) \subset B(\hat\Delta_r).$$
Fix the geometric domain schedule (for $k \ge 0$):
$$s_k := \frac{s_0}{2}(1 + 2^{-k}) \searrow s_\infty = 1, \qquad \delta_k := \frac{s_k - s_{k+1}}{4} = \frac{1}{8}\, 2^{-k}, \qquad K_k := K_0\, 4^k \;\; (K_0 = 192),$$
$$\hat\rho_k := \hat\rho_0(r)\, 256^{-k}, \qquad \hat\rho_0(r) := \frac{c_\gamma}{4\pi M_B K_0^4}\, r^{1/5}, \qquad \Lambda := 2^{14} = 16384,$$
where $M_B := \frac{5}{4} \|B\|_\infty$ and $L_B := \frac{4}{3} \|B^{-1}\|_\infty$. Stage 5 certifies $\hat\rho_0(r) \le \frac{1}{8}\delta(r)$, so $\hat u_0$ is holomorphic on $\widehat D(s_0, \hat\rho_0(r))$.

### 5.1 2D Complex Fourier Estimates and Homological Solver

**Lemma 5.1 (Fourier tail and small-divisor bounds).**
*Let $\hat u(\theta, \hat I')$ be holomorphic on $\mathbb{T}^2_s \times D$ with $\|\hat u\|_{s, D} \le \varepsilon$, where $D = B_{\mathbb{C}}(\mathcal{I}, \hat\rho)$, $\omega = \nabla \hat h : D \to \mathbb{C}^2$ satisfies $\omega(\mathcal{I}) = \Omega^*$, $\|D\omega\|_\infty \le M_B \mu$, and $K^4 M_B \mu \hat\rho \le \frac{\gamma}{4\pi}$, $K M_B \mu \hat\rho \le \frac{1}{4}$. Let $\bar{\hat u}(\hat I') := \hat u(0, \hat I')$ (the $m = 0$ Fourier coefficient), $\hat u_{\le K}(\theta, \hat I') := \sum_{0 < |m|_1 \le K} \hat u_m(\hat I') e^{i m \cdot \theta}$, and $\hat u_{> K} := \hat u - \bar{\hat u} - \hat u_{\le K}$. Then for $0 < \delta \le \min(1, s/2)$:*
1. *Tail bound:* $\|\hat u_{> K}\|_{s-\delta, D} \le \tau_{\mathrm{tail}}(K, \delta)\, \varepsilon$, where
$$\tau_{\mathrm{tail}}(K, \delta) := 4 e^{-(K+1)\delta} \frac{(K+1)(1 - e^{-\delta}) + e^{-\delta}}{(1 - e^{-\delta})^2} \le \frac{16}{\delta^2}(K\delta + 2) e^{-K\delta}.$$
2. *Homological solution:* The trigonometric polynomial $\hat w(\theta, \hat I') := -\sum_{0 < |m|_1 \le K} \frac{\hat u_m(\hat I')}{e^{i m \cdot \omega(\hat I')} - 1} e^{i m \cdot \theta}$ solves $\hat w(\theta + \omega(\hat I'), \hat I') - \hat w(\theta, \hat I') = -\hat u_{\le K}(\theta, \hat I')$ identically on $\mathbb{C}^2 \times D$, is holomorphic on $\mathbb{T}^2_{s-\delta} \times D$, and satisfies
$$\|\hat w\|_{s-\delta, D} \le \frac{365}{\gamma \delta^5}\, \varepsilon.$$

*Proof.* Shifting contours $\theta_j \mapsto \theta_j - i\,\mathrm{sgn}(m_j) s$ gives $|\hat u_m(\hat I')| \le \varepsilon e^{-|m|_1 s}$. Because $\#\{m \in \mathbb{Z}^2 : |m|_1 = n\} = 4n$ for every $n \ge 1$, summing $\sum_{n > K} 4n e^{-n\delta}$ explicitly gives (1) (using $1 - e^{-\delta} \ge \delta/2$ for $0 < \delta \le 1$). For (2), every $\hat I' \in D$ lies within $\hat\rho$ of some $\hat I_* \in \mathcal{I}$ with $\omega_* = \omega(\hat I_*) \in \Omega^*$. Writing $m \cdot \omega(\hat I') = m \cdot \omega_* + \Delta$, we have $|\Delta| \le |m|_1 M_B \mu \hat\rho \le \min(\frac{1}{4}, \frac{\gamma}{4\pi |m|_1^3})$, while $|e^{i m \cdot \omega_*} - 1| = 2|\sin(m \cdot \omega_*/2)| \ge \frac{2}{\pi} \gamma |m|_1^{-3}$. Since $|e^{i\Delta} - 1| \le |\Delta| e^{|\Delta|} \le e^{1/4}|\Delta| < \frac{1}{\pi}\gamma |m|_1^{-3}$, the triangle inequality gives $|e^{i m \cdot \omega(\hat I')} - 1| \ge \frac{1}{\pi}\gamma |m|_1^{-3}$ on all of $D$. Therefore
$$\|\hat w\|_{s-\delta, D} \le \frac{\pi \varepsilon}{\gamma} \sum_{n=1}^\infty 4 n \cdot n^3 e^{-n\delta} \le \frac{4\pi \varepsilon}{\gamma}\left[\left(\frac{4}{e\delta}\right)^4 + \int_0^\infty x^4 e^{-\delta x}\,dx\right] = \frac{4\pi \varepsilon}{\gamma \delta^5}\left[\left(\frac{4}{e}\right)^4 \delta + 24\right] \le \frac{365}{\gamma \delta^5}\, \varepsilon,$$
because $x \mapsto x^4 e^{-\delta x}$ is unimodal with maximum $(4/(e\delta))^4$ and $4\pi((4/e)^4 + 24) < 360.6 < 365$ (verified in `verify_all.py`). $\square$

### 5.2 Exact Single-Step Generating-Function Composition Identity

**Lemma 5.2 (Exact composition & cancellation identity).**
*Let $\widehat F : (\theta, \hat I) \mapsto (\theta', \hat I')$ be generated by $\hat S(\theta, \hat I') = \theta \cdot \hat I' + \hat h(\hat I') + \hat u(\theta, \hat I')$ ($\omega := \nabla \hat h$), and let $\Phi : (\tilde\theta, \tilde{\hat I}) \mapsto (\theta, \hat I)$ be generated by $\hat W(\theta, \tilde{\hat I}) = \theta \cdot \tilde{\hat I} + \hat w(\theta, \tilde{\hat I})$, where $\hat w$ solves $\hat w(\psi + \omega(\tilde{\hat I}'), \tilde{\hat I}') - \hat w(\psi, \tilde{\hat I}') = -\hat u_{\le K}(\psi, \tilde{\hat I}')$. Suppose that for $(\tilde\theta, \tilde{\hat I}') \in \widehat D_+$ the implicit system*
$$\theta = \tilde\theta - \partial_{\hat I}\hat w(\theta, \tilde{\hat I}), \qquad \theta' = \theta + \omega(\hat I') + \partial_{\hat I}\hat u(\theta, \hat I'),$$
$$\hat I' = \tilde{\hat I}' + \partial_\theta \hat w(\theta', \tilde{\hat I}'), \qquad \tilde{\hat I} = \tilde{\hat I}' + \partial_\theta \hat u(\theta, \hat I') + \partial_\theta \hat w(\theta', \tilde{\hat I}') - \partial_\theta \hat w(\theta, \tilde{\hat I})$$
*has a unique holomorphic solution $(\theta, \tilde{\hat I}, \hat I', \theta')$ staying in the analyticity domain of $\hat u, \hat w, \hat h$. Then $\widehat F_+ := \Phi^{-1} \circ \widehat F \circ \Phi$ is generated on $\widehat D_+$ by $\hat S_+(\tilde\theta, \tilde{\hat I}') = \tilde\theta \cdot \tilde{\hat I}' + \hat h_+(\tilde{\hat I}') + \hat u_+(\tilde\theta, \tilde{\hat I}')$, where $\hat h_+(\tilde{\hat I}') := \hat h(\tilde{\hat I}') + \bar{\hat u}(\tilde{\hat I}')$ and*
$$\begin{aligned}
\hat u_+(\tilde\theta, \tilde{\hat I}') &= \big[\hat u(\theta, \hat I') - \hat u(\theta, \tilde{\hat I}')\big] + \big[\hat w(\theta', \tilde{\hat I}') - \hat w(\theta + \omega(\tilde{\hat I}'), \tilde{\hat I}')\big] \\
&\quad - \big[\hat w(\theta, \tilde{\hat I}) - \hat w(\theta, \tilde{\hat I}') - \partial_{\hat I}\hat w(\theta, \tilde{\hat I})\cdot(\tilde{\hat I} - \tilde{\hat I}')\big] \\
&\quad + \big[\hat h(\hat I') - \hat h(\tilde{\hat I}') - \nabla\hat h(\hat I')\cdot(\hat I' - \tilde{\hat I}')\big] \\
&\quad - \partial_{\hat I}\hat u(\theta, \hat I')\cdot(\hat I' - \tilde{\hat I}') + \hat u_{> K}(\theta, \tilde{\hat I}').
\end{aligned}$$
*Moreover, $\tilde{\hat I} - \tilde{\hat I}'$ satisfies the exact cancellation identity*
$$\tilde{\hat I} - \tilde{\hat I}' = \big[\partial_\theta\hat u(\theta, \hat I') - \partial_\theta\hat u(\theta, \tilde{\hat I}')\big] + \big[\partial_\theta\hat w(\theta', \tilde{\hat I}') - \partial_\theta\hat w(\theta + \omega(\tilde{\hat I}'), \tilde{\hat I}')\big] - \big[\partial_\theta\hat w(\theta, \tilde{\hat I}) - \partial_\theta\hat w(\theta, \tilde{\hat I}')\big] + \partial_\theta\hat u_{> K}(\theta, \tilde{\hat I}').$$

*Proof.* Substituting the third equation into the fourth gives $\hat I = \tilde{\hat I} + \partial_\theta\hat w(\theta, \tilde{\hat I}) = \hat I' + \partial_\theta\hat u(\theta, \hat I')$, so the system is equivalent to $\Phi(\tilde\theta, \tilde{\hat I}) = (\theta, \hat I)$, $\widehat F(\theta, \hat I) = (\theta', \hat I')$, and $\Phi(\tilde\theta', \tilde{\hat I}') = (\theta', \hat I')$ with $\tilde\theta' := \theta' + \partial_{\hat I}\hat w(\theta', \tilde{\hat I}')$. From the three exact 1-form generating equations $\hat I\,d\theta + \theta'\,d\hat I' = d\hat S(\theta, \hat I')$, $\hat I\,d\theta + \tilde\theta\,d\tilde{\hat I} = d\hat W(\theta, \tilde{\hat I})$, and $\hat I'\,d\theta' + \tilde\theta'\,d\tilde{\hat I}' = d\hat W(\theta', \tilde{\hat I}')$, subtracting the Legendre-rearranged second and third identities from the first yields $\tilde{\hat I}\,d\tilde\theta + \tilde\theta'\,d\tilde{\hat I}' = d\hat S_+$, where
$$\hat S_+ := \hat S(\theta, \hat I') - (\theta - \tilde\theta)\cdot\tilde{\hat I} - \hat w(\theta, \tilde{\hat I}) - \theta'\cdot(\hat I' - \tilde{\hat I}') + \hat w(\theta', \tilde{\hat I}').$$
Using the exact algebraic identity $\theta\cdot\hat I' - (\theta - \tilde\theta)\cdot\tilde{\hat I} - \theta'\cdot(\hat I' - \tilde{\hat I}') = \tilde\theta\cdot\tilde{\hat I}' + (\tilde\theta - \theta)\cdot(\tilde{\hat I} - \tilde{\hat I}') - (\theta' - \theta)\cdot(\hat I' - \tilde{\hat I}')$, substituting $\theta' - \theta = \nabla\hat h(\hat I') + \partial_{\hat I}\hat u(\theta, \hat I')$ and $\tilde\theta - \theta = \partial_{\hat I}\hat w(\theta, \tilde{\hat I})$, and inserting the homological equation at $\psi = \theta$:
$$\hat w(\theta + \omega(\tilde{\hat I}'), \tilde{\hat I}') - \hat w(\theta, \tilde{\hat I}') = -\hat u(\theta, \tilde{\hat I}') + \bar{\hat u}(\tilde{\hat I}') + \hat u_{> K}(\theta, \tilde{\hat I}')$$
cancels $\bar{\hat u}(\tilde{\hat I}')$ into $\hat h_+$ and produces the displayed six-term formula identically. Differentiating the homological equation with respect to $\theta$ and inserting it into $\tilde{\hat I} - \tilde{\hat I}'$ yields the second identity. Because $(\tilde\theta, \tilde{\hat I}')$ are independent coordinates on $\widehat D_+$, $\tilde{\hat I}\,d\tilde\theta + \tilde\theta'\,d\tilde{\hat I}' = d\hat S_+$ immediately implies $\partial_{\tilde\theta}\hat S_+ = \tilde{\hat I}$ and $\partial_{\tilde{\hat I}'}\hat S_+ = \tilde\theta'$. $\square$

### 5.3 Single-Step Quantitative Estimate and Inductive Convergence

**Lemma 5.3 (Single KAM step).** *Under the hypotheses of Lemma 5.1, set $W := \frac{365\,\varepsilon}{\gamma \delta^5}$, $\chi := \frac{W}{\delta \hat\rho}$, and $T := \tau_{\mathrm{tail}}(K, \delta)\,\varepsilon$. Assume $100\chi \le \frac{1}{2}$, $M_B \mu \hat\rho + \frac{4\varepsilon}{\hat\rho} \le \delta$, $\frac{2 L_B \varepsilon}{\mu \hat\rho} \le \frac{1}{8}\hat\rho$, and $\gamma \delta^5 \le 1$. Then:*
1. *The implicit system of Lemma 5.2 is a $\frac{1}{2}$-contraction in the weighted max-norm $\|(\Delta\theta, \Delta\tilde{\hat I}, \Delta\hat I')\|_w := \max(\frac{|\Delta\theta|_\infty}{\delta}, \frac{|\Delta\tilde{\hat I}|_\infty}{\hat\rho/4}, \frac{|\Delta\hat I'|_\infty}{\hat\rho/4})$ on $\widehat D(s - 4\delta, \frac{1}{2}\hat\rho)$.*
2. *The updated perturbation satisfies*
$$\|\hat u_+\|_{s - 4\delta, \hat\rho/2} \le (1 + 192\chi^2)\left(\frac{8760}{\gamma \delta^6 \hat\rho}\,\varepsilon^2 + \frac{3\cdot 365^2 M_B \mu}{\gamma^2 \delta^{12}}\,\varepsilon^2 + T\right).$$
3. *On $B_{\mathbb{C}}(\mathcal{I}, \frac{1}{2}\hat\rho)$, $\omega_+ = \omega + \nabla\bar{\hat u}$ satisfies $\|\nabla\bar{\hat u}\|_\infty \le \frac{2\varepsilon}{\hat\rho}$ and $\|D^2\bar{\hat u}\|_\infty \le \frac{12\varepsilon}{\hat\rho^2}$, and for every $\omega_* \in \Omega^*$ there is a unique $\hat I_*^+ \in B_{\mathbb{R}}(\hat I_*, \frac{1}{8}\hat\rho)$ solving $\omega_+(\hat I_*^+) = \omega_*$, with $|\hat I_*^+ - \hat I_*|_\infty \le \frac{2 L_B \varepsilon}{\mu \hat\rho}$.*

*Proof.* On $\widehat D(s - 2\delta, \frac{3}{4}\hat\rho)$, 1D/2D Cauchy estimates give $\|\partial_\theta\hat w\|_\infty \le \frac{W}{\delta}$, $\|\partial_{\hat I}\hat w\|_\infty \le \frac{4W}{\hat\rho}$, $\|\partial_{\theta\theta}^2\hat w\|_\infty \le \frac{3W}{\delta^2}$, $\|\partial_{\theta\hat I}^2\hat w\|_\infty \le \frac{8W}{\delta\hat\rho}$, $\|\partial_{\hat I\hat I}^2\hat w\|_\infty \le \frac{48W}{\hat\rho^2}$, $\|\partial_\theta\hat u\|_\infty \le \frac{\varepsilon}{2\delta}$, $\|\partial_{\hat I}\hat u\|_\infty \le \frac{4\varepsilon}{\hat\rho}$, and $\|\partial_{\theta\hat I}^2\hat u\|_\infty \le \frac{4\varepsilon}{\delta\hat\rho}$ (where matrix $\infty$-norms sum over both indices: $2+1=3$ for pure Hessians and $1+1=2$ for mixed Hessians). Since $\omega(\mathcal{I}) = \Omega^* \subset \mathbb{R}^2$, on $B_{\mathbb{C}}(\mathcal{I}, \frac{3}{4}\hat\rho)$ we have $|\Im\omega(\hat I')|_\infty \le M_B \mu \hat\rho$, so $M_B \mu \hat\rho + \frac{4\varepsilon}{\hat\rho} \le \delta$ keeps $\theta'$ inside $|\Im\theta'|_\infty \le s - 2\delta$. Computing the weighted Lipschitz constants of the three fixed-point equations gives row bounds $20\chi, 30\chi, 80\chi \le 100\chi \le \frac{1}{2}$ and self-mapping bounds $\le 10\chi \le 1$, proving (1).

For (2), applying Taylor's integral remainder $f(b) - f(a) - f'(b)(b-a) = -\int_0^1 t\, (b-a)^T D^2 f(a + t(b-a))(b-a)\,dt$ to the third and fourth terms of Lemma 5.2 and the Mean Value Theorem to the remaining terms gives
$$\|\hat u_+\|_{s-4\delta, \hat\rho/2} \le S + \frac{48 W}{\hat\rho^2} |\tilde{\hat I} - \tilde{\hat I}'|_\infty^2, \qquad S := \frac{24 \varepsilon W}{\delta \hat\rho} + \frac{3 M_B \mu W^2}{\delta^2} + T.$$
From the second identity of Lemma 5.2 (using $\|\partial_{\theta\hat I}^2 \hat w\|_\infty \le 8\chi \le \frac{1}{2}$ and $\|\partial_\theta \hat u_{>K}\|_{s-2\delta} \le T/\delta$),
$$|\tilde{\hat I} - \tilde{\hat I}'|_\infty \le 2\left[\frac{16 \varepsilon W}{\delta^2 \hat\rho} + \frac{3 M_B \mu W^2}{\delta^3} + \frac{T}{\delta}\right] \le \frac{2}{\delta}\, S.$$
Since $S \le \varepsilon \le W$, substituting gives $\frac{48 W}{\hat\rho^2} |\tilde{\hat I} - \tilde{\hat I}'|_\infty^2 \le 192 \left(\frac{W}{\delta\hat\rho}\right)\left(\frac{S}{\delta\hat\rho}\right) S \le 192\chi^2 S$, proving (2). Finally, Cauchy's estimates on $\bar{\hat u}$ and Newton's contraction theorem on $B_{\mathbb{R}}(\hat I_*, \frac{1}{4}\hat\rho)$ prove (3). $\square$

**Theorem 5.4 (Inductive KAM convergence with uniform $\lambda(r)$-scaling).**
*Define $Q(r) := 2.02\left(\frac{8760}{\gamma(r) \delta_0^6 \hat\rho_0(r)} + \frac{3\cdot 365^2 M_B r^2}{\gamma(r)^2 \delta_0^{12}}\right)$, $\varepsilon_k^*(r) := \frac{1}{Q(r) \Lambda^{k+2}} (1/4)^{2^k}$, and $\lambda(r) := (r / r_0)^{1/2} \in (0, 1]$. For every $0 < r \le r_0 = 10^{-63}$, all hypotheses of Lemma 5.3 hold at every step $k \ge 0$, and the iterated generating functions satisfy*
$$\|\hat u_k\|_{s_k, \hat\rho_k} \le \lambda(r)\, \varepsilon_k^*(r) \qquad \forall\, k \ge 0.$$
*Consequently, the symplectic conjugations $\Psi_k := \Phi_0 \circ \dots \circ \Phi_{k-1}$ and frequency preimages $\hat\omega_k^{-1} : \hat\Omega^* \to \mathcal{I}_k$ ($\hat\omega_k := r^{-2}(\omega_k - \beta)$) define maps $\hat E_k(\theta, \hat\omega) := \Psi_k(\theta, \hat\omega_k^{-1}(\hat\omega))$ converging uniformly on $\mathbb{T}^2 \times \hat\Omega^*$ to a continuous map $\hat E_\infty$ whose images $\mathcal{T}_{\hat\omega} := \hat E_\infty(\mathbb{T}^2 \times \{\hat\omega\})$ are real-analytic $\widehat F_0$-invariant two-tori with $\widehat F_0(\hat E_\infty(\theta, \hat\omega)) = \hat E_\infty(\theta + \beta + r^2\hat\omega, \hat\omega)$.*

*Proof.* Because $Q(r) \propto r^{-12/5}$ and $\varepsilon_0^{\mathrm{ub}}(r) \propto r^{29/10}$, their product scales as $r^{1/2}$:
$$Q(r)\Lambda^2 \varepsilon_0^{\mathrm{ub}}(r) = \left(\frac{r}{r_0}\right)^{1/2} Q(r_0)\Lambda^2 \varepsilon_0^{\mathrm{ub}}(r_0) \le \frac{1}{4}\, \lambda(r),$$
since Stage 5 Gate 5.2 certifies $E_0(r_0) = Q(r_0)\Lambda^2 \varepsilon_0^{\mathrm{ub}}(r_0) \le 0.0706 < \frac{1}{4}$. Thus the base case $k = 0$ holds: $\|\hat u_0\|_{s_0, \hat\rho_0} \le \lambda(r)\,\varepsilon_0^*(r)$.

Assume the bound holds at step $k$. By Gate 5.3, $\chi_k \le \frac{1}{48\Lambda^2 \cdot 4} < 2 \times 10^{-11}$, so $100\chi_k \le \frac{1}{2}$ and $1 + 192\chi_k^2 \le 1.01$. Since $\delta_k^{-6}\hat\rho_k^{-1} = \Lambda^k \delta_0^{-6}\hat\rho_0^{-1}$ and $\delta_k^{-12} = 4096^k \delta_0^{-12} \le \Lambda^k \delta_0^{-12}$, the quadratic part of Lemma 5.3(2) satisfies
$$1.01(\text{Term A} + \text{Term B}) \le \frac{1}{2} Q(r) \Lambda^k \big(\lambda(r)\varepsilon_k^*(r)\big)^2 = \lambda(r)^2 \frac{1}{2\Lambda} \varepsilon_{k+1}^*(r) \le \frac{1}{2}\lambda(r)\,\varepsilon_{k+1}^*(r)$$
because $\lambda(r)^2 \le \lambda(r)$. For the linear UV tail, setting $a := K_0 \delta_0 = 24$, Stage 5 Gate 5.1 certifies $f(0) := 1.01 \cdot \frac{32\Lambda}{\delta_0^2}(a + 2)(4 e^{-a}) \le 0.1332 < 1$ and $\frac{f(k+1)}{f(k)} \le 8(4 e^{-a}) \le 1.21 \times 10^{-9} < 1$, whence $1.01\, \tau_{\mathrm{tail}}(K_k, \delta_k) \le \frac{1}{2\Lambda} (1/4)^{2^k}$ for every $k \ge 0$, giving $1.01\, T_k \le \frac{1}{2}\lambda(r)\,\varepsilon_{k+1}^*(r)$. Summing gives $\|\hat u_{k+1}\|_{s_{k+1}, \hat\rho_{k+1}} \le \lambda(r)\,\varepsilon_{k+1}^*(r)$.

The total Hessian drift across all steps satisfies (using $\frac{256^2}{\Lambda} = 4$ and $\sum_{k=0}^\infty 4^k (1/4)^{2^k} < 0.6$):
$$\sum_{k=0}^\infty \|D\hat\omega_{k+1} - D\hat\omega_k\|_\infty \le \sum_{k=0}^\infty \frac{12\,\lambda(r)\,\varepsilon_k^*(r)}{r^2 \hat\rho_k^2} \le \eta_H(r)\, \|B^{-1}\|_\infty^{-1}, \qquad \eta_H(r) := \eta_{H,0}\, \lambda(r),$$
where Gate 5.4 certifies $\eta_{H,0} \le 1.2772 \times 10^{-5} < 0.25$, maintaining $\|D\omega_k\|_\infty \le M_B r^2$ and $\|(D\omega_k)^{-1}\|_\infty \le L_B r^{-2}$ for all $k \ge 0$. Because $\hat\rho_{k+1} = \frac{1}{256}\hat\rho_k$ and $|\hat I_*^{(k+1)} - \hat I_*^{(k)}|_\infty \le \frac{1}{8}\hat\rho_k$, we have $D_{k+1} \subset B_{\mathbb{C}}(\mathcal{I}_k, \frac{1}{4}\hat\rho_k) \subset \frac{1}{2} D_k$. Finally, $\|\Phi_k - \mathrm{id}\|_{s_{k+1}, \hat\rho_{k+1}}$ and $|\hat I_*^{(k+1)} - \hat I_*^{(k)}|_\infty$ are summable, and for each fixed $\hat\omega \in \hat\Omega^*$ the maps $\theta \mapsto \hat E_k(\theta, \hat\omega)$ converge uniformly on the strip $|\Im\theta|_\infty \le s_\infty = 1$ to a real-analytic embedding $\hat E_\infty(\cdot, \hat\omega)$ satisfying $\widehat F_0(\hat E_\infty(\theta, \hat\omega)) = \hat E_\infty(\theta + \beta + r^2 \hat\omega, \hat\omega)$ by passing to the limit in $\widehat F_0 \circ \Psi_k = \Psi_k \circ \widehat F_k$ as $\varepsilon_k \to 0$. $\square$

---

## 6. Elementary Global Injectivity, Containment in $B_r$, and Certified Volume Fraction

We now establish the Lebesgue measure lower bound using only elementary multivariable calculus — without appealing to Whitney's extension theorem, Rademacher's theorem, or the isodiametric inequality.

**Lemma 6.1 (Global injectivity of $\Phi_j$).** *For every $j \ge 0$, the real exact symplectic map $\Phi_j : \mathbb{T}^2 \times D_{j+1}^{\mathbb{R}} \to \mathbb{T}^2 \times D_j^{\mathbb{R}}$ is globally injective, with $\det D\Phi_j \equiv 1$.*

*Proof.* Suppose $\Phi_j(\tilde\theta_1, \tilde{\hat I}_1) = \Phi_j(\tilde\theta_2, \tilde{\hat I}_2) = (\theta, \hat I)$ in $\mathbb{T}^2 \times \mathbb{R}^2$. Then $\tilde{\hat I}_1 + \partial_\theta \hat w_j(\theta, \tilde{\hat I}_1) = \hat I = \tilde{\hat I}_2 + \partial_\theta \hat w_j(\theta, \tilde{\hat I}_2)$. Since $|\partial_\theta \hat w_j|_\infty \le \frac{W_j}{\delta_j} = \chi_j \hat\rho_j \le \frac{1}{200}\hat\rho_j$, the triangle inequality yields $|\tilde{\hat I}_1 - \tilde{\hat I}_2|_\infty \le \frac{1}{100}\hat\rho_j$. Hence the entire straight line segment $[\tilde{\hat I}_1, \tilde{\hat I}_2]$ lies inside $B_{\mathbb{R}}(\mathcal{I}_j, \frac{1}{4}\hat\rho_j + \frac{1}{100}\hat\rho_j) \subset B_{\mathbb{R}}(\mathcal{I}_j, \frac{3}{4}\hat\rho_j)$, where $\|\partial_{\theta\hat I}^2 \hat w_j\|_\infty \le 8\chi_j < \frac{1}{2}$. By the Mean Value Theorem on $[\tilde{\hat I}_1, \tilde{\hat I}_2]$, $|\tilde{\hat I}_1 - \tilde{\hat I}_2|_\infty \le \frac{1}{2}|\tilde{\hat I}_1 - \tilde{\hat I}_2|_\infty$, forcing $\tilde{\hat I}_1 = \tilde{\hat I}_2 =: \tilde{\hat I}$. Substituting $\tilde{\hat I}$ and $\theta$ into $\tilde\theta_m = \theta + \partial_{\hat I}\hat w_j(\theta, \tilde{\hat I}) \pmod{2\pi\mathbb{Z}^2}$ gives $\tilde\theta_1 = \tilde\theta_2$. $\square$

**Lemma 6.2 (Global bi-Lipschitz injectivity of $\hat\omega_k$).** *For every $k \ge 0$, the rescaled frequency map $\hat\omega_k : D_k^{\mathbb{R}} \to \mathcal{W}_k := \hat\omega_k(D_k^{\mathbb{R}})$ is a global $C^\infty$ diffeomorphism onto an open set $\mathcal{W}_k \supset \hat\Omega^*$, with $|\det D\hat\omega_k(\hat I)| \le (1 + \eta_H(r))^2 |\det B|$ everywhere on $D_k^{\mathbb{R}}$.*

*Proof.* Write $\hat\omega_k(\hat I) = B\hat I + \sum_{j=0}^{k-1} \psi_j(\hat I)$ where $\psi_j := r^{-2}\nabla\bar{\hat u}_j$. Fix any $\hat I_1, \hat I_2 \in D_k^{\mathbb{R}}$ and let $\Delta := |\hat I_1 - \hat I_2|_\infty$. For each $0 \le j \le k-1$, because $D_k^{\mathbb{R}} \subset B_{\mathbb{R}}(\mathcal{I}_j, \frac{1}{4}\hat\rho_j)$:
- If $\Delta < \frac{1}{2}\hat\rho_j$, then the segment $[\hat I_1, \hat I_2]$ lies in $B_{\mathbb{R}}(\mathcal{I}_j, \frac{3}{4}\hat\rho_j) \subset D_j^{\mathbb{R}}$, so MVT gives $|\psi_j(\hat I_1) - \psi_j(\hat I_2)|_\infty \le \|D\psi_j\|_\infty \Delta \le \frac{12\varepsilon_j}{r^2\hat\rho_j^2}\Delta$.
- If $\Delta \ge \frac{1}{2}\hat\rho_j$, the triangle inequality gives $|\psi_j(\hat I_1) - \psi_j(\hat I_2)|_\infty \le 2\|\psi_j\|_\infty \le \frac{4\varepsilon_j}{r^2\hat\rho_j} \le \frac{8\varepsilon_j}{r^2\hat\rho_j^2}\Delta$.

In both cases $|\psi_j(\hat I_1) - \psi_j(\hat I_2)|_\infty \le \frac{12\varepsilon_j}{r^2\hat\rho_j^2}\Delta$. Summing over $j < k$ yields
$$|\hat\omega_k(\hat I_1) - \hat\omega_k(\hat I_2)|_\infty \ge \big(1 - \eta_H(r)\big)\|B^{-1}\|_\infty^{-1} \Delta > 0 \qquad (\Delta > 0),$$
so $\hat\omega_k$ is globally injective on the open set $D_k^{\mathbb{R}}$. Since $D\hat\omega_k(\hat I) = B\big(I_2 + B^{-1}(D\hat\omega_k(\hat I) - B)\big)$ with $\|B^{-1}(D\hat\omega_k - B)\|_\infty \le \eta_H(r) < 1$, $D\hat\omega_k$ is everywhere invertible and $|\det D\hat\omega_k(\hat I)| \le |\det B|(1 + \eta_H(r))^2$ (using $|\det(I_2 + E)| \le (1 + \|E\|_\infty)^2$ for $2 \times 2$ matrices, since each eigenvalue of $I_2 + E$ has modulus $\le 1 + \|E\|_\infty$). By the Inverse Function Theorem, $\hat\omega_k : D_k^{\mathbb{R}} \to \mathcal{W}_k$ is a global $C^\infty$ diffeomorphism. $\square$

**Proposition 6.3 (Volume lower bound via outer regularity and classical change of variables).**
*Let $\mathcal{K}_r := \Phi_{\mathrm{BNF}}\big(\Phi_{\mathrm{AA}}(r^2 \text{-scaled } \hat E_\infty(\mathbb{T}^2 \times \hat\Omega^*))\big) \subset \mathbb{R}^4$. Then $\mathcal{K}_r \subset B_r$ strictly, and*
$$\mathrm{vol}_4(\mathcal{K}_r) \ge \frac{4\pi^2\, r^4\, \mathrm{vol}_2(\hat\Omega^*)}{(1 + \eta_H(r))^2\, |\det B|}.$$

*Proof.* First, for every $(\theta, \hat\omega) \in \mathbb{T}^2 \times \hat\Omega^*$, the total rescaled action displacement from $\hat I_*^{(0)} = B^{-1}\hat\omega \in \hat\Delta_r$ satisfies
$$|\hat I_{\mathrm{torus}}(\theta, \hat\omega) - \hat I_*^{(0)}|_\infty \le \Delta_{\mathrm{act}}(r) := \sum_{k=0}^\infty \left(\frac{W_k}{\delta_k} + \frac{2 L_B \varepsilon_k}{r^2 \hat\rho_k}\right).$$
Stage 5 Gate 5.5 certifies $\Delta_{\mathrm{act}}(r) \le \frac{1}{2}\delta(r)$ (so $\hat I_1, \hat I_2 \ge \frac{1}{2}\delta(r) > 0$, strictly away from the coordinate axes) and $4\Delta_{\mathrm{act}}(r) + 2 C_{\mathrm{BNF}} r \le 2\delta_{\mathrm{out}}(r)$, whence $\|\tilde\zeta\|_2^2 = 2 r^2 (\hat I_1 + \hat I_2) \le r^2(1 - 2\delta_{\mathrm{out}} + 4\Delta_{\mathrm{act}}) \le r^2(1 - 2 C_{\mathrm{BNF}} r) \le r^2(1 - C_{\mathrm{BNF}} r)^2$. By Section 3.3, $\Phi_{\mathrm{BNF}}(\tilde\zeta) \in B_r$, proving $\mathcal{K}_r \subset B_r$ strictly.

Second, because $\Phi_{\mathrm{BNF}}$ and $\Phi_{\mathrm{AA}}$ are exact symplectic (hence volume-preserving, $|\det D(\Phi_{\mathrm{BNF}} \circ \Phi_{\mathrm{AA}})| \equiv 1$) and $I = r^2\hat I$ scales 4D volume by $r^4$, we have $\mathrm{vol}_4(\mathcal{K}_r) = r^4\, \mathrm{vol}_4(\hat E_\infty(\mathbb{T}^2 \times \hat\Omega^*))$. Since $\mathbb{T}^2 \times \hat\Omega^*$ is compact and $\hat E_\infty$ is continuous, $K_\infty := \hat E_\infty(\mathbb{T}^2 \times \hat\Omega^*)$ is compact. Fix any $\epsilon > 0$ and choose an open set $V \supset K_\infty$ with $\mathrm{vol}_4(V) < \mathrm{vol}_4(K_\infty) + \epsilon$. Because $\hat E_k \to \hat E_\infty$ uniformly on $\mathbb{T}^2 \times \hat\Omega^*$, choose $k$ large enough that $\hat E_k(\mathbb{T}^2 \times \hat\Omega^*) \subset V$. By Lemmas 6.1 and 6.2, $\hat E_k = \Phi_0 \circ \dots \circ \Phi_{k-1} \circ (\mathrm{id}, \hat\omega_k^{-1})$ is a global $C^\infty$ diffeomorphism on the open set $\mathbb{T}^2 \times \mathcal{W}_k$, so $U_k := \hat E_k^{-1}(V) \subset \mathbb{T}^2 \times \mathcal{W}_k$ is an open neighborhood of $\mathbb{T}^2 \times \hat\Omega^*$ mapped diffeomorphically into $V$, with $|\det D\hat E_k(\theta, \hat\omega)| = |\det D\hat\omega_k(\hat\omega_k^{-1}(\hat\omega))|^{-1} \ge (1 + \eta_H(r))^{-2}|\det B|^{-1}$. By the classical change-of-variables formula:
$$\mathrm{vol}_4(V) \ge \mathrm{vol}_4(\hat E_k(U_k)) = \int_{U_k} |\det D\hat E_k|\,d\theta\,d\hat\omega \ge \int_{\mathbb{T}^2 \times \hat\Omega^*} \frac{d\theta\,d\hat\omega}{(1 + \eta_H(r))^2|\det B|} = \frac{4\pi^2\,\mathrm{vol}_2(\hat\Omega^*)}{(1 + \eta_H(r))^2|\det B|}.$$
Letting $\epsilon \to 0^+$ completes the proof. $\square$

**Lemma 6.4 (Elementary Diophantine complement measure bound for $\tau = 3$).**
*The excluded frequency complement $\Omega_r \setminus \Omega^*$ satisfies*
$$\mathrm{vol}_2(\Omega_r \setminus \Omega^*) \le \gamma(r)\left[ 8\sqrt{2}\,\zeta(3)\, D_B\, r^2 \left(1 + \frac{\gamma(r)}{\pi}\right) + \frac{2\sqrt{2}\,\pi}{3} D_B^2\, r^4 \right].$$

*Proof.* Because $\Omega_r = \beta + r^2 B(\hat\Delta_r)$ has Euclidean diameter at most $D_B r^2$, for each $m \in \mathbb{Z}^2 \setminus \{0\}$ the linear functional $\omega \mapsto m \cdot \omega$ maps $\Omega_r$ into an interval of length at most $\|m\|_2 D_B r^2 \le |m|_1 D_B r^2$. Any integer $\ell$ for which $\{ \omega \in \Omega_r : |m \cdot \omega - 2\pi \ell| < \gamma |m|_1^{-3} \}$ is non-empty lies within $\gamma |m|_1^{-3} \le \gamma$ of that interval, so at most $N(m) \le 1 + \frac{|m|_1 D_B r^2 + 2\gamma}{2\pi}$ values of $\ell$ occur. Each such strip has Euclidean width $\frac{2\gamma |m|_1^{-3}}{\|m\|_2} \le \frac{2\sqrt{2}\gamma}{|m|_1^4}$ and intersects $\Omega_r$ in area at most $(D_B r^2) \cdot \frac{2\sqrt{2}\gamma}{|m|_1^4}$. Summing over $m \in \mathbb{Z}^2 \setminus \{0\}$ using $\#\{|m|_1 = n\} = 4n$, $\sum_{n=1}^\infty n^{-3} = \zeta(3)$, and $\sum_{n=1}^\infty n^{-2} = \frac{\pi^2}{6}$ gives
$$\mathrm{vol}_2(\Omega_r \setminus \Omega^*) \le \sum_{n=1}^\infty 4n \left(1 + \frac{\gamma}{\pi} + \frac{n D_B r^2}{2\pi}\right) \frac{2\sqrt{2}\, D_B r^2\, \gamma}{n^4},$$
which simplifies directly to the stated bound. $\square$

### 6.1 Completion of Proof of Theorem 1.2

Dividing Proposition 6.3 by $\mathrm{vol}_4(B_r) = \frac{\pi^2}{2} r^4$ and noting $\mathrm{vol}_2(\hat\Omega^*) = r^{-4}\big(\mathrm{vol}_2(\Omega_r) - \mathrm{vol}_2(\Omega_r \setminus \Omega^*)\big)$ with $\mathrm{vol}_2(\Omega_r) = \frac{1}{8}|\det B| r^4 (1 - 4\delta - 2\delta_{\mathrm{out}})^2$ yields
$$\frac{\mathrm{vol}_4(\mathcal{K}_r)}{\mathrm{vol}_4(B_r)} \ge \frac{\big(1 - 4\delta(r) - 2\delta_{\mathrm{out}}(r)\big)^2 - D_{\mathrm{frac}}(r)}{\big(1 + \eta_H(r)\big)^2}, \qquad D_{\mathrm{frac}}(r) := \frac{8\,\mathrm{vol}_2(\Omega_r \setminus \Omega^*)}{|\det B|\, r^4}.$$
Using the elementary inequality $\frac{1 - X}{1 + Y} \ge 1 - X - Y$ (valid for all $X \in [0, 1], Y \ge 0$, since $(1-X) - (1-X-Y)(1+Y) = Y(X+Y) \ge 0$), $(1 - A)^2 \ge 1 - 2A$, and $\lambda(r) = (r/r_0)^{1/2} \le (r/r_0)^{1/5}$ for $0 < r \le r_0$, we obtain for every $0 < r \le r_0$:
$$\frac{\mathrm{vol}_4(\mathcal{K}_r)}{\mathrm{vol}_4(B_r)} \ge 1 - \big(K_{\mathrm{shell}} + K_{\mathrm{dioph}} + K_{\mathrm{jac}}\big)\, r^{1/5},$$
where $K_{\mathrm{shell}} = 8 c_\delta + 4 c_{\mathrm{out}} = 0.9$, $K_{\mathrm{dioph}}$ comes from Lemma 6.4 (with $\zeta(3)$ rigorously bounded above by $\sum_{n=1}^{200} n^{-3} + \frac{1}{2 \cdot 200^2}$), and $K_{\mathrm{jac}} = (2\eta_{H,0} + \eta_{H,0}^2)/r_0^{1/5}$. Stage 5 Gate 5.6 certifies
$$K_{\mathrm{shell}} = 0.9, \qquad K_{\mathrm{dioph}} \le 1.3943524 \times 10^{12}, \qquad K_{\mathrm{jac}} \le 1.01691 \times 10^8,$$
$$K_{\mathrm{total}} = K_{\mathrm{shell}} + K_{\mathrm{dioph}} + K_{\mathrm{jac}} \le 1.3944541 \times 10^{12} < 1.5 \times 10^{12},$$
and $c(r_0) = 1 - 1.5 \times 10^{12} \cdot 10^{-63/5} \ge 0.623217 > 0$. By Proposition 2.3, every torus in $\mathcal{K}_r$ is an $F$-invariant two-torus contained strictly in $B_r$ carrying minimal quasiperiodic motion. This completes the proof of Theorem 1.2. $\blacksquare$

---

## 7. Reproducibility and Verification Summary

Running `python3 verify_all.py` executes the entire six-stage computer-assisted verification fresh from scratch (zero cached files) using pure Python, `mpmath.iv`, `numpy`, and `scipy`, certifying:
1. Exact integer identities $S_6^T J S_6 = J$ and $S_6^6 = I_4$, and point residual $\|G_6(x_{\mathrm{mid}}) - x_{\mathrm{mid}}\|_\infty \le 3.8389 \times 10^{-24}$.
2. Krawczyk fixed-point certification of $x_* \in X_* = x_{\mathrm{mid}} + [-10^{-21}, 10^{-21}]^4$, ellipticity, order-4 Birkhoff non-resonance, certified $B_{G_6}$ with $\det B_{G_6} < 0$, and Kapela–Simó cross-check $\det D_F \in [-15.37242146, -15.37233808] \subset [-15.373, -15.372]$.
3. Complex-polydisk QR-Lohner enclosure on $D_{5 \times 10^{-5}}$, crossing-time contraction ($\kappa_\tau \le 0.0951 < 0.5$), and Birkhoff Cauchy remainder $\widetilde C_4 \le 1.89194 \times 10^{16}$.
4. Every single analytical KAM induction inequality (Gates 5.1–5.6) in 80-digit outward-rounded `mpmath.iv`, certifying $r_0 = 10^{-63}$ and $c(r) = 1 - 1.5 \times 10^{12}\, r^{1/5}$ with $c(r_0) > 0.623$.
5. Independent floating-point `DOP853` verification of $F = P^3 = G_6^6$ and bounded quasiperiodic motion in $B_{10^{-3}}$, plus two negative controls confirming Krawczyk strictly rejects wrong energy ($h + 0.01$) and shifted initial data ($x_{\mathrm{mid}} + 10^{-3} e_1$).

## References

1. T. Kapela and C. Simó, *Rigorous KAM results around arbitrary periodic orbits for Hamiltonian Systems*, `arXiv:1105.3235` (subsequently published in Nonlinearity **30** (2017), 965–986; building on their 2007 linear stability proof cited therein).
2. Sonny, *Dual-Coordinate Validated $C^3$ KAM Certification of Nine Planar Three-Body Periodic Orbits and 768-Bit Closure of the 35-Orbit Catalogue*, Go Check Yourself Archive `gcy-p75-3body-dual-kam-v1` (2026), DOI `10.5281/zenodo.24634224`, `https://gocheckyourself.org/reports/gcy-p75-3body-dual-kam-v1/`.
