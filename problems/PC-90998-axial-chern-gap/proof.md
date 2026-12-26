# Resolution of PC-90998: Asymptotic Optimality of the Clock-and-Shift Model Through Cubic Order

## Abstract

We **prove** the conjecture posed in Physics Commons problem **PC-90998**: for the class of finite-dimensional square-lattice axial nearest-neighbor Bloch Hamiltonians without intracell terms,
$$
H(x,y) = A e^{ix} + A^\dagger e^{-ix} + B e^{iy} + B^\dagger e^{-iy}, \qquad \sup_{(x,y)\in\mathbb{T}^2}\|H(x,y)\|_{\mathrm{op}} \le 1,
$$
with arbitrary finite orbital count $N \ge 2$ and arbitrary complex $N\times N$ matrices $A, B$, the supremal direct gap $G_C$ of a simple highest band of absolute Chern number $C$ satisfies
$$
\lim_{C\to\infty} C^3\left(\frac{\pi}{C} - G_C\right) = \frac{\pi^3}{24}.
$$
The upper bound $\limsup_{C\to\infty} C^3(\pi/C - G_C) \le \pi^3/24$ is achieved by the normalized equal-strength clock-and-shift (weak-flux Harper) family $A = U/4, B = V/4$ of dimension $N = C$, as established in the problem proposal. Our main contribution is the matching universal lower bound
$$
\liminf_{C\to\infty} C^3\left(\frac{\pi}{C} - G_C\right) \ge \frac{\pi^3}{24},
$$
uniform over all finite matrix dimensions $N \ge 2$ and all complex matrices $(A,B)$.

The proof proceeds via a sharp global-to-local Bargmann–Fock rigidity mechanism on magnetic-length patches of radius $r = \sqrt{g}$:
1. We refine the global optical-weight defect into the exact three-term decomposition $D = d + \langle e_+,(J+gI)e_+\rangle + \langle u_1,(J-gI)u_1\rangle = 1 - 2gF - \Delta d$, with $\langle D\rangle = \delta = 1 - gC/\pi$.
2. Splitting the global Poisson potential of $D - \delta$ on $\mathbb{T}^2$ via the torus heat kernel at time $t = g$ separates an $L^\infty$-vanishing long-range potential from a short-range potential with $O(\sqrt{g}\,\delta)$ gradient in $L^1(\mathbb{T}^2)$, yielding a smooth rescaled Coulomb gauge whose transition phase along every radial segment is **identically trivial** ($\overline{\langle u_k(0), u_{k-r\xi}(\xi)\rangle}\,u_{k-r\xi}(0) \equiv u_k(-\xi)$).
3. Applying four-step integration by parts to $L^4 Q = -g^2 H$ against a compactly supported radial weight $\phi_R$ and averaging over a monotone Markov good set $\mathcal{G}_m(K)$ before changing variables $k = k_0 + r\xi$ isolates a single gauge-covariant test vector $W_{\phi_R,K}(k)$ paired against $e_+(k)$, whose rescaled $(J+gI)^{-1}$-norm is uniformly bounded pointwise on $\mathbb{T}^2$.
4. At every good center $k_m \in \mathcal{G}_m^{\mathrm{in}}(K)$, Cauchy–Pompeiu approximation produces a uniformly bounded holomorphic vector-valued function $H_m(w)$ satisfying exact Bargmann–Fock Gram rigidity ($\langle w_{m,p}, w_{m,q}\rangle \to \delta_{pq}$), exact vanishing of the axial anisotropy $X - Y$ on the holomorphic jet, and exact harmonic-oscillator operator rigidity in the $M_0 = (\tilde Q_m(0)+I)^{-1/2}$ norm:
   $$
   \|M_0(\tilde Q_m(0) - 3I)H_m'''(0)\| \to 0, \qquad \|M_0((\bar L \tilde Q_m(0)) H_m''(0) + H_m'''(0))\| \to 0.
   $$
   This forces $\frac{1}{g_m^2}\|(J_m(k_m)+g_m I)^{-1/2} W_{\phi_R,K}(k_m)\|^2 \to 4\|H_m'''(0)\|^2 = 24$, and Cauchy–Schwarz yields $\delta / g^2 \ge 1/24 - o(1)$, proving $\liminf_{C\to\infty} C^3(\pi/C - G_C) \ge \pi^3/24$.

---

## 1. Setup, Orientation Normalization, and Exact Defect Identity

Let $\mathbb{T}^2 = (\mathbb{R}/2\pi\mathbb{Z})^2$ with normalized average $\langle f \rangle := \frac{1}{(2\pi)^2}\int_{\mathbb{T}^2} f(k)\,d^2k$, where $k=(x,y)$. Inner products $\langle a,b\rangle = a^\dagger b$ on $\mathbb{C}^N$ are conjugate-linear in the first argument and linear in the second.

Consider any finite $N \ge 2$ and arbitrary complex $N\times N$ matrices $A, B$ such that
$$
H(x,y) = X(x) + Y(y), \qquad X(x) := A e^{ix} + A^\dagger e^{-ix}, \qquad Y(y) := B e^{iy} + B^\dagger e^{-iy},
$$
satisfies $\sup_{k\in\mathbb{T}^2}\|H(k)\|_{\mathrm{op}} \le 1$, with a simple highest band $\lambda_1(k) > \lambda_2(k) \ge \cdots \ge \lambda_N(k)$, direct gap
$$
g := \min_{k\in\mathbb{T}^2}\big(\lambda_1(k) - \lambda_2(k)\big) > 0,
$$
top eigenprojector $P(k)$ (complement $P^\perp(k) := I - P(k)$), and absolute Chern number
$$
C := \left|\frac{1}{2\pi i}\int_{\mathbb{T}^2} \operatorname{tr}\big(P[P_x, P_y]\big)\,dx\,dy\right| \in \mathbb{Z}_{\ge 1}.
$$

**Orientation normalization ($\eta = +1$).** Replacing $(A,B)$ by $(A, B^\dagger)$ replaces $H(x,y)$ by $H(x,-y)$, preserving $\sup\|H\|_{\mathrm{op}}$, $g$, and $C$ while flipping the sign of $\int_{\mathbb{T}^2}\operatorname{tr}(P[P_x,P_y])\,dx\,dy$. Hence we may assume without loss of generality that the signed Chern number is positive:
$$
\frac{1}{2\pi i}\int_{\mathbb{T}^2} \operatorname{tr}\big(P[P_x,P_y]\big)\,dx\,dy = +C > 0.
$$

For any local smooth unit eigenvector $u(k)$ of $H(k)$ with eigenvalue $\lambda(k) := \lambda_1(k)$, define the gauge-covariant perpendicular derivatives $u_j^\perp := P^\perp \partial_j u$ ($j\in\{x,y\}$), the Berry curvature
$$
F(k) := 2\operatorname{Im}\langle u_x^\perp, u_y^\perp\rangle = \frac{1}{i}\operatorname{tr}\big(P[P_x,P_y]\big), \qquad \langle F\rangle = \frac{C}{2\pi},
$$
and the chiral perpendicular derivatives
$$
e_+ := u_x^\perp + i u_y^\perp, \qquad u_1 := u_x^\perp - i u_y^\perp.
$$
A direct expansion gives
$$
\|e_+\|^2 = \|u_x^\perp\|^2 + \|u_y^\perp\|^2 - 2\operatorname{Im}\langle u_x^\perp, u_y^\perp\rangle = \|u_x^\perp\|^2 + \|u_y^\perp\|^2 - F.
$$
Set
$$
d(k) := 1 - \lambda(k) \ge 0, \qquad Q(k) := I - H(k) \ge 0, \qquad J(k) := \lambda(k) I - H(k) = Q(k) - d(k) I.
$$
Note that $J(k) \ge g P^\perp(k)$ and $J(k) P(k) = 0$. Differentiating $(H - \lambda)u = 0$ once gives $J u_j^\perp = P^\perp (\partial_j H) u$, and differentiating $\lambda = \langle u, Hu\rangle$ twice using $\Delta H = H_{xx} + H_{yy} = -X - Y = -H$ yields the sum-rule identity:
$$
\Delta\lambda + \lambda = 2\sum_{j=x,y} \langle u_j^\perp, J u_j^\perp\rangle.
$$
By the parallelogram identity for the positive semidefinite operator $J - gI \ge 0$ on $P^\perp\mathbb{C}^N$,
$$
2\sum_{j=x,y}\langle u_j^\perp, (J - gI) u_j^\perp\rangle = \langle e_+, (J - gI) e_+\rangle + \langle u_1, (J - gI) u_1\rangle.
$$
Adding $2g\sum_{j=x,y}\|u_j^\perp\|^2 = 2g F + 2g\|e_+\|^2$ and substituting $\lambda = 1 - d$, $\Delta\lambda = -\Delta d$, we obtain the **exact pointwise defect identity**:
$$
\boxed{2g F(k) = 1 - D(k) - \Delta d(k), \qquad D(k) := d(k) + \langle e_+(k), (J(k)+gI) e_+(k)\rangle + \langle u_1(k), (J(k)-gI) u_1(k)\rangle \ge 0.}
\tag{1.1}
$$
Every term in $D(k)$ is smooth, gauge-invariant, and nonnegative on $\mathbb{T}^2$. Averaging (1.1) over $\mathbb{T}^2$ (where $\langle\Delta d\rangle = 0$ and $\langle F\rangle = C/(2\pi)$) gives
$$
\delta := 1 - \frac{gC}{\pi} = \langle D \rangle \ge 0.
\tag{1.2}
$$
In particular $gC \le \pi$ always holds, and $C^3(\pi/C - g) = \pi (Cg)^2 (\delta/g^2)$.

### Main Theorem

**Theorem 1 (Sharp universal lower bound).** *Let $(H_m)_{m\ge 1}$ be any sequence of admissible axial nearest-neighbor Bloch Hamiltonians (of arbitrary finite dimensions $N_m \ge 2$) with direct gaps $g_m > 0$ and absolute Chern numbers $C_m \to \infty$. Then*
$$
\liminf_{m\to\infty} C_m^3\left(\frac{\pi}{C_m} - g_m\right) \ge \frac{\pi^3}{24}.
$$

**Corollary (Resolution of PC-90998).** *Combining Theorem 1 with the clock-and-shift upper bound $\limsup_{C\to\infty} C^3(\pi/C - G_C) \le \pi^3/24$ (Section 8), the limit exists and equals*
$$
\lim_{C\to\infty} C^3\left(\frac{\pi}{C} - G_C\right) = \frac{\pi^3}{24}.
$$

To prove Theorem 1, it suffices to assume that along the sequence $g_m \to 0$ (since $g_m \le \pi/C_m \to 0$) and $\delta_m \le g_m^2$ for all $m$ (for any subsequence with $\delta_m > g_m^2$, either $C_m g_m \le \pi/2$ in which case $C_m^3(\pi/C_m - g_m) \ge \frac{\pi}{2} C_m^2 \to \infty$, or $C_m g_m > \pi/2$ in which case $C_m^3(\pi/C_m - g_m) = \pi(C_m g_m)^2(\delta_m/g_m^2) > \pi^3/4 > \pi^3/24$). Passing to a subsequence realizing $\liminf_{m\to\infty} \delta_m/g_m^2$, we assume
$$
g_m \in (0, 10^{-2}), \qquad g_m \to 0, \qquad \delta_m \le g_m^2, \qquad \lim_{m\to\infty}\frac{\delta_m}{g_m^2} = \Lambda \in [0,1],
\tag{1.3}
$$
and we prove $\Lambda \ge \frac{1}{24}$. Since $C_m g_m = \pi(1-\delta_m) \to \pi$, this immediately gives $\liminf C_m^3(\pi/C_m - g_m) = \pi^3 \Lambda \ge \pi^3/24$.

---

## 2. Elementary A Priori Bounds

Notice that $X(x) = \frac{1}{2}(H(x,y) + H(x,y+\pi))$ and $Y(y) = \frac{1}{2}(H(x,y) + H(x+\pi,y))$, so $\|X(x)\|_{\mathrm{op}} \le 1$ and $\|Y(y)\|_{\mathrm{op}} \le 1$ everywhere. The same applies to their derivatives $X'(x) = X(x+\pi/2)$ and $Y'(y) = Y(y+\pi/2)$, so $\|X'(x)\|_{\mathrm{op}}, \|Y'(y)\|_{\mathrm{op}} \le 1$.

**Lemma 1 (Semiconcavity, matrix shift, and Schur bounds).** *For every admissible Hamiltonian with $g \in (0,1]$ and $\delta \le g^2$:*
1. *(Gradient and Lipschitz control of $\sqrt{d}$)* For every fixed unit vector $v\in\mathbb{C}^N$, $q_v(k) := \langle v, Q(k)v\rangle \ge 0$ satisfies $|\nabla q_v(k)| \le \sqrt{2 q_v(k)}$ and
   $$
   q_v(k_0 + r\xi) \le \left(\sqrt{q_v(k_0)} + \frac{r|\xi|}{\sqrt{2}}\right)^2 \qquad (\xi \in \mathbb{R}^2, \; r := \sqrt{g}).
   \tag{2.1}
   $$
   Consequently, $|\nabla d(k)| \le \sqrt{2 d(k)}$ everywhere, $\sqrt{d(k)}$ is $\frac{1}{\sqrt{2}}$-Lipschitz on $\mathbb{T}^2$, and $\sqrt{d(k_0+r\xi)/g}$ is $\frac{1}{\sqrt{2}}$-Lipschitz in $\xi\in\mathbb{R}^2$.
2. *(Global and local $L^\infty$ bounds on $d$)*
   $$
   \max_{k\in\mathbb{T}^2} d(k) \le \sqrt{32\pi\,\delta} \le 11 g,
   \tag{2.2}
   $$
   and for every $R \ge 4$ and $k_0 \in \mathbb{T}^2$ (provided $4R\sqrt{g} < \pi$),
   $$
   \sup_{|\xi| \le 3R} \frac{d(k_0 + r\xi)}{g} \le \sqrt{\frac{8}{\pi}\int_{|\zeta|\le 4R} \frac{d(k_0 + r\zeta)}{g}\,d^2\zeta}.
   \tag{2.3}
   $$
3. *(Matrix shift inequality)* For every $k=(x,y)\in\mathbb{T}^2$ and $t\in\mathbb{R}$,
   $$
   Q(x+t, y) \le 2 Q(x,y) + t^2 I, \qquad Q(x, y+t) \le 2 Q(x,y) + t^2 I.
   \tag{2.4}
   $$
   Hence for all $\xi, \zeta \in B_{3R} := \{|\cdot| \le 3R\}$,
   $$
   Q(k_0 + r\xi) \le 4 Q(k_0 + r\zeta) + 72 R^2 g I.
   \tag{2.5}
   $$
4. *(Matrix Schur derivative inequality)* For every $k\in\mathbb{T}^2$ and $g \in (0,1]$,
   $$
   X'(x)\left(Q(k) + \frac{g}{2}I\right)^{-1} X'(x) \le \frac{2}{g} Q(k) + I, \qquad Y'(y)\left(Q(k) + \frac{g}{2}I\right)^{-1} Y'(y) \le \frac{2}{g} Q(k) + I.
   \tag{2.6}
   $$

*Proof.*
(1) For any unit direction $n = (\cos\theta, \sin\theta)$, $\partial_n^2 q_v(k) = \langle v, (\cos^2\theta\,X(x) + \sin^2\theta\,Y(y))v\rangle \in [-1,1]$. Hence for all $t\in\mathbb{R}$, $0 \le q_v(k + tn) \le q_v(k) + t\,\partial_n q_v(k) + \frac{1}{2}t^2$. Nonpositivity of the quadratic discriminant yields $|\partial_n q_v(k)| \le \sqrt{2 q_v(k)}$, and taking $t = r|\xi|$, $n = \xi/|\xi|$ gives (2.1). Setting $v = u(k)$ gives $q_v(k) = d(k)$ and (by Hellmann–Feynman) $\nabla q_v(k) = \nabla d(k)$, so $|\nabla d| \le \sqrt{2d}$ and $\sqrt{d}$ is $\frac{1}{\sqrt{2}}$-Lipschitz (at zeros of $d$, $\nabla d = 0$ and $d(k+tn) \le \frac{1}{2}t^2$ directly gives $\sqrt{d(k+tn)} \le |t|/\sqrt{2}$). Rescaling by $r = \sqrt{g}$ preserves the Lipschitz constant: $|\nabla_\xi\sqrt{d(k_0+r\xi)/g}| = r\,g^{-1/2}|\nabla_k\sqrt{d}| \le 1/\sqrt{2}$.

(2) Let $M = \max_{\mathbb{T}^2} d \le 2$, attained at $k_*$. On the disk $|k - k_*| \le \sqrt{M/2} \le 1 < \pi$ (embedded in $\mathbb{T}^2$), $\sqrt{d(k)} \ge \sqrt{M} - \frac{1}{\sqrt{2}}\sqrt{M/2} = \frac{1}{2}\sqrt{M}$, so $d(k) \ge M/4$. Integrating over this disk gives $(2\pi)^2\delta \ge \int_{\mathbb{T}^2} d \ge \pi(M/2)(M/4) = \frac{\pi}{8} M^2$, so $M \le \sqrt{32\pi\delta} < 10.03\sqrt{\delta} \le 11g$. For (2.3), let $M_0 = \sup_{|\xi|\le 3R} d(k_0+r\xi)/g \le 11$, attained at $\xi_* \in B_{3R}$. Since $\sqrt{M_0/2} \le \sqrt{11/2} < 2.4 < R$, the disk $|\zeta - \xi_*| \le \sqrt{M_0/2}$ lies inside $B_{4R}$. On this disk $d(k_0+r\zeta)/g \ge M_0/4$, so $\int_{B_{4R}} (d/g)\,d^2\zeta \ge \frac{\pi}{8} M_0^2$, proving (2.3).

(3) Since $X(x+t) + X(x-t) = 2\cos(t)\,X(x)$ and $Q \ge 0$,
$$
Q(x+t,y) \le Q(x+t,y) + Q(x-t,y) = 2Q(x,y) + 2(1-\cos t)X(x) \le 2Q(x,y) + t^2 I,
$$
using $1-\cos t \le t^2/2$ and $X(x) \le I$. Applying this once in $x$ ($t = r(\xi_1-\zeta_1)$) and once in $y$ ($t = r(\xi_2-\zeta_2)$) yields
$$
Q(k_0+r\xi) \le 4 Q(k_0+r\zeta) + \big(2r^2(\xi_1-\zeta_1)^2 + r^2(\xi_2-\zeta_2)^2\big)I \le 4 Q(k_0+r\zeta) + 2r^2(6R)^2 I = 4 Q(k_0+r\zeta) + 72 R^2 g I.
$$

(4) Set $t = \sqrt{g} \in (0,1]$, $A_t := \frac{1}{2}(Q(x+t,y) + Q(x-t,y)) = Q(k) + (1-\cos t)X(x) \ge 0$, and $B_t := Q(k) + \frac{g}{2}I > 0$. Since $X \le I$ and $1-\cos t \le t^2/2 = g/2$, we have $A_t \le B_t$. Moreover, $\frac{1}{2}(Q(x+t,y) - Q(x-t,y)) = -(\sin t) X'(x)$, so the $2\times 2$ block matrix
$$
\begin{pmatrix} A_t & -(\sin t)X'(x) \\ -(\sin t)X'(x) & A_t \end{pmatrix} = \frac{1}{2}\begin{pmatrix} I & I \\ I & -I \end{pmatrix}\begin{pmatrix} Q(x-t,y) & 0 \\ 0 & Q(x+t,y) \end{pmatrix}\begin{pmatrix} I & I \\ I & -I \end{pmatrix} \ge 0.
$$
For any $\varepsilon > 0$, the Schur complement gives $(\sin t)^2 X'(A_t + \varepsilon I)^{-1} X' \le A_t + \varepsilon I$. By operator antitonicity of inversion ($0 < A_t + \varepsilon I \le B_t + \varepsilon I \implies (B_t+\varepsilon I)^{-1} \le (A_t+\varepsilon I)^{-1}$), letting $\varepsilon\downarrow 0$ yields $(\sin t)^2 X' B_t^{-1} X' \le B_t$. For $t = \sqrt{g} \in (0,1]$, $\sin^2 t \ge t^2 \sin^2(1) > \frac{1}{2} t^2 = \frac{g}{2}$, proving (2.6). The $Y'$ inequality is identical. $\square$

---

## 3. Global Heat-Kernel Split and Exact Radial-Compatible Coulomb Gauge

On $\mathbb{T}^2$, let $K_s(k) = \frac{1}{(2\pi)^2}\sum_{m\in\mathbb{Z}^2} e^{-s|m|^2} e^{im\cdot k} = \frac{1}{4\pi s}\sum_{n\in\mathbb{Z}^2} e^{-|k-2\pi n|^2/(4s)} > 0$ be the torus heat kernel ($s > 0$). Since $D\in C^\infty(\mathbb{T}^2)$ has mean $\delta$, define two global smooth functions on $\mathbb{T}^2$:
$$
\Psi_{\mathrm{short}}(k) := -\int_0^g \big(K_s * (D - \delta)\big)(k)\,ds, \qquad
\Psi_{\mathrm{long}}(k) := -\int_g^\infty \big(K_s * (D - \delta)\big)(k)\,ds,
\tag{3.1}
$$
where $(K_s * f)(k) = \int_{\mathbb{T}^2} K_s(k - k') f(k')\,d^2k'$. In Fourier space, for $m\in\mathbb{Z}^2\setminus\{0\}$,
$$
\widehat{\Psi_{\mathrm{short}}}(m) = -\frac{1 - e^{-g|m|^2}}{|m|^2}\hat D(m), \qquad \widehat{\Psi_{\mathrm{long}}}(m) = -\frac{e^{-g|m|^2}}{|m|^2}\hat D(m),
$$
and both vanish at $m=0$; hence
$$
\Delta_k\big(\Psi_{\mathrm{short}} + \Psi_{\mathrm{long}}\big) = D - \delta \qquad \text{on }\mathbb{T}^2.
\tag{3.2}
$$

**Lemma 2 (Heat-kernel bounds and Coulomb gauge).** *Set $h_{\mathrm{real}}(k) := (d(k) + \Psi_{\mathrm{long}}(k))/g$ and $h_{\mathrm{short}}(k) := \Psi_{\mathrm{short}}(k)/g$. For $g \in (0, 10^{-2})$ and $\delta \le g^2$:*
1. *(Global bounds)*
   $$
   \langle |\nabla_k \Psi_{\mathrm{short}}| \rangle \le 2\sqrt{\pi g}\,\delta, \qquad \|\Psi_{\mathrm{long}}\|_{L^\infty(\mathbb{T}^2)} \le \left(8\log\frac{1}{g} + 5\right)\delta, \qquad \|\nabla_k \Psi_{\mathrm{long}}\|_{L^\infty(\mathbb{T}^2)} \le \frac{30\,\delta}{\sqrt{g}}.
   \tag{3.3}
   $$
   In particular, setting $\gamma_g := (8\log(1/g)+5)g \to 0$,
   $$
   -\gamma_g \le h_{\mathrm{real}}(k) \le 11 + \gamma_g \quad (\forall k\in\mathbb{T}^2), \qquad \langle |h_{\mathrm{real}}| \rangle \le g + \gamma_g, \qquad \left\|\nabla_\xi\frac{\Psi_{\mathrm{long}}(k_0+r\xi)}{g}\right\|_{L^\infty} \le 30g.
   \tag{3.4}
   $$
2. *(Coulomb gauge on $B_{5R}$)* Fix $R \ge 4$ with $5R\sqrt{g} < \pi$. For each $k_0\in\mathbb{T}^2$ and $\xi = (\xi_1,\xi_2)\in B_{5R}$, write $z = \xi_1 + i\xi_2$, $w = z/2$, $L := \partial_{\xi_1} + i\partial_{\xi_2} = 2\partial_{\bar z} = \partial_{\bar w}$, $\bar L := \partial_{\xi_1} - i\partial_{\xi_2} = 2\partial_z = \partial_w$, and define
   $$
   \tilde\Phi_{k_0}(\xi) := \frac{1-\delta}{4}|\xi|^2 - h_{\mathrm{real}}(k_0 + r\xi), \qquad \Phi_{k_0}(\xi) := \tilde\Phi_{k_0}(\xi) - h_{\mathrm{short}}(k_0 + r\xi).
   \tag{3.5}
   $$
   Then $\Delta_\xi \Phi_{k_0}(\xi) = 2g F(k_0 + r\xi)$, and there exists a smooth unit top eigenvector $u_{k_0}(\xi)$ of $H(k_0 + r\xi)$ on $B_{5R}$ (unique up to a single $\xi$-independent phase) whose Berry connection satisfies
   $$
   \langle u_{k_0}(\xi), \partial_{\xi_1} u_{k_0}(\xi)\rangle = -\frac{i}{2}\partial_{\xi_2}\Phi_{k_0}(\xi), \qquad \langle u_{k_0}(\xi), \partial_{\xi_2} u_{k_0}(\xi)\rangle = +\frac{i}{2}\partial_{\xi_1}\Phi_{k_0}(\xi).
   \tag{3.6}
   $$
   Setting $\tilde\Psi_{k_0}(\xi) := e^{\tilde\Phi_{k_0}(\xi)/2} u_{k_0}(\xi)$, we have the exact $\bar\partial$-identity
   $$
   L \tilde\Psi_{k_0}(\xi) = \frac{1}{2}\big(L_\xi h_{\mathrm{short}}(k_0 + r\xi)\big)\tilde\Psi_{k_0}(\xi) + r e^{\tilde\Phi_{k_0}(\xi)/2} e_{+, k_0}(\xi),
   \tag{3.7}
   $$
   where $e_{+,k_0}(\xi) := P^\perp(k_0+r\xi)(\partial_x + i\partial_y)u_{k_0}(\xi)$ is the chiral perpendicular derivative in the $u_{k_0}$ gauge.
3. *(Exact radial gauge compatibility)* For every $k\in\mathbb{T}^2$ and $\xi\in B_{2R}$, letting $k_0 = k - r\xi$,
   $$
   \overline{\langle u_k(0), u_{k_0}(\xi)\rangle}\, u_{k_0}(0) \equiv u_k(-\xi).
   \tag{3.8}
   $$

*Proof.*
(1) Periodizing the planar Gaussian $G_s(x) = \frac{1}{4\pi s} e^{-|x|^2/(4s)}$ gives $\|\nabla K_s\|_{L^1(\mathbb{T}^2)} \le \|\nabla G_s\|_{L^1(\mathbb{R}^2)} = \frac{1}{2\sqrt{s}}\int_0^\infty \frac{1}{2}u^2 e^{-u^2/4}\,du = \frac{\sqrt{\pi}}{2\sqrt{s}}$. Since $\|D - \delta\|_{L^1(\mathbb{T}^2)} \le 2(2\pi)^2\delta$, Young's inequality gives
$$
\langle |\nabla_k \Psi_{\mathrm{short}}| \rangle \le \left(\int_0^g \frac{\sqrt{\pi}}{2\sqrt{s}}\,ds\right)\cdot 2\delta = 2\sqrt{\pi g}\,\delta.
$$
For $\Psi_{\mathrm{long}}$, each Fourier coefficient satisfies $|\hat D(m)| \le \langle D\rangle = \delta$. For $s \in [g,1]$, $\sum_{m\ne 0} e^{-s|m|^2} \le (1 + \sqrt{\pi/s})^2 - 1 \le 8/s$; for $s \ge 1$, $\sum_{m\ne 0} e^{-s|m|^2} \le e^{-(s-1/2)}\sum_{m\ne 0} e^{-|m|^2/2} \le 12 e^{-s}$. Integrating from $g$ to $\infty$ yields $\|\Psi_{\mathrm{long}}\|_{L^\infty} \le \delta(8\log(1/g) + 12/e) \le (8\log(1/g)+5)\delta$. Similarly, for $\nabla_k\Psi_{\mathrm{long}}$, since $\sum_{j=1}^\infty j e^{-s j^2} \le \frac{1}{2s} + \frac{1}{\sqrt{2es}}$, we have $\sum_{m\ne 0}|m|e^{-s|m|^2} \le 2(1+\sqrt{\pi/s})(\frac{1}{s}+\frac{\sqrt{2/e}}{\sqrt{s}}) \le 12 s^{-3/2}$ for $s\in[g,1]$ and $\le 16 e^{-s}$ for $s\ge 1$. Integrating from $g$ to $\infty$ gives $\|\nabla_k\Psi_{\mathrm{long}}\|_{L^\infty} \le \delta(24/\sqrt{g} + 16/e) \le 30\delta/\sqrt{g}$, hence $|\nabla_\xi(\Psi_{\mathrm{long}}/g)| = g^{-1/2}|\nabla_k\Psi_{\mathrm{long}}| \le 30\delta/g \le 30g$. Combining with (2.2) and $\langle d\rangle \le \delta \le g^2$ proves (3.4).

(2) By (1.1) and (3.2), $\Delta_\xi \Phi_{k_0} = (1-\delta) - g\Delta_k(d/g) - g\Delta_k((\Psi_{\mathrm{long}}+\Psi_{\mathrm{short}})/g) = 1 - D - \Delta d = 2g F$. Choose any smooth unit eigenvector $\tilde u$ on the contractible disk $B_{5R}$. Its purely imaginary Berry connection $\tilde A_j = \langle \tilde u, \partial_{\xi_j}\tilde u\rangle$ has the same curvature $\partial_{\xi_1}\tilde A_2 - \partial_{\xi_2}\tilde A_1 = 2i\operatorname{Im}\langle\tilde u_{\xi_1}^\perp, \tilde u_{\xi_2}^\perp\rangle = i g F$ as the 1-form $A = (-\frac{i}{2}\partial_{\xi_2}\Phi_{k_0}, +\frac{i}{2}\partial_{\xi_1}\Phi_{k_0})$. Hence $\tilde A - A = i\,d\theta$ for a smooth real function $\theta$ on $B_{5R}$, and $u_{k_0} := e^{-i\theta}\tilde u$ satisfies (3.6). Now compute
$$
A_1 + i A_2 = -\frac{i}{2}\partial_{\xi_2}\Phi_{k_0} - \frac{1}{2}\partial_{\xi_1}\Phi_{k_0} = -\frac{1}{2} L\Phi_{k_0},
$$
so $L\tilde\Psi_{k_0} = e^{\tilde\Phi_{k_0}/2}\big(\frac{1}{2} L\tilde\Phi_{k_0} + (A_1 + iA_2)\big)u_{k_0} + r e^{\tilde\Phi_{k_0}/2} e_{+,k_0} = \frac{1}{2}(L h_{\mathrm{short}})\tilde\Psi_{k_0} + r e^{\tilde\Phi_{k_0}/2} e_{+,k_0}$, proving (3.7).

(3) Along the segment $\gamma(t) = k_0 + t r\xi$ ($0\le t\le 1$, from $k_0$ to $k$), both $v_1(t) := u_{k_0}(t\xi)$ and $v_2(t) := u_k((t-1)\xi)$ are smooth unit top eigenvectors of $H(\gamma(t))$, so $v_1(t) = e^{i\alpha(t)} v_2(t)$ for a smooth real function $\alpha(t)$. Differentiating gives $i\alpha'(t) = \big(A^{(k_0)}(t\xi) - A^{(k)}((t-1)\xi)\big)\cdot\xi$. Because $h_{\mathrm{real}}$ and $h_{\mathrm{short}}$ depend only on the physical point $\gamma(t)$, their contributions to $A^{(k_0)}(t\xi)$ and $A^{(k)}((t-1)\xi)$ are identical and cancel. The remaining quadratic contribution is $\frac{i}{4}(1-\delta)(-\zeta_2\xi_1 + \zeta_1\xi_2)$, which vanishes identically at both $\zeta = t\xi$ and $\zeta = (t-1)\xi$. Thus $\alpha'(t) \equiv 0$, so $\langle u_k(0), u_{k_0}(\xi)\rangle = e^{i\alpha(1)} = e^{i\alpha(0)} = \langle u_k(-\xi), u_{k_0}(0)\rangle$, which gives (3.8). $\square$

---

## 4. Four-Step Averaged Integration by Parts and Good-Set Localization

Fix $R \ge 4$ and define the explicit radial test function $\phi_R \in C_c^4(B_R)$ (with derivatives through order $4$ vanishing continuously on $\partial B_R$):
$$
\phi_R(\xi) := \frac{6}{\pi R^2}\left(1 - \frac{|\xi|^2}{R^2}\right)^5 \mathbf{1}_{|\xi| < R}.
\tag{4.1}
$$
In the variable $x = |w|^2 = |\xi|^2/4 \in [0, R^2/4)$, write $\phi_R(\xi) = f_R(x)$ with $f_R(x) = \frac{6}{\pi R^2}(1 - 4x/R^2)^5$. Then $d^2\xi = 4\,d^2w$ and
$$
\int_{B_R} \phi_R(\xi)\,d^2\xi = 4\pi\int_0^{R^2/4} f_R(x)\,dx = 1, \qquad \|L^4\phi_R\|_{L^1(B_R)} = \frac{C_\phi}{R^4}
\tag{4.2}
$$
for an absolute constant $C_\phi := \|L^4\phi_1\|_{L^1(B_1)} = 960$ independent of $R$.

For each radius $\rho > 0$ and $k \in \mathbb{T}^2$, define the nonnegative local defect-and-gauge functional
$$
S_\rho(k) := \frac{1}{g^2}\int_{B_\rho} \Big(D(k + r\zeta) + d(k + r\zeta) + \big|L_\zeta h_{\mathrm{short}}(k + r\zeta)\big|\Big)\,d^2\zeta.
\tag{4.3}
$$
Since $|L_\zeta h_{\mathrm{short}}(k+r\zeta)| = \frac{1}{\sqrt{g}}|(\partial_x+i\partial_y)\Psi_{\mathrm{short}}(k+r\zeta)| \le \sqrt{\frac{2}{g}}|\nabla_k\Psi_{\mathrm{short}}(k+r\zeta)|$, Lemma 2(1) and $\delta \le g^2$ yield
$$
\mathbb{E}_{k\in\mathbb{T}^2}[S_\rho(k)] \le \pi\rho^2\left(\frac{\delta}{g^2} + \frac{\langle d\rangle}{g^2} + 2\sqrt{2\pi}\,\frac{\delta}{g^2}\right) \le C_0 \rho^2, \qquad C_0 := \pi(2 + 2\sqrt{2\pi}).
\tag{4.4}
$$
For any threshold $K > 0$, define the two monotone Markov good sets
$$
\mathcal{G}(K) := \{k_0 \in \mathbb{T}^2 : S_{4R}(k_0) \le K\}, \qquad \mathcal{G}^{\mathrm{in}}(K) := \{k \in \mathbb{T}^2 : S_{5R}(k) \le K\}.
\tag{4.5}
$$
By Markov's inequality,
$$
\mathbb{P}\big(\mathbb{T}^2\setminus\mathcal{G}(K)\big) \le \frac{16 C_0 R^2}{K}, \qquad \mathbb{P}\big(\mathbb{T}^2\setminus\mathcal{G}^{\mathrm{in}}(K)\big) \le \frac{25 C_0 R^2}{K}.
\tag{4.6}
$$
Crucially, if $k\in\mathcal{G}^{\mathrm{in}}(K)$ and $\xi\in B_R$, then $B_{4R}(k - r\xi) \subset B_{5R}(k)$, so $S_{4R}(k - r\xi) \le S_{5R}(k) \le K$, hence $\mathbf{1}_{\mathcal{G}(K)}(k - r\xi) \equiv 1$ for every $\xi\in B_R$.

**Lemma 3 (Four-step global-averaged integration by parts and uniform pointwise bound).** *For every fixed $R \ge 4$, $K > 0$, and $g$ small enough that $5R\sqrt{g} < \pi$:*
1. *(Exact averaged identity)*
   $$
   -g^2 \mathbb{E}_{k_0}\left[\mathbf{1}_{\mathcal{G}(K)}(k_0)\int_{B_R}\phi_R(\xi)\lambda(k_0+r\xi)\langle u_{k_0}(0), \tilde\Psi_{k_0}(\xi)\rangle\,d^2\xi\right]
   = \mathcal{E}_d + \mathcal{E}_{\mathrm{short}} + \mathbb{E}_{k\in\mathbb{T}^2}\big\langle W_{\phi_R,K}(k), \, e_{+,k}(0)\big\rangle,
   \tag{4.7}
   $$
   where $e_{+,k}(0) := P^\perp(k)(\partial_x+i\partial_y)u_k(0)$,
   $$
   \mathcal{E}_d := \mathbb{E}_{k_0}\left[\mathbf{1}_{\mathcal{G}(K)}(k_0)\int_{B_R}(L^4\phi_R(\xi))\,d(k_0+r\xi)\langle u_{k_0}(0), \tilde\Psi_{k_0}(\xi)\rangle\,d^2\xi\right],
   \tag{4.8}
   $$
   $$
   \mathcal{E}_{\mathrm{short}} := \frac{1}{2}\sum_{j=0}^3 (-1)^j \mathbb{E}_{k_0}\left[\mathbf{1}_{\mathcal{G}(K)}(k_0)\int_{B_R}(L^{3-j}\phi_R(\xi))\big(L_\xi h_{\mathrm{short}}(k_0+r\xi)\big)\langle u_{k_0}(0), (L^j Q_{k_0}(\xi))\tilde\Psi_{k_0}(\xi)\rangle\,d^2\xi\right],
   \tag{4.9}
   $$
   and at every $k\in\mathbb{T}^2$,
   $$
   W_{\phi_R,K}(k) := e^{-\frac{1}{2}h_{\mathrm{real}}(k)}\,r\,P^\perp(k)\sum_{j=0}^3 (-1)^j (L^j Q(k))^\dagger \hat\chi_{j,K}(k),
   \tag{4.10}
   $$
   $$
   \hat\chi_{j,K}(k) := \int_{B_R} \mathbf{1}_{\mathcal{G}(K)}(k - r\xi)\,\overline{L^{3-j}\phi_R(\xi)}\,e^{\frac{1-\delta}{8}|\xi|^2}\,u_k(-\xi)\,d^2\xi.
   \tag{4.11}
   $$
   Here $(L^j Q(k))^\dagger = \bar L^j Q(k)$ denotes the $\xi$-derivative of $Q(k+r\xi)$ at $\xi=0$: explicitly, $\bar L^0 Q = Q$, $\bar L Q = -r(X'-iY')$, $\bar L^2 Q = -g(X-Y)$, and $\bar L^3 Q = g^{3/2}(X'+iY')$.
2. *(Short-range error bound)* $|\mathcal{E}_{\mathrm{short}}| \le C_R\, g^{5/2}$ for a constant $C_R$ depending only on $R$.
3. *(Uniform pointwise bound)* There exists a constant $M_R < \infty$ depending only on $R$ (independent of $N, A, B, g, K, k$) such that for **every** $k\in\mathbb{T}^2$,
   $$
   \frac{1}{g^2}\left\|(J(k) + gI)^{-1/2} W_{\phi_R,K}(k)\right\|^2 \le M_R.
   \tag{4.12}
   $$

*Proof.*
(1) Since $H(x,y) = X(x)+Y(y)$ has $H_{xy}=0$, $H_{xxxx}=X$, and $H_{yyyy}=Y$, we have $L^4 H(k_0+r\xi) = r^4(\partial_x+i\partial_y)^4 H = g^2 H$, hence $L^4 Q_{k_0}(\xi) = -g^2 H(k_0+r\xi)$. Pairing against the fixed vector $v = u_{k_0}(0)$ and $\tilde\Psi_{k_0}(\xi)$ (which is an eigenvector of $H$ with eigenvalue $\lambda$ and of $Q$ with eigenvalue $d$) gives
$$
\langle v, (L^4 Q_{k_0}(\xi))\tilde\Psi_{k_0}(\xi)\rangle = -g^2\lambda(k_0+r\xi)\langle v, \tilde\Psi_{k_0}(\xi)\rangle.
$$
Multiplying by $\phi_R(\xi)\in C_c^4(B_R)$ and integrating $L$ by parts four times on $B_R$, stopping each term as soon as $L$ hits $\tilde\Psi_{k_0}$ (zero boundary terms since $L^j\phi_R|_{\partial B_R}=0$ for $0\le j\le 3$), yields
$$
-g^2\int_{B_R}\phi_R\lambda\langle v,\tilde\Psi_{k_0}\rangle\,d^2\xi = \int_{B_R}(L^4\phi_R)\,d\,\langle v,\tilde\Psi_{k_0}\rangle\,d^2\xi + \sum_{j=0}^3 (-1)^j\int_{B_R}(L^{3-j}\phi_R)\langle v,(L^j Q_{k_0})L\tilde\Psi_{k_0}\rangle\,d^2\xi.
$$
Substitute (3.7) for $L\tilde\Psi_{k_0}$, multiply by $\mathbf{1}_{\mathcal{G}(K)}(k_0)$, and average over $k_0\in\mathbb{T}^2$. In the $e_{+,k_0}$ sum, change variables $k = k_0 + r\xi$ (so $k_0 = k - r\xi$, and $\tilde\Phi_{k_0}(\xi) = \frac{1-\delta}{4}|\xi|^2 - h_{\mathrm{real}}(k)$ pulls $e^{-\frac{1}{2}h_{\mathrm{real}}(k)}$ outside the $\xi$-integral). Writing $u_{k_0}(\xi) = \omega u_k(0)$ with $\omega = \langle u_k(0), u_{k_0}(\xi)\rangle \in U(1)$ gives $e_{+,k_0}(\xi) = \omega e_{+,k}(0)$, and by exact radial gauge compatibility (3.8), $\bar\omega u_{k_0}(0) = u_k(-\xi)$. Moving $(L^j Q(k))$ to the left of the inner product yields (4.7)–(4.11).

(2) By (3.4), $\|\tilde\Psi_{k_0}(\xi)\| \le e^{R^2/8 + \gamma_g/2} \le 2 e^{R^2/8}$ everywhere on $B_R$. Moreover, $\|Q u\| = d \le 11g$, $\|(L Q)u\| \le 2r = 2\sqrt{g}$, $\|L^2 Q\|_{\mathrm{op}} = g\|X-Y\|_{\mathrm{op}} \le 2g$, and $\|L^3 Q\|_{\mathrm{op}} \le 2g^{3/2}$. Thus $|\langle v, (L^j Q)\tilde\Psi_{k_0}\rangle| \le C_R'\sqrt{g}$ for all $0\le j\le 3$, and by (3.3), $\mathbb{E}_{k_0}\int_{B_R}|L_\xi h_{\mathrm{short}}|\,d^2\xi \le C_R''\delta \le C_R'' g^2$, giving $|\mathcal{E}_{\mathrm{short}}| \le C_R g^{5/2}$.

(3) Fix any $k\in\mathbb{T}^2$. By (3.4), $e^{-\frac{1}{2}h_{\mathrm{real}}(k)} \le 2$. By Minkowski's integral inequality on (4.10)–(4.11), since $|\mathbf{1}_{\mathcal{G}(K)}|\le 1$, it suffices to bound $\frac{1}{\sqrt{g}}\|(J(k)+gI)^{-1/2} P^\perp(k) (\bar L^j Q(k)) u_k(-\xi)\|$ uniformly for all $\xi\in B_R$ and $0\le j\le 3$:
- For $j=3$: $\|\bar L^3 Q\|_{\mathrm{op}} \le 2g^{3/2}$ and $\|(J+gI)^{-1/2}P^\perp\|_{\mathrm{op}} \le (2g)^{-1/2}$, giving $\le \sqrt{2}\,g^{1/2} \le \sqrt{2}$.
- For $j=2$: $\|\bar L^2 Q\|_{\mathrm{op}} = g\|X-Y\|_{\mathrm{op}} \le 2g$, giving $\le \sqrt{2}$.
- For $j=0$: on $P^\perp$, $Q = J + dI \le J + 11g I \le 12(J+gI)$, so $Q(J+gI)^{-1}Q \le 12 Q$. By (2.1) and (2.2) applied to $v = u_k(-\xi)$ (the top eigenvector at $k_0 = k - r\xi$),
  $$
  \langle u_k(-\xi), Q(k) u_k(-\xi)\rangle \le \left(\sqrt{11g} + \frac{rR}{\sqrt{2}}\right)^2 \le C_R^{(0)} g.
  \tag{4.13}
  $$
  Dividing by $g$ yields $\frac{1}{g}\|(J+gI)^{-1/2} P^\perp Q u_k(-\xi)\|^2 \le 12 C_R^{(0)}$.
- For $j=1$: on $P^\perp$, $Q + \frac{g}{2}I \le J + 12gI \le 12(J+gI)$, so $(J+gI)^{-1} \le 12(Q+\frac{g}{2}I)^{-1}$. Using $(X'+iY')(J+gI)^{-1}(X'-iY') \le 2 X'(J+gI)^{-1}X' + 2 Y'(J+gI)^{-1}Y'$ and the Schur bound (2.6),
  $$
  \frac{1}{g}(\bar L Q)^\dagger (J+gI)^{-1}(\bar L Q) \le 24\left(\frac{4}{g} Q(k) + 2I\right),
  $$
  whose expectation in $u_k(-\xi)$ is $\le 24(4 C_R^{(0)} + 2)$ by (4.13).

Summing the four terms gives (4.12) with $M_R$ depending only on $R$. $\square$

---

## 5. Holomorphic Bargmann–Fock Rigidity at Good Centers

Fix $R \ge 4$ and $K > 0$, and consider any sequence of points $k_m \in \mathcal{G}_m(K)$ (so $S_{4R}(k_m) \le K$). Dropping the subscript $k_m$ when unambiguous, write $\tilde\Psi_m(\xi) := \tilde\Psi_{k_m}(\xi)$ on $B_{4R}$, $Q_m(\xi) := Q_m(k_m + r_m\xi)$, $\tilde Q_m(\xi) := Q_m(\xi)/g_m$, and $d_m(\xi) := d_m(k_m + r_m\xi)$. From (2.3) and $S_{4R}(k_m) \le K$,
$$
\sup_{\xi\in B_{3R}} \frac{d_m(\xi)}{g_m} \le \sqrt{\frac{8K}{\pi}}\,g_m^{1/2} \longrightarrow 0 \qquad (m\to\infty),
\tag{5.1}
$$
and by (3.4) and (5.1),
$$
\sup_{\xi\in B_{3R}} |h_{\mathrm{real},m}(k_m + r_m\xi)| \le \sqrt{\frac{8K}{\pi}}\,g_m^{1/2} + \gamma_{g_m} \longrightarrow 0.
\tag{5.2}
$$

On the disk $B_{3R}$, define the Cauchy–Pompeiu decomposition of $\tilde\Psi_m$ in the complex coordinate $z = \xi_1 + i\xi_2 = 2w$:
$$
\tilde\Psi_m(z) = H_m(w) + E_m(z), \qquad H_m(w) := \frac{1}{2\pi i}\oint_{|\zeta|=3R}\frac{\tilde\Psi_m(\zeta)}{\zeta - z}\,d\zeta, \qquad E_m(z) := -\frac{1}{2\pi}\int_{|\zeta|\le 3R}\frac{L_\zeta\tilde\Psi_m(\zeta)}{\zeta - z}\,d^2\zeta.
\tag{5.3}
$$
Here $H_m(w) = \sum_{n=0}^\infty \frac{w^n}{\sqrt{n!}} w_{m,n}$ is holomorphic in $w$ on $\{|w| < 3R/2\}$ (i.e., $z \in B_{3R}$). Since $\|\tilde\Psi_m(\zeta)\| \le 2 e^{9R^2/8}$ on $B_{3R}$, Cauchy's integral formula yields uniform bounds on $B_{5R/2}$:
$$
\sup_{|z|\le 5R/2}\|H_m^{(k)}(w)\| \le C_{R,k}, \qquad \frac{\|w_{m,n}\|}{\sqrt{n!}} \le C_R'\left(\frac{4}{5R}\right)^n \qquad (\forall k,n \ge 0).
\tag{5.4}
$$

To fix the phase of the inner product $\omega_0(k_0) := \langle u_{k_0}(0), w_{m,0}(k_0)\rangle$ in the LHS expectation of Lemma 3, define an auxiliary radial-integrability functional (used solely inside the torus average of (4.7), never inside $\mathcal{G}_m(K)$):
$$
T(k_0) := \frac{1}{g^2}\int_{B_1} \frac{|\nabla_\zeta h_{\mathrm{short}}(k_0 + r\zeta)|}{|\zeta|}\,d^2\zeta + \int_{B_1} \frac{\sqrt{2g F(k_0 + r\zeta) + D(k_0 + r\zeta)}}{|\zeta|}\,d^2\zeta.
\tag{5.5}
$$
Since $\int_{B_1}\frac{d^2\zeta}{|\zeta|} = 2\pi$, Lemma 2(1) and $\mathbb{E}_k[2g F + D] = 1$ give $\mathbb{E}_{k_0}[T(k_0)] \le 2\pi(2\sqrt{\pi} + 1) =: C_2$, independent of $m, R, K$. Thus the set $\mathcal{P}_m(K) := \{k_0\in\mathbb{T}^2 : T_m(k_0) \le K\}$ satisfies $\mathbb{P}(\mathbb{T}^2\setminus\mathcal{P}_m(K)) \le C_2/K$.

**Lemma 4 (Bargmann–Fock Gram rigidity, LHS convergence, and $d$-term bound).** *Along any sequence $k_m \in \mathcal{G}_m(K)$ as $m\to\infty$:*
1. *$\|E_m\|_{L^2(B_{5R/2})} \to 0$; specifically $E_m = E_m^{\mathrm{short}} + E_m^{e_+}$ with $\|E_m^{\mathrm{short}}\|_{L^1(B_{5R/2})} \le C_R K g_m^2$ and $\|E_m^{e_+}\|_{L^2(B_{5R/2})} \le C_R \sqrt{K}\,g_m$.*
2. *For every $p, q \ge 0$, $\langle w_{m,p}, w_{m,q}\rangle \to \delta_{pq}$, and $\sup_{|z|\le 2R}\big|\|H_m(w)\|^2 - e^{|w|^2}\big| \to 0$.*
3. *Let $\omega_0(k_m) := \langle u_{k_m}(0), w_{m,0}\rangle$. Then $|\omega_0(k_m)| \to 1$, $\|u_{k_m}(0) - \overline{\omega_0(k_m)} w_{m,0}\| \to 0$, and*
   $$
   \sup_{\xi\in B_R}\big|\langle u_{k_m}(0), H_m(w_\xi)\rangle - \omega_0(k_m)\big| \longrightarrow 0.
   \tag{5.6}
   $$
   *Moreover, if in addition $k_m \in \mathcal{G}_m(K)\cap\mathcal{P}_m(K)$, then $\omega_0(k_m) \to 1$.*
4. *Consequently, the LHS and $\mathcal{E}_d$ in Lemma 3 satisfy (for a constant $C_R''$ depending only on $R$):*
   $$
   \liminf_{m\to\infty} \operatorname{Re}\mathbb{E}_{k_0}\left[\mathbf{1}_{\mathcal{G}_m(K)}(k_0)\int_{B_R}\phi_R(\xi)\lambda_m(k_0+r_m\xi)\langle u_{k_0}(0),\tilde\Psi_{k_0}(\xi)\rangle\,d^2\xi\right] \ge 1 - \frac{16 C_0 R^2 + C_2 C_R''}{K},
   \tag{5.7}
   $$
   $$
   \limsup_{m\to\infty}\frac{|\mathcal{E}_{d,m}|}{g_m^2} \le \frac{C_\phi}{R^4}\,\Lambda.
   \tag{5.8}
   $$

*Proof.*
(1) By (3.7), $L\tilde\Psi_m = \frac{1}{2}(L h_{\mathrm{short}})\tilde\Psi_m + r_m e^{\tilde\Phi_m/2} e_+$. Split $E_m = E_m^{\mathrm{short}} + E_m^{e_+}$ accordingly. Since $\int_{B_{6R}} \frac{d^2\zeta}{|\zeta|} = 12\pi R$, Young's inequality gives $\|E_m^{\mathrm{short}}\|_{L^1(B_{5R/2})} \le C_R \int_{B_{3R}}|L h_{\mathrm{short}}|\,d^2\zeta \le C_R K g_m^2$, and $\|E_m^{e_+}\|_{L^2(B_{5R/2})} \le C_R \|r_m e^{\tilde\Phi_m/2} e_+\|_{L^2(B_{3R})} \le C_R'\sqrt{\int_{B_{3R}} D_m\,d^2\zeta} \le C_R'\sqrt{K}\,g_m$ (using $2 g_m\|e_+\|^2 \le D_m$). Since $\|E_m\|_{L^\infty(B_{5R/2})} \le \|\tilde\Psi_m\|_{L^\infty} + \|H_m\|_{L^\infty} \le C_R''$, we have $\|E_m\|_{L^2(B_{5R/2})}^2 \le C_R'' \|E_m\|_{L^1(B_{5R/2})} \to 0$.

(2) By (5.2), $\|\tilde\Psi_m(z)\|^2 = e^{\frac{1-\delta_m}{4}|z|^2 - h_{\mathrm{real},m}} \to e^{|w|^2}$ uniformly on $B_{5R/2}$. Combined with $\|E_m\|_{L^2(B_{5R/2})} \to 0$, this yields $\int_{B_{5R/2}} |\|H_m(w)\|^2 - e^{|w|^2}|\,d^2 z \to 0$. Expand $\|H_m(w)\|^2 - e^{|w|^2} = \sum_{p,q\ge 0} c_{p,q}^{(m)} \bar w^p w^q$ with $c_{p,q}^{(m)} = (\langle w_{m,p}, w_{m,q}\rangle - \delta_{pq})/\sqrt{p!q!}$. By (5.4), $|c_{p,q}^{(m)}| \le C_R'''(4/(5R))^{p+q}$. For each angular momentum $\ell = q - p \in \mathbb{Z}$, integrating against $e^{-i\ell\theta}$ over $\theta \in [0,2\pi]$ extracts the radial series $a_\ell^{(m)}(s) := \sum_{n\ge\max(0,-\ell)} c_{n, n+\ell}^{(m)} s^{n + |\ell|/2}$ ($s = |w|^2 \in [0, R^2]$), which converges to $0$ in $L^1([0, R^2])$ while having uniformly bounded derivatives of all orders on $[0, R^2]$. For any fixed $N_0$ and $0\le j\le N_0$, testing $s^{-|\ell|/2} a_\ell^{(m)}(s)$ on $[0, \varepsilon_1]$ against the unique polynomial $\eta_{j,\varepsilon_1}(s)$ of degree $N_0$ satisfying $\int_0^{\varepsilon_1} s^k \eta_{j,\varepsilon_1}(s)\,ds = \delta_{kj}$ ($0\le k\le N_0$) and taking $m\to\infty$ then $\varepsilon_1\downarrow 0$ yields $c_{p,q}^{(m)} \to 0$ for every $p, q \ge 0$. By the geometric tail bound (5.4), $\|H_m(w)\|^2 \to e^{|w|^2}$ uniformly on $B_{2R}$.

(3) For any $\rho \in (0,1)$ and every $\xi \in B_\rho$, the gap bound $Q_m(\xi) \ge g_m P^\perp(\xi)$ and (2.1) give
$$
|\langle u_{k_m}(0), u_{k_m}(\xi)\rangle|^2 \ge 1 - \frac{1}{g_m}\langle u_{k_m}(0), Q_m(\xi) u_{k_m}(0)\rangle \ge 1 - \left(\sqrt{\frac{d_m(0)}{g_m}} + \frac{\rho}{\sqrt{2}}\right)^2.
$$
Averaging over $\xi \in B_\rho$ and using $\|H_m(w_\xi) - \tilde\Psi_m(\xi)\|_{L^2(B_\rho)} \to 0$, $\|H_m(w_\xi) - w_{m,0}\| \le C_R\rho$, (5.1)–(5.2), and $\|w_{m,0}\|\to 1$ gives $\liminf_{m\to\infty} |\omega_0(k_m)|^2 \ge 1 - \rho^2/2 - C_R'\rho$. Letting $\rho\downarrow 0$ yields $|\omega_0(k_m)| \to 1$, hence $\|u_{k_m}(0) - \overline{\omega_0(k_m)} w_{m,0}\|^2 = 1 + \|w_{m,0}\|^2 - 2|\omega_0(k_m)|^2 \to 0$. Combined with $\langle w_{m,0}, w_{m,n}\rangle \to \delta_{0,n}$ and the geometric tail bound (5.4), this proves (5.6).

Now assume additionally $k_m \in \mathcal{G}_m(K)\cap\mathcal{P}_m(K)$, and fix $\rho\in(0,1)$. Along the radial ray $t\mapsto t\xi$ ($0\le t\le 1$), differentiate $\langle u_{k_m}(0), u_{k_m}(t\xi)\rangle$ using (3.6):
$$
\frac{d}{dt}\langle u_{k_m}(0), u_{k_m}(t\xi)\rangle = \langle u_{k_m}(0), P^\perp(t\xi)\partial_t u_{k_m}(t\xi)\rangle + \big(A^{(k_m)}(t\xi)\cdot\xi\big)\langle u_{k_m}(0), u_{k_m}(t\xi)\rangle.
$$
Integrate $t\in[0,1]$ and average over $\xi\in B_\rho$. For the first term, $|\langle u_{k_m}(0), P^\perp(t\xi)\partial_t u_{k_m}(t\xi)\rangle| \le \|P^\perp(t\xi) u_{k_m}(0)\|\cdot |\xi|\sqrt{2g_m F(t\xi) + D_m(t\xi)}$, where $\|P^\perp(t\xi) u_{k_m}(0)\| \le \sqrt{d_m(0)/g_m} + t|\xi|/\sqrt{2}$. Changing variables to polar coordinates $\zeta = t\xi$ gives $\int_{B_\rho}\int_0^1 |\xi|\,g(t\xi)\,dt\,d^2\xi = \int_{B_\rho}\frac{\rho^2-|\zeta|^2}{2|\zeta|}g(\zeta)\,d^2\zeta \le \frac{\rho^2}{2}\int_{B_1}\frac{g(\zeta)}{|\zeta|}\,d^2\zeta$, while $\int_{B_\rho}\int_0^1 t|\xi|^2 g(t\xi)\,dt\,d^2\xi = \int_{B_\rho}\frac{\rho^3-|\zeta|^3}{3|\zeta|}|\zeta| g(\zeta)\,d^2\zeta \le \frac{\rho^3}{3}\int_{B_\rho} g(\zeta)\,d^2\zeta$ carries no $1/|\zeta|$ singularity. Consequently, the average over $B_\rho$ of the $\sqrt{d_m(0)/g_m}$ part is at most $\frac{1}{2\pi}\sqrt{d_m(0)/g_m}\,T_m(k_m) \le \frac{K}{2\pi}\sqrt{d_m(0)/g_m} \to 0$ as $m\to\infty$, while the average of the $t|\xi|/\sqrt{2}$ part is at most $\frac{\rho}{3\sqrt{2}}\cdot\frac{1}{\pi\rho^2}\int_{B_\rho}\sqrt{2g_m F + D_m}\,d^2\zeta \le \frac{\rho}{3\sqrt{2}}\sqrt{\frac{1}{\pi\rho^2}\int_{B_\rho}(2g_m F + D_m)\,d^2\zeta} \to \frac{\rho}{3\sqrt{2}}$ (since $2g_m F + D_m = 1 - \Delta_\zeta(d_m/g_m)$ and $|\nabla_\zeta(d_m/g_m)| \le \sqrt{2d_m/g_m}\to 0$ uniformly on $B_{3R}$).
For the second term ($A^{(k_m)}(t\xi)\cdot\xi$), the quadratic part $\frac{i}{4}(1-\delta)(-\zeta_2\xi_1 + \zeta_1\xi_2)$ vanishes identically on $\zeta = t\xi$. The $h_{\mathrm{real}} = (d + \Psi_{\mathrm{long}})/g_m$ part satisfies $|\nabla_\xi h_{\mathrm{real}}| \le \sqrt{2 d_m/g_m} + 30g_m \to 0$ uniformly on $B_{3R}$ by Lemma 1(1), (3.4), and (5.1). The $h_{\mathrm{short}}$ part averages over $B_\rho$ to at most $\frac{1}{2\pi}\int_{B_1}\frac{|\nabla_\zeta h_{\mathrm{short}}|}{|\zeta|}\,d^2\zeta \le \frac{K}{2\pi} g_m^2 \to 0$ since $T_m(k_m)\le K$.
Altogether, $\limsup_{m\to\infty}\frac{1}{\pi\rho^2}\int_{B_\rho} |\langle u_{k_m}(0), u_{k_m}(\xi)\rangle - 1|\,d^2\xi \le C\rho$. Combining with $\|H_m(w_\xi) - \tilde\Psi_m(\xi)\|_{L^2(B_\rho)}\to 0$, $\|H_m(w_\xi) - w_{m,0}\|\le C_R\rho$, and letting $\rho\downarrow 0$ yields $\omega_0(k_m) = \langle u_{k_m}(0), w_{m,0}\rangle \to 1$.

(4) By part (3), $\sup_{k_0\in\mathcal{G}_m(K)\cap\mathcal{P}_m(K)} \sup_{\xi\in B_R} |\langle u_{k_0}(0), H_{m,k_0}(w_\xi)\rangle - 1| \to 0$. On $\mathcal{G}_m(K)\setminus\mathcal{P}_m(K)$ (whose measure is $\le C_2/K$), the integrand in (5.7) is bounded uniformly by $C_R'' := 2 e^{R^2/8}$. Combining with $\lambda_m \ge 1 - 11g_m$, $\|E_{m,k_0}\|_{L^1(B_R)} \to 0$ uniformly on $\mathcal{G}_m(K)$, $\int_{B_R}\phi_R = 1$, and $\mathbb{P}(\mathcal{G}_m(K)) \ge 1 - 16C_0 R^2/K$ yields (5.7).

For (5.8), part (3) implies $\varepsilon_{m,K,R} := \sup_{k_0\in\mathcal{G}_m(K)}\sup_{\xi\in B_R} |\langle u_{k_0}(0), H_{m,k_0}(w_\xi)\rangle - \omega_0(k_0)| \to 0$ and $\sup_{k_0\in\mathcal{G}_m(K)} |\omega_0(k_0)| \to 1$. Decompose $\langle u_{k_0}(0), \tilde\Psi_{k_0}(\xi)\rangle = \omega_0(k_0) + (\langle u_{k_0}(0), H_{m,k_0}(w_\xi)\rangle - \omega_0(k_0)) + \langle u_{k_0}(0), E_{m,k_0}^{\mathrm{short}}(\xi)\rangle + \langle u_{k_0}(0), E_{m,k_0}^{e_+}(\xi)\rangle$ inside (4.8):
- The first two terms are bounded by $(|\omega_0| + \varepsilon_{m,K,R})\|L^4\phi_R\|_{L^1}\langle d_m\rangle \le (1 + o(1))\frac{C_\phi}{R^4}\delta_m$.
- On $\mathcal{G}_m(K)$, $\sup_{B_R} d_m \le C\sqrt{K}\,g_m^{3/2}$ by (5.1) and $\int_{B_R} d_m \le K g_m^2$, so $\|d_m\|_{L^2(B_R)} \le C' K^{3/4} g_m^{7/4}$.
- Thus the $E_m^{\mathrm{short}}$ term is bounded by $\|L^4\phi_R\|_\infty(\sup_{B_R} d_m)\|E_m^{\mathrm{short}}\|_{L^1} = O_{R,K}(g_m^{7/2})$, and by Cauchy–Schwarz the $E_m^{e_+}$ term is bounded by $\|L^4\phi_R\|_\infty\|d_m\|_{L^2(B_R)}\|E_m^{e_+}\|_{L^2(B_R)} = O_{R,K}(g_m^{11/4})$.

Dividing by $g_m^2$ and letting $m\to\infty$ proves (5.8). $\square$

---

## 6. Vanishing of Axial Anisotropy $X - Y$ on the Holomorphic Jet

**Lemma 5 (Anisotropy vanishing at good centers).** *Along any sequence $k_m \in \mathcal{G}_m(K)$ as $m\to\infty$:*
1. *For every smooth test function $\psi \in C_c^\infty(B_{5R/2})$,*
   $$
   \left\|\int_{B_{5R/2}}\psi(\xi)\big(X_m(k_{m,1}+r_m\xi_1) - Y_m(k_{m,2}+r_m\xi_2)\big)\tilde\Psi_m(\xi)\,d^2\xi\right\|_{\mathbb{C}^{N_m}} \longrightarrow 0.
   \tag{6.1}
   $$
2. *For every $n \ge 0$, $\|(X_m(0) - Y_m(0)) w_{m,n}\| \to 0$ (writing $X_m(0) := X_m(k_{m,1})$, $Y_m(0) := Y_m(k_{m,2})$).*
3. *Consequently,*
   $$
   \sup_{\zeta\in B_{2R}}\big\|(X_m(0)-Y_m(0)) H_m(w_\zeta)\big\| \longrightarrow 0, \qquad \int_{B_{2R}}\big\|(X_m(k_{m,1}+r_m\zeta_1) - Y_m(k_{m,2}+r_m\zeta_2)) u_{k_m}(\zeta)\big\|\,d^2\zeta \longrightarrow 0.
   \tag{6.2}
   $$

*Proof.*
(1) Since $L^2 Q_m(\xi) = -g_m(X_m(k_{m,1}+r_m\xi_1) - Y_m(k_{m,2}+r_m\xi_2))$ and $Q_m(\xi)\tilde\Psi_m(\xi) = d_m(\xi)\tilde\Psi_m(\xi)$, two integrations by parts on $B_{5R/2}$ give the exact vector identity in $\mathbb{C}^{N_m}$:
$$
-g_m\int_{B_{5R/2}}\psi(\xi)(X_m - Y_m)\tilde\Psi_m\,d^2\xi = \int_{B_{5R/2}}(L^2\psi)\,d_m\tilde\Psi_m\,d^2\xi + \int_{B_{5R/2}}(L\psi)\,Q_m(L\tilde\Psi_m)\,d^2\xi - \int_{B_{5R/2}}\psi\,(L Q_m)(L\tilde\Psi_m)\,d^2\xi.
$$
Divide by $g_m$ and bound each of the three terms in $\mathbb{C}^{N_m}$-norm using $S_{4R}(k_m) \le K$ and (3.7):
- Term 1: $\le C_{\psi,R}\int_{B_{5R/2}} (d_m/g_m)\,d^2\xi \le C_{\psi,R} K g_m \to 0$.
- Term 2: For the $h_{\mathrm{short}}$ part of $L\tilde\Psi_m$, $\|Q_m\tilde\Psi_m\| = d_m\|\tilde\Psi_m\| \le C_R g_m$, giving $\le C_{\psi,R}\int|L h_{\mathrm{short}}| \le C_{\psi,R} K g_m^2 \to 0$. For the $e_+$ part, $Q_m \le 2I$ and $\langle e_+, Q_m e_+\rangle = \langle e_+, J_m e_+\rangle + d_m\|e_+\|^2 \le 12 D_m$, so $\|Q_m e_+\| \le \sqrt{24 D_m}$; dividing by $g_m$ and multiplying by $r_m = \sqrt{g_m}$ gives $\le C_{\psi,R} g_m^{-1/2}\int_{B_{5R/2}}\sqrt{D_m}\,d^2\xi \le C_{\psi,R}'\sqrt{K}\,g_m^{1/2} \to 0$.
- Term 3: Since $\|L Q_m\|_{\mathrm{op}} \le 2\sqrt{g_m}$, the $h_{\mathrm{short}}$ part is $\le C_{\psi,R} g_m^{-1/2}\int|L h_{\mathrm{short}}| = O(g_m^{3/2}) \to 0$, and the $e_+$ part is $\le C_{\psi,R}\int\|e_+\|\,d^2\xi \le C_{\psi,R}\int\sqrt{D_m/(2g_m)}\,d^2\xi \le C_{\psi,R}'\sqrt{K}\,g_m^{1/2} \to 0$.

This proves (6.1).

(2) Since $\|(X_m(\xi_1)-Y_m(\xi_2)) - (X_m(0)-Y_m(0))\|_{\mathrm{op}} \le 5R\sqrt{g_m} \to 0$ on $B_{5R/2}$ and $\|E_m\|_{L^1(B_{5R/2})} \to 0$, (6.1) yields $\|(X_m(0)-Y_m(0))\int_{B_{5R/2}}\psi(\xi) H_m(w_\xi)\,d^2\xi\| \to 0$ for every $\psi\in C_c^\infty(B_{5R/2})$. Choose any smooth radial function $\tilde\phi_R \in C_c^\infty(B_R)$ with $\int_{B_R}\tilde\phi_R = 1$ (writing $\tilde\phi_R(\xi) = \tilde f_R(|w|^2)$). For every $n \ge 0$, angular orthogonality and $n$-fold integration by parts give
$$
\int_{B_R}\overline{L^n\tilde\phi_R(\xi)}\,H_m(-w_\xi)\,d^2\xi = 4\pi\frac{(-1)^n}{\sqrt{n!}}\left(\int_0^{R^2/4} x^n \tilde f_R^{(n)}(x)\,dx\right) w_{m,n} = \sqrt{n!}\,w_{m,n}.
\tag{6.3}
$$
(The exact same identity holds with $\phi_R\in C_c^4(B_R)$ for $n \in \{0,1,2,3\}$.) Taking $\psi(\xi) = \overline{L^n\tilde\phi_R(-\xi)} \in C_c^\infty(B_R)$ yields $\|(X_m(0)-Y_m(0)) w_{m,n}\| \to 0$ for every $n \ge 0$.

(3) Using the geometric tail bound (5.4), $\sup_{\zeta\in B_{2R}}\|(X_m(0)-Y_m(0))H_m(w_\zeta)\| \le \sum_{n\le N_0}\frac{R^n}{\sqrt{n!}}\|(X_m(0)-Y_m(0))w_{m,n}\| + C_R''(4/5)^{N_0}$; letting $m\to\infty$ then $N_0\to\infty$ proves the first limit in (6.2). The second follows immediately from $\|H_m - \tilde\Psi_m\|_{L^1(B_{2R})} \to 0$, $e^{-\tilde\Phi_m/2} \le 2$, and $\|(X_m(\zeta_1)-Y_m(\zeta_2)) - (X_m(0)-Y_m(0))\|_{\mathrm{op}} \le 4R\sqrt{g_m} \to 0$. $\square$

---

## 7. Harmonic-Oscillator Operator Rigidity in $M_0$-Norm

Keep $k_m \in \mathcal{G}_m(K)$ fixed as in Sections 5–6, and define the $\xi$-independent positive operator
$$
M_0 := \big(\tilde Q_m(0) + I\big)^{-1/2} = \sqrt{g_m}\,\big(Q_m(k_m) + g_m I\big)^{-1/2}, \qquad \|M_0\|_{\mathrm{op}} \le 1.
\tag{7.1}
$$
By the matrix shift inequality (2.5), for every $\xi, \zeta \in B_{3R}$,
$$
\tilde Q_m(\xi) + I \le C_R^{(1)} \big(\tilde Q_m(\zeta) + I\big), \qquad C_R^{(1)} := 4 + 72 R^2.
\tag{7.2}
$$
In particular, $\|M_0 (\tilde Q_m(\xi) + I)^{1/2}\|_{\mathrm{op}} \le \sqrt{C_R^{(1)}}$ uniformly for all $\xi\in B_{3R}$. Likewise, combining (2.6) and (7.2) (since $Q_m(\xi) + \frac{g_m}{2}I \le Q_m(\xi) + g_m I \le C_R^{(1)}(Q_m(0) + g_m I)$) gives, for every $\xi\in B_{3R}$ and $v\in\mathbb{C}^{N_m}$,
$$
\|M_0 (\partial_{\xi_j}\tilde Q_m(\xi)) v\| \le C_R^{(2)}\|(\tilde Q_m(0) + I)^{1/2} v\|, \qquad \|M_0(\bar L \tilde Q_m(\xi)) v\| \le 2 C_R^{(2)}\|(\tilde Q_m(0) + I)^{1/2} v\|.
\tag{7.3}
$$

**Lemma 6 (Operator rigidity at good centers).** *Along any sequence $k_m \in \mathcal{G}_m(K)$ as $m\to\infty$:*
1. *For every $\xi \in B_{2R}$, $\|(\tilde Q_m(\xi) + I)^{1/2} E_m\|_{L^2(B_{2R})} \to 0$ uniformly in $\xi$, and*
   $$
   \int_{B_{2R}}\int_{B_{2R}} \Big|\big\langle H_m(w_\zeta), \tilde Q_m(\xi) H_m(w_\zeta)\big\rangle - |w_\xi - w_\zeta|^2 e^{|w_\zeta|^2}\Big|\,d^2\zeta\,d^2\xi \longrightarrow 0.
   \tag{7.4}
   $$
2. *In $L^2(B_{3R/2}; \mathbb{C}^{N_m})$,*
   $$
   \|M_0 \tilde Q_m(\xi) H_m(w_\xi)\|_{L^2(B_{3R/2})} \longrightarrow 0, \qquad \big\|M_0(\tilde Q_m(\xi) - I)\big(H_m'(w_\xi) - \bar w_\xi H_m(w_\xi)\big)\big\|_{L^2(B_{3R/2})} \longrightarrow 0.
   \tag{7.5}
   $$
3. *At $\xi = 0$,*
   $$
   \big\|M_0\big(\tilde Q_m(0) - 3I\big) H_m'''(0)\big\| \longrightarrow 0, \qquad \big\|M_0\big((\bar L\tilde Q_m(0)) H_m''(0) + H_m'''(0)\big)\big\| \longrightarrow 0.
   \tag{7.6}
   $$

*Proof.*
(1) Apply $(\tilde Q_m(\xi) + I)^{1/2}$ under the integral sign in (5.3) for $E_m(z)$. By (7.2), it suffices to bound $\|(\tilde Q_m(0)+I)^{1/2} L_\tau\tilde\Psi_m(\tau)\|_{L^1(B_{3R})}$. For the $h_{\mathrm{short}}$ part of $L_\tau\tilde\Psi_m(\tau)$, $\|(\tilde Q_m(0)+I)^{1/2}\tilde\Psi_m(\tau)\| \le C_R$ uniformly on $B_{3R}$ by (4.13), so its $L^1$ norm is $O(K g_m^2)\to 0$. For the $e_+$ part, (7.2) gives
$$
\big\|(\tilde Q_m(0)+I)^{1/2} r_m e_+(\tau)\big\|^2 \le C_R^{(1)}\big\langle e_+(\tau), (Q_m(\tau) + g_m I) e_+(\tau)\big\rangle \le 13 C_R^{(1)} D_m(\tau),
$$
so its $L^1(B_{3R})$ norm is $\le C_R'\sqrt{\int_{B_{3R}} D_m} \le C_R'\sqrt{K}\,g_m \to 0$. Moreover, applying $(\tilde Q_m(\xi)+I)^{1/2}$ to the Cauchy integral for $H_m(w)$ in (5.3) and using (4.13) on $|\zeta| = 3R$ gives the uniform pointwise bound
$$
\sup_{\xi,\zeta\in B_{5R/2}} \big\|(\tilde Q_m(\xi)+I)^{1/2} H_m^{(k)}(w_\zeta)\big\| \le C_{R,k}^{(3)} \qquad (\forall k \ge 0).
\tag{7.7}
$$
Hence $\|(\tilde Q_m(\xi)+I)^{1/2} E_m\|_{L^\infty(B_{2R})} \le C_R^{(4)}$, so $\|(\tilde Q_m(\xi)+I)^{1/2} E_m\|_{L^2(B_{2R})} \to 0$ uniformly in $\xi\in B_{2R}$.

Next, for any $\xi, \zeta \in B_{2R}$, set $\Delta_j := \xi_j - \zeta_j$ ($j=1,2$) and expand the exact trigonometric expectation value $\langle u(\zeta), Q_m(\xi) u(\zeta)\rangle$ around $\zeta$ using $X(\xi_1) = X(\zeta_1)\cos(r\Delta_1) + X'(\zeta_1)\sin(r\Delta_1)$ (and identically for $Y$), together with Hellmann–Feynman $\langle u(\zeta), X'(\zeta_1)u(\zeta)\rangle = -\partial_x d(\zeta)$ and $\langle u(\zeta), (X+Y)u(\zeta)\rangle = 1 - d(\zeta)$:
$$
\begin{aligned}
\frac{\langle u(\zeta), Q_m(\xi) u(\zeta)\rangle}{g_m}
&= \frac{d_m(\zeta)}{g_m} + \langle u(\zeta), X(\zeta_1) u(\zeta)\rangle\frac{1-\cos(r_m\Delta_1)}{g_m} + \langle u(\zeta), Y(\zeta_2) u(\zeta)\rangle\frac{1-\cos(r_m\Delta_2)}{g_m} \\
&\quad + \frac{\partial_x d_m(\zeta)\sin(r_m\Delta_1) + \partial_y d_m(\zeta)\sin(r_m\Delta_2)}{g_m}.
\end{aligned}
$$
Write $\frac{1-\cos(r_m\Delta_j)}{g_m} = \frac{1}{2}\Delta_j^2 + O(R^4 g_m)$, decompose $X\Delta_1^2 + Y\Delta_2^2 = \frac{1}{2}(X+Y)|\Delta|^2 + \frac{1}{2}(X-Y)(\Delta_1^2-\Delta_2^2)$, and observe that:
- $d_m(\zeta)/g_m \to 0$ uniformly on $B_{2R}$ by (5.1);
- $|\partial_x d_m(\zeta)\sin(r_m\Delta_1)|/g_m \le 4R\sqrt{2 d_m(\zeta)/g_m} \to 0$ uniformly on $B_{2R}$ by Lemma 1(1) and (5.1);
- $\int_{B_{2R}} |\langle u(\zeta), (X(\zeta_1)-Y(\zeta_2))u(\zeta)\rangle|\,d^2\zeta \to 0$ by Lemma 5(3).

Multiplying by $e^{\tilde\Phi_m(\zeta)} \to e^{|w_\zeta|^2}$ and noting $\frac{1}{4}|\xi-\zeta|^2 = |w_\xi - w_\zeta|^2$, we obtain $\langle\tilde\Psi_m(\zeta), \tilde Q_m(\xi)\tilde\Psi_m(\zeta)\rangle \to |w_\xi - w_\zeta|^2 e^{|w_\zeta|^2}$ in $L^1(B_{2R}\times B_{2R})$. Replacing $\tilde\Psi_m$ by $H_m$ via $\|(\tilde Q_m(\xi)+I)^{1/2}E_m\|_{L^2(B_{2R})} \to 0$ proves (7.4).

(2) For each $\xi \in B_{3R/2}$, the function $f_{m,\xi}(w_\zeta) := \|\tilde Q_m(\xi)^{1/2} H_m(w_\zeta)\|^2$ has a power series $\sum_{p,q\ge 0} c_{p,q}^{(m)}(\xi)(\bar w_\zeta - \bar w_\xi)^p (w_\zeta - w_\xi)^q$ whose radial average $a_{m,\xi}(s) := \frac{1}{2\pi}\int_0^{2\pi} f_{m,\xi}(w_\xi + \sqrt{s}e^{i\theta})\,d\theta = \sum_{n=0}^\infty c_{n,n}^{(m)}(\xi) s^n$ has uniformly bounded derivatives on $[0, R^2/16]$ by (7.7) (since $B_{R/2}(\xi)\subset B_{2R}$). In particular, $c_{0,0}^{(m)}(\xi) = \|\tilde Q_m(\xi)^{1/2} H_m(w_\xi)\|^2$ and $c_{1,1}^{(m)}(\xi) = \|\tilde Q_m(\xi)^{1/2} H_m'(w_\xi)\|^2$. Comparing with the limit $f_\infty(\xi,\zeta) = |w_\zeta - w_\xi|^2 e^{|w_\zeta|^2}$ (which has $c_{0,0}^{(\infty)}(\xi) = 0$ and $c_{1,1}^{(\infty)}(\xi) = \partial_{w_\zeta}\partial_{\bar w_\zeta} f_\infty\big|_{\zeta=\xi} = e^{|w_\xi|^2}$):
- Testing $a_{m,\xi}(s) - a_{\infty,\xi}(s)$ on $[0,\varepsilon_1]$ against $\eta_0(s) = \frac{1}{\varepsilon_1}$ and against $\eta_1(s) = \frac{12}{\varepsilon_1^3}(s - \frac{\varepsilon_1}{2})$ (which satisfies $\int_0^{\varepsilon_1}\eta_1 = 0$, $\int_0^{\varepsilon_1} s\eta_1 = 1$, $\int_0^{\varepsilon_1} s^2|\eta_1| \le 2\varepsilon_1$, $\|\eta_1\|_\infty = \frac{6}{\varepsilon_1^2}$), integrating over $\xi\in B_{3R/2}$, and taking $m\to\infty$ then $\varepsilon_1\downarrow 0$ via (7.4) yields
  $$
  \int_{B_{3R/2}} \|\tilde Q_m(\xi)^{1/2} H_m(w_\xi)\|^2\,d^2\xi \longrightarrow 0, \qquad \int_{B_{3R/2}} \big|\|\tilde Q_m(\xi)^{1/2} H_m'(w_\xi)\|^2 - e^{|w_\xi|^2}\big|\,d^2\xi \longrightarrow 0.
  \tag{7.8}
  $$
From the first limit in (7.8) and $\|M_0 \tilde Q_m(\xi) v\| \le \sqrt{C_R^{(1)}}\|(\tilde Q_m(\xi)+I)^{-1/2}\tilde Q_m(\xi) v\| \le \sqrt{C_R^{(1)}}\|\tilde Q_m(\xi)^{1/2} v\|$, we immediately obtain $\|M_0 \tilde Q_m(\xi) H_m(w_\xi)\|_{L^2(B_{3R/2})} \to 0$.

For the second limit in (7.5), set $v_m(\xi) := H_m'(w_\xi) - \bar w_\xi H_m(w_\xi)$. By Lemma 4(2) and (5.4), $\|v_m(\xi)\|^2 \to e^{|w_\xi|^2}$ and $\langle H_m(w_\xi), v_m(\xi)\rangle \to 0$ uniformly on $B_{3R/2}$; combined with $\|E_m\|_{L^2}\to 0$, this implies $\|P_m(\xi) v_m(\xi)\|_{L^2(B_{3R/2})} \to 0$. Furthermore, on $P_m^\perp(\xi)$ we have $\tilde Q_m(\xi) = \tilde J_m(\xi) + \frac{d_m(\xi)}{g_m} I \ge I$, and for all $t \ge 1$ the elementary scalar inequality $0 \le \frac{(t-1)^2}{t+1} \le t - 1$ holds. Hence, using $P_m\tilde Q_m P_m^\perp = 0$ and (7.2),
$$
\begin{aligned}
\frac{1}{C_R^{(1)}}\|M_0(\tilde Q_m(\xi) - I)P_m^\perp(\xi) v_m(\xi)\|^2
&\le \big\|(\tilde Q_m(\xi)+I)^{-1/2}(\tilde Q_m(\xi)-I)P_m^\perp(\xi) v_m(\xi)\big\|^2 \\
&\le \big\langle P_m^\perp(\xi) v_m(\xi), (\tilde Q_m(\xi)-I) P_m^\perp(\xi) v_m(\xi)\big\rangle \\
&= \big\langle v_m(\xi), (\tilde Q_m(\xi)-I) v_m(\xi)\big\rangle - \left(\frac{d_m(\xi)}{g_m} - 1\right)\|P_m(\xi)v_m(\xi)\|^2.
\end{aligned}
$$
By Cauchy–Schwarz for the PSD form $\tilde Q_m(\xi)$ and (7.8), $\int_{B_{3R/2}} |\langle v_m(\xi), \tilde Q_m(\xi) v_m(\xi)\rangle - e^{|w_\xi|^2}|\,d^2\xi \to 0$. Since $\|v_m(\xi)\|^2 \to e^{|w_\xi|^2}$ and $\|P_m v_m\|_{L^2} \to 0$, the integral over $B_{3R/2}$ vanishes as $m\to\infty$. Combining with the $P_m v_m$ part (where $\frac{d_m/g_m - 1}{\sqrt{d_m/g_m + 1}}$ is bounded) proves the second limit in (7.5).

(3) Write $F_m \xrightarrow{\mathcal{D}'} 0$ to mean $\big\|M_0\int_{B_{3R/2}}\psi(\xi) F_m(\xi)\,d^2\xi\big\|_{\mathbb{C}^{N_m}} \to 0$ for every $\psi\in C_c^\infty(B_{3R/2})$. Because $M_0$ is independent of $\xi$, integration by parts immediately implies that $F_m \xrightarrow{\mathcal{D}'} 0 \implies \partial_w F_m \xrightarrow{\mathcal{D}'} 0$.
By (7.5), we have two initial distributional limits on $B_{3R/2}$:
$$
\text{(I}_0\text{)}\quad \tilde Q_m(\xi) H_m(w) \xrightarrow{\mathcal{D}'} 0, \qquad
\text{(I}_1\text{)}\quad \tilde Q_m(\xi) H_m'(w) - \big(H_m'(w) - \bar w H_m(w)\big) \xrightarrow{\mathcal{D}'} 0,
$$
where in $\text{(I}_1\text{)}$ we used $\text{(I}_0\text{)}$ to drop $-\bar w \tilde Q_m(\xi) H_m(w)$. In addition, since $\bar L^2 \tilde Q_m(\xi) = -(X_m(\xi_1)-Y_m(\xi_2))$ and $\bar L^3\tilde Q_m(\xi) = \sqrt{g_m}(X_m'(\xi_1) + i Y_m'(\xi_2))$ (norm $\le 2\sqrt{g_m}$), Lemma 5(3) gives
$$
\bar L^2 \tilde Q_m(\xi) H_m(w) \xrightarrow{\mathcal{D}'} 0, \qquad \bar L^2 \tilde Q_m(\xi) H_m'(w) \xrightarrow{\mathcal{D}'} 0, \qquad \bar L^3 \tilde Q_m(\xi) H_m(w) \xrightarrow{\mathcal{D}'} 0,
\tag{7.9}
$$
where the middle limit follows by differentiating the first with $\partial_w$ and using $\|\partial_w(\bar L^2\tilde Q_m)\|_{\mathrm{op}} = \|\bar L^3\tilde Q_m\|_{\mathrm{op}} \le 2\sqrt{g_m} \to 0$.

Now apply $\partial_w$ (remembering $\bar L = \partial_w$ and $\partial_w \bar w = 0$):
- Comparing $\partial_w^2\text{(I}_0\text{)}$ and $2\,\partial_w\text{(I}_1\text{)}$:
  $$
  (\bar L^2\tilde Q_m)H_m + 2(\bar L\tilde Q_m)H_m' + \tilde Q_m H_m'' \xrightarrow{\mathcal{D}'} 0, \qquad
  2(\bar L\tilde Q_m)H_m' + 2\tilde Q_m H_m'' - 2H_m'' + 2\bar w H_m' \xrightarrow{\mathcal{D}'} 0.
  $$
  Subtracting the first from the second and dropping $(\bar L^2\tilde Q_m)H_m$ via (7.9) yields
  $$
  \text{(I}_2\text{)}\qquad \tilde Q_m(\xi) H_m''(w) - \big(2 H_m''(w) - 2\bar w H_m'(w)\big) \xrightarrow{\mathcal{D}'} 0.
  $$
- Comparing $\partial_w^3\text{(I}_0\text{)}$ and $3\,\partial_w\text{(I}_2\text{)}$:
  $$
  (\bar L^3\tilde Q_m)H_m + 3(\bar L^2\tilde Q_m)H_m' + 3(\bar L\tilde Q_m)H_m'' + \tilde Q_m H_m''' \xrightarrow{\mathcal{D}'} 0,
  $$
  $$
  3(\bar L\tilde Q_m)H_m'' + 3\tilde Q_m H_m''' - 6H_m''' + 6\bar w H_m'' \xrightarrow{\mathcal{D}'} 0.
  $$
  Subtracting the first from the second, using (7.9), and dividing by $2$ gives
  $$
  \tilde Q_m(\xi) H_m'''(w) - 3H_m'''(w) + 3\bar w H_m''(w) \xrightarrow{\mathcal{D}'} 0.
  \tag{7.10}
  $$
  Substituting (7.10) back into $\partial_w\text{(I}_2\text{)}$ yields
  $$
  (\bar L\tilde Q_m(\xi)) H_m''(w) + H_m'''(w) - \bar w H_m''(w) \xrightarrow{\mathcal{D}'} 0.
  \tag{7.11}
  $$

Finally, test (7.10) and (7.11) against a nonnegative smooth bump $\psi_\rho(\xi) = \rho^{-2}\psi_1(\xi/\rho)$ ($\operatorname{supp}\psi_1\subset B_1$, $\int\psi_1 = 1$) for small $\rho\in(0,1)$. For every $\xi\in B_\rho$, by (5.4), (7.3), (7.7), and the fundamental theorem of calculus:
- $\|H_m^{(k)}(w_\xi) - H_m^{(k)}(0)\| \le C_R\rho$ and $|\bar w_\xi| \le \rho/2$;
- $\|M_0(\tilde Q_m(\xi) - \tilde Q_m(0)) H_m'''(w_\xi)\| \le \int_0^1 \sum_j |\xi_j|\,\|M_0(\partial_{\xi_j}\tilde Q_m(t\xi)) H_m'''(w_\xi)\|\,dt \le C_R'\rho$;
- $\|M_0\tilde Q_m(0)(H_m'''(w_\xi) - H_m'''(0))\| \le \|(\tilde Q_m(0)+I)^{1/2}(H_m'''(w_\xi)-H_m'''(0))\| \le C_R'\rho$;
- $\|M_0(\bar L\tilde Q_m(\xi) - \bar L\tilde Q_m(0)) H_m''(w_\xi)\| \le 2\rho\|H_m''(w_\xi)\| \le C_R'\rho$ (since $\partial_{\xi_1}(\bar L\tilde Q_m) = X_m$ and $\partial_{\xi_2}(\bar L\tilde Q_m) = -i Y_m$ have operator norm $\le 1$);
- $\|M_0(\bar L\tilde Q_m(0))(H_m''(w_\xi) - H_m''(0))\| \le 2C_R^{(2)}\|(\tilde Q_m(0)+I)^{1/2}(H_m''(w_\xi)-H_m''(0))\| \le C_R'\rho$.

Thus $\limsup_{m\to\infty}\|M_0(\tilde Q_m(0)-3I)H_m'''(0)\| \le C_R''\rho$ and $\limsup_{m\to\infty}\|M_0((\bar L\tilde Q_m(0))H_m''(0) + H_m'''(0))\| \le C_R''\rho$. Letting $\rho\downarrow 0$ proves (7.6). $\square$

---

## 8. Proof of Theorem 1 and Matching Clock-and-Shift Upper Bound

### Proof of Theorem 1

Fix $R \ge 4$ and $K > 0$, and consider any sequence $k_m \in \mathcal{G}_m^{\mathrm{in}}(K)$ (so $S_{5R}(k_m) \le K$). For every $\xi\in B_R$, $\mathbf{1}_{\mathcal{G}_m(K)}(k_m - r_m\xi) = 1$, so by (4.11) and (5.2),
$$
\hat\chi_{j,K}(k_m) = \int_{B_R}\overline{L^{3-j}\phi_R(\xi)}\,e^{\frac{1}{2}h_{\mathrm{real},m}(k_m-r_m\xi)}\,\tilde\Psi_m(-\xi)\,d^2\xi \qquad (0\le j\le 3).
$$
Compare $\hat\chi_{j,K}(k_m)$ with $H_m^{(3-j)}(0) = \sqrt{(3-j)!}\,w_{m,3-j} = \int_{B_R}\overline{L^{3-j}\phi_R(\xi)}\,H_m(-w_\xi)\,d^2\xi$ (using (6.3) for $\phi_R\in C_c^4(B_R)$ and $0\le 3-j\le 3$). Writing $e^{\frac{1}{2}h_{\mathrm{real},m}}\tilde\Psi_m(-\xi) - H_m(-w_\xi) = (e^{\frac{1}{2}h_{\mathrm{real},m}} - 1)\tilde\Psi_m(-\xi) + E_m(-\xi)$, applying $(\tilde Q_m(0)+I)^{1/2}$, and using (4.13), (5.2), and Lemma 6(1) yields
$$
\big\|(\tilde Q_m(0)+I)^{1/2}\big(\hat\chi_{j,K}(k_m) - H_m^{(3-j)}(0)\big)\big\| \longrightarrow 0 \qquad (j=0,1,2,3).
\tag{8.1}
$$

Now examine the rescaled vector
$$
\frac{1}{g_m}(J_m(k_m)+g_m I)^{-1/2} W_{\phi_R,K}(k_m) = e^{-\frac{1}{2}h_{\mathrm{real},m}(k_m)} (\tilde J_m(0)+I)^{-1/2} P_m^\perp(0)\,Z_m,
$$
where $Z_m := \tilde Q_m(0)\hat\chi_{0,K} - (\bar L\tilde Q_m(0))\hat\chi_{1,K} + (\bar L^2\tilde Q_m(0))\hat\chi_{2,K} - (\bar L^3\tilde Q_m(0))\hat\chi_{3,K}$.
On $P_m^\perp(0)$, $\tilde Q_m(0) = \tilde J_m(0) + \frac{d_m(0)}{g_m} I$ with $d_m(0)/g_m \to 0$ by (5.1), so the ratio of $(\tilde J_m(0)+I)^{-1/2}$ to $M_0 = (\tilde Q_m(0)+I)^{-1/2}$ converges uniformly to $1$ on $P_m^\perp(0)$. We evaluate $M_0 Z_m$:
- $j=3$: $\|M_0(\bar L^3\tilde Q_m(0))\hat\chi_{3,K}\| \le 2\sqrt{g_m}\|\hat\chi_{3,K}\| \to 0$.
- $j=2$: by (8.1) and Lemma 5(2), $\|M_0(\bar L^2\tilde Q_m(0))\hat\chi_{2,K}\| \le \|(X_m(0)-Y_m(0))w_{m,1}\| + o(1) \to 0$.
- $j=0,1$: by (7.3), (8.1), and Lemma 6(3),
  $$
  M_0\big(\tilde Q_m(0)\hat\chi_{0,K} - (\bar L\tilde Q_m(0))\hat\chi_{1,K}\big) = M_0\big(3 H_m'''(0) + H_m'''(0)\big) + o(1) = 4 M_0 H_m'''(0) + o(1).
  $$
Since $\langle w_{m,0}, H_m'''(0)\rangle = \sqrt{6}\langle w_{m,0}, w_{m,3}\rangle \to 0$ and $\|u_{k_m}(0) - \overline{\omega_0} w_{m,0}\|\to 0$ (Lemma 4), $\|P_m(0) H_m'''(0)\| \to 0$. Furthermore, from $\tilde Q_m(0) + I = 4I + (\tilde Q_m(0)-3I)$ we have $H_m'''(0) = 4 M_0^2 H_m'''(0) + M_0^2(\tilde Q_m(0)-3I)H_m'''(0)$. Taking the inner product with $4 H_m'''(0)$ and using Lemma 6(3) and Lemma 4(2) ($\|H_m'''(0)\|^2 = 6\|w_{m,3}\|^2 \to 6$) gives
$$
16\|M_0 H_m'''(0)\|^2 = 4\|H_m'''(0)\|^2 - 4\big\langle M_0 H_m'''(0),\, M_0(\tilde Q_m(0)-3I)H_m'''(0)\big\rangle \longrightarrow 4\cdot 6 = 24.
$$
Therefore, along any sequence $k_m \in \mathcal{G}_m^{\mathrm{in}}(K)$,
$$
\frac{1}{g_m^2}\left\|(J_m(k_m)+g_m I)^{-1/2} W_{\phi_R,K}(k_m)\right\|^2 \longrightarrow 24.
$$
Hence $\limsup_{m\to\infty}\sup_{k\in\mathcal{G}_m^{\mathrm{in}}(K)} \frac{1}{g_m^2}\|(J_m(k)+g_m I)^{-1/2} W_{\phi_R,K}(k)\|^2 \le 24$. Combining with the uniform pointwise bound (4.12) and the Markov tail bound (4.6) gives
$$
\limsup_{m\to\infty}\frac{1}{g_m^2}\mathbb{E}_{k\in\mathbb{T}^2}\left\|(J_m(k)+g_m I)^{-1/2} W_{\phi_R,K}(k)\right\|^2 \le 24 + \frac{25 M_R C_0 R^2}{K}.
\tag{8.2}
$$

Finally, apply Cauchy–Schwarz to the averaged identity (4.7) (using $\langle e_+, (J+gI) e_+\rangle \le D$ from (1.1), so $\mathbb{E}_k\langle e_+, (J+gI) e_+\rangle \le \delta_m$), divide by $g_m^2$, and take $m\to\infty$ via Lemma 3(2), Lemma 4(4) ((5.7)–(5.8)), and (8.2):
$$
\left(\max\left\{0,\, 1 - \frac{16 C_0 R^2 + C_2 C_R''}{K} - \frac{C_\phi}{R^4}\Lambda\right\}\right)^2 \le \left(24 + \frac{25 M_R C_0 R^2}{K}\right)\Lambda.
$$
Send $K \to \infty$ first (at fixed $R \ge 4$) to obtain
$$
\left(\max\left\{0,\, 1 - \frac{C_\phi}{R^4}\Lambda\right\}\right)^2 \le 24\,\Lambda.
$$
Then send $R \to \infty$ to conclude
$$
1 \le 24\,\Lambda \implies \Lambda \ge \frac{1}{24}.
$$
Since $C_m g_m = \pi(1-\delta_m) \to \pi$, this proves $\liminf_{m\to\infty} C_m^3(\pi/C_m - g_m) = \pi^3\Lambda \ge \pi^3/24$. $\square$

---

### Matching Clock-and-Shift Upper Bound ($\limsup_{C\to\infty} C^3(\pi/C - G_C) \le \pi^3/24$)

For completeness, we summarize the matching upper bound from the problem proposal (Sections 5–8 of Zhang and Cui's note `DelicateNorman/axial-chern-gap` at commit `d300e9724614b5529dc0f72efb128dfe00451cf2`, building on Harper–Simon–Roy [2] and Duan–Gu–Hatsuda–Sulejmanpasic [3]).

For each integer $n \ge 3$, put $h = 2\pi/n$, $(Uv)_j = e^{ihj} v_j$, $(Vv)_j = v_{j+1}$ ($j\bmod n$), and
$$
H_n(x,y) = \frac{1}{4}\big(e^{ix}U + e^{-ix}U^\dagger + e^{iy}V + e^{-iy}V^\dagger\big), \qquad M_n := \max_{(x,y)\in\mathbb{T}^2}\|H_n(x,y)\|_{\mathrm{op}}.
$$
Since $H_n(x+\pi, y+\pi) = -H_n(x,y)$, $M_n = \max\lambda_1(H_n)$. Writing $T_h := (I - H_n)/h$, $s = \sqrt{h}$, $X_j = (x+hj)/s \in [-\pi/s,\pi/s)$, and removing the vertical phase via $v_j = e^{-ijy} f_j$ yields a discrete harmonic oscillator with limiting operator $T_0 = (P_0^2 + X^2)/4$ ($e_j = (2j+1)/4$) and perturbative expansion $T_h \sim T_0 + h T_1 + h^2 T_2 + O(h^3)$ where $T_1 = -(P_0^4 + X^4)/48$, $T_2 = (P_0^6 + X^6)/1440$.
Rayleigh–Schrödinger perturbation theory in the Hermite basis $\{\psi_j\}$ (independently verified symbolically in `verify_all.py`) gives
$$
a_0 = -\frac{1}{32}, \quad b_0 = \frac{1}{768}; \qquad a_1 = -\frac{5}{32}, \quad b_1 = \frac{9}{768},
$$
with uniform $O(h^3)$ residual across all $(x,y)\in\mathbb{T}^2$ and uniform lower-level convergence ruling out competing states. Hence uniformly in $(x,y)$,
$$
M_n = 1 - \frac{h}{4} + \frac{h^2}{32} - \frac{h^3}{768} + O(h^4), \qquad \lambda_1(H_n) - \lambda_2(H_n) = \frac{h}{2} - \frac{h^2}{8} + \frac{h^3}{96} + O(h^4).
$$
Dividing by $M_n$ cancels the $O(h^2)$ term identically:
$$
g_n = \frac{\frac{h}{2} - \frac{h^2}{8} + \frac{h^3}{96} + O(h^4)}{1 - \frac{h}{4} + \frac{h^2}{32} + O(h^3)} = \frac{h}{2} - \frac{h^3}{192} + O(h^4) = \frac{\pi}{n} - \frac{\pi^3}{24 n^3} + O(n^{-4}).
$$
Magnetic translation covariance $H_n(x+h,y) = V H_n(x,y) V^\dagger$, $H_n(x,y+h) = U^\dagger H_n(x,y) U$ with $VU^\dagger = e^{-ih} U^\dagger V$ fixes the signed full-torus Chern number to $n \bmod n^2$; combined with the gap sum rule $C g_n \le \pi$, this pins $C = n$ for all sufficiently large $n$. Thus $G_n \ge g_n$ for all sufficiently large $n$, giving
$$
\limsup_{C\to\infty} C^3\left(\frac{\pi}{C} - G_C\right) \le \frac{\pi^3}{24}.
$$
Together with Theorem 1, this establishes
$$
\lim_{C\to\infty} C^3\left(\frac{\pi}{C} - G_C\right) = \frac{\pi^3}{24}. \qquad \blacksquare
$$

---

## References

1. Y. Onishi and L. Fu, *Fundamental bound on topological gap*, https://arxiv.org/abs/2306.00078v3 (2023).
2. F. Harper, S. H. Simon, and R. Roy, *Perturbative Approach to Flat Chern Bands in the Hofstadter Model*, https://arxiv.org/abs/1404.5303v2 (2014).
3. Z. Duan, J. Gu, Y. Hatsuda, and T. Sulejmanpasic, *Instantons in the Hofstadter butterfly: difference equation, resurgence and quantum mirror curves*, https://arxiv.org/abs/1806.11092v2 (2018).
4. X. Zhang and Z. Cui, *A cubic shortfall for large-Chern gaps* (problem proposal for PC-90998), https://github.com/DelicateNorman/axial-chern-gap/tree/d300e9724614b5529dc0f72efb128dfe00451cf2 (2026).
