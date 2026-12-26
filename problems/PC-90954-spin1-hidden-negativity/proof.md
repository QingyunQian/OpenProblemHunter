# Sharp Hidden Negativity Bound for Two Spin-One Decays (PC-90954)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons PC-90954 (GitHub issue #8568)  
**Verdict:** **Yes — every hidden two-spin-one state satisfies $\mathcal{N}(\rho) \le 3/4$**, and the bound holds even under the strictly weaker measured-positivity relaxation $\Pi(\rho) \succeq 0$, with equality attained uniquely up to local real orthogonal transformations $O(3) \times O(3)$ by the boundary hidden state $\rho_{3/5}$.

---

## 1. Main Theorem and Proof Overview

Let $\rho$ be a density matrix ($\rho = \rho^\dagger \succeq 0$, $\operatorname{Tr}\rho = 1$) on $\mathbb{C}^3 \otimes \mathbb{C}^3$, with partial transpose $(\rho^\Gamma)_{ij,kl} = \rho_{il,kj}$ on the second system, negativity
$$
\mathcal{N}(\rho) = \frac{\|\rho^\Gamma\|_1 - 1}{2},
$$
and measured real-symmetric projection
$$
\Pi(\rho) = \frac{\operatorname{Re}\rho + (\operatorname{Re}\rho)^\Gamma}{2}.
$$
As established in the problem statement and proposers' note (Zhang and Cui, 2026), $\rho$ is **hidden** (indistinguishable from a separable density matrix $\sigma$ via the joint angular density $w_\rho(n,m) = 9\langle n\otimes m|\rho|n\otimes m\rangle$ for all unit $n,m \in S^2 \subset \mathbb{R}^3$) if and only if $\Pi(\rho)$ is a convex mixture of real product projectors $|a\otimes b\rangle\langle a\otimes b|$ ($a,b\in S^2$), which in particular implies $\Pi(\rho) \succeq 0$.

**Theorem 1 (Sharp Negativity Bound and Uniqueness).**  
*Every density matrix $\rho$ on $\mathbb{C}^3 \otimes \mathbb{C}^3$ satisfying $\Pi(\rho) \succeq 0$ obeys*
$$
\|\rho^\Gamma\|_1 \le \frac{5}{2} \qquad \Longleftrightarrow \qquad \mathcal{N}(\rho) \le \frac{3}{4}.
$$
*Equality holds if and only if $\rho = (O_1 \otimes O_2)\rho_{3/5}(O_1 \otimes O_2)^T$ for real orthogonal matrices $O_1, O_2 \in O(3)$, where*
$$
\rho_{3/5} = \frac{[3|11\rangle + 3|22\rangle + 4i|33\rangle] + 3[|12\rangle - |21\rangle]}{40}, \qquad [v] := |v\rangle\langle v|.
$$
*Since $\rho_{3/5}$ is hidden (matched by $\sigma_{3/5} = \Pi(\rho_{3/5}) = \frac{2}{5}[|33\rangle] + \frac{3}{20}\sum_{v\in\{e_1,e_2,a_+,a_-\}}[v\otimes v]$ with $a_\pm = (e_1\pm e_2)/\sqrt{2}$), the maximum hidden negativity is exactly*
$$
H = \max_{\rho\text{ hidden}} \mathcal{N}(\rho) = \max_{\substack{\rho\succeq 0,\,\operatorname{Tr}\rho=1 \\ \Pi(\rho)\succeq 0}} \mathcal{N}(\rho) = \frac{3}{4}.
$$

### Why an overlap-only argument cannot close the 0.027 gap

The proposers proved $3/4 \le H < 777/1000$ by first showing the sharp fully entangled fraction bound $\langle L|\rho|L\rangle \le 5/2$ for every maximally entangled vector $L = \operatorname{vec}(U)$ ($U \in U(3)$, $\|L\|^2 = 3$), and then bounding $\|\rho^\Gamma\|_1$ using only this overlap bound. That reduction faces a fundamental obstruction: consider the two-Bell mixture
$$
\rho_{\mathrm{Bell}} = \frac{5}{6}[\Omega_1] + \frac{1}{6}[\Omega_2], \qquad \Omega_1 = \frac{|11\rangle + |22\rangle + |33\rangle}{\sqrt{3}}, \qquad \Omega_2 = \frac{|12\rangle + |23\rangle + |31\rangle}{\sqrt{3}}.
$$
Since $\lambda_{\max}(\rho_{\mathrm{Bell}}) = 5/6$, every maximally entangled vector $L$ satisfies $\langle L|\rho_{\mathrm{Bell}}|L\rangle \le 5/2$ (with equality at $L = \sqrt{3}\,\Omega_1$), yet its partial transpose has three negative eigenvalues each equal to $-\frac{1}{3}\sqrt{7/12}$, giving
$$
\mathcal{N}(\rho_{\mathrm{Bell}}) = \sqrt{\frac{7}{12}} \approx 0.763763 > \frac{3}{4}.
$$
Hence the condition $\Pi(\rho) \succeq 0$ (which $\rho_{\mathrm{Bell}}$ violates, with $\langle V_{12}|\Pi(\rho_{\mathrm{Bell}})|V_{12}\rangle = -1/9 < 0$) must enter **directly** into the spectral-rotation analysis rather than solely through the scalar overlap bound $\langle L|\rho|L\rangle \le 5/2$.

### Proof Architecture

Our zero-gap proof combines five exact ingredients, each verified symbolically and in exact rational (`Fraction`) arithmetic by `verify_all.py`:

1. **Three-Term Gram–Bessel Inequality (Section 2):** Projecting the sign operator $W = \operatorname{sgn}(\rho^\Gamma)$ onto $\operatorname{span}\{P^\Gamma, \tau^\Gamma, I\}$ and exploiting the odd integer parity of $\operatorname{Tr}(W) = 9 - 2\operatorname{rank}(B)$ eliminates every $(q, w)$ regime where the rank-3 sign condition $2qC_0 > r$ fails, proving $\operatorname{rank}(B) = 3$ and $\operatorname{Tr}(W - F) = 0$ unconditionally whenever $\|\rho^\Gamma\|_1 \ge 5/2$.
2. **Canonical Real Polar Reduction (Section 3):** Putting the unique unitary polar factor $U$ of the leading eigenvector $|\psi\rangle$ into diagonal form $U = \operatorname{diag}(u_1, u_2, u_3)$ via local $O(3)\times O(3)$, global phase, and complex conjugation reduces all phases to the compact algebraic domain $\mathcal{D}_+ = \{(s,c) : 0 \le s \le 1/2,\; 0 \le c \le (1-4s^2)\sqrt{1-s^2}\}$.
3. **Anti-Unitary Involution $\Theta_L$ and Interpolating Sign-Rotation Bound (Section 4):** The involution $\Theta_L|A\rangle = |UA^\dagger U\rangle$ satisfies $F(|A\rangle\langle B|)^\Gamma F = (|\Theta_L B\rangle\langle\Theta_L A|)^\Gamma$, fixes the polar-aligned leading eigenvector ($\Theta_L|\psi\rangle = +|\psi\rangle$), and acts as $+1$ on $|\phi_0\rangle = (3u_1|11\rangle + 3u_2|22\rangle + 4u_3|33\rangle)/\sqrt{34}$ and $-1$ on $|V_{12}\rangle = (|12\rangle - |21\rangle)/\sqrt{2}$. Consequently, the orthogonal complement $|v_{\mathcal{K}}\rangle$ of $P_{\mathcal{K}}\psi$ inside $\mathcal{K} = \operatorname{span}\{|\phi_0\rangle, |V_{12}\rangle\}$ satisfies $\Theta_L|v_{\mathcal{K}}\rangle = -|v_{\mathcal{K}}\rangle$, so $[v_{\mathcal{K}}]^\Gamma$ commutes exactly with $F = [L]^\Gamma$. Splitting $\tau = (1-\beta)[v_{\mathcal{K}}] + \Delta$ yields an exact interpolating sign-rotation bound vanishing linearly as $\beta \to 0$, while orthogonality $\tau \perp \psi$ eliminates $(\delta, \varepsilon)$ in one line via $q\delta + r\varepsilon \ge r\beta$.
4. **Universal Rank-$\le 3$ Dual Certificates on $\mathcal{D}_+$ (Section 5):** For every $(s,c) \in \mathcal{D}_+$ we construct an explicit real PSD matrix $Q(s,c) \succeq 0$ such that $(\frac{5}{2} - \mu)I_9 - [L] - 2\Pi(Q(s,c)) \succeq c_0 P_{\mathcal{K}^\perp}$, proved in closed form by a 4-term polynomial in Zone 1 ($0 \le s \le 1/8$, $0 \le c \le 1/5$, $\mu = 0$, $c_0 = 29/20$) and certified by exact `Fraction` interval Sylvester minors across Zones 2a, 2b, and 3.
5. **Exact Rational Two-Parabola Certification and Uniqueness (Section 6):** Eliminating $(\delta,\varepsilon)$ reduces the upper bound for each $(q, w)$ box to two convex quadratics in $\beta \in [0, 1]$, certified at exact $T = 5/2$ across all four zones by exact `Fraction` box bisection, simultaneously proving uniqueness of $\rho_{3/5}$ up to $O(3)\times O(3)$.

---

## 2. Dominant-Pure Decomposition and Three-Term Gram–Bessel Inequality

Let $\rho$ be a density matrix on $\mathbb{C}^3 \otimes \mathbb{C}^3$ with $\Pi(\rho) \succeq 0$, and write $t := \|\rho^\Gamma\|_1$. Assume $t \ge T := 5/2$. Let $q = \lambda_{\max}(\rho) \in (0, 1]$ with unit eigenvector $|\psi\rangle$, $P := [\psi]$, and $r := 1 - q$, so that
$$
\rho = q P + r\tau,
$$
where $\tau$ is a density matrix orthogonal to $P$ ($\operatorname{Tr}(P\tau) = 0$; if $r = 0$, pick any pure state orthogonal to $P$). Let $a \ge b \ge c \ge 0$ be the Schmidt coefficients of $|\psi\rangle$ ($a^2 + b^2 + c^2 = 1$), and define
$$
y := (a + b + c)^2 \in [1, 3], \qquad w := \sqrt{\frac{2(3-y)}{y}} \in [0, 1].
$$
As in the proposers' note (Sections 7–8), we have the standard elementary bounds:
1. **Purity:** $t^2 \le 9\operatorname{Tr}(\rho^2) \le 9\min(q, q^2 + r^2)$. Since $9(1/2) = 9/2 < 25/4$ and $q^2 + (1-q)^2$ increases on $[1/2, 1]$ with $9((81/100)^2 + (19/100)^2) = 62298/10000 < 25/4$, we must have $q > q_0 := 81/100$.
2. **Triangle:** Since $\|P^\Gamma\|_1 = y$ and $\|\tau^\Gamma\|_1 \le 3$, $t \le q y + 3r$. If $y \le 2$, then $t \le 3 - q < 3 - 81/100 = 219/100 < 5/2$, contradiction. Hence $y > 2$ (equivalently $w \in [0, 1)$), which implies $c > 0$ (since $c = 0 \implies y = (a+b)^2 \le 2$), so the coefficient matrix $C_\psi \in \mathbb{C}^{3\times 3}$ of $|\psi\rangle$ is invertible.
3. **Schmidt lower bounds:** Writing $x_i = s_i - \sqrt{y}/3$ gives $\sum x_i = 0$ and $\sum x_i^2 = 1 - y/3 = y w^2 / 6$, so $\max_i |x_i| \le \sqrt{\frac{2}{3}\sum x_i^2} = \sqrt{y}\,w/3$. Thus
$$
c^2 \ge C_0(w) := \frac{y(1-w)^2}{9}, \qquad c(b+c) = c(\sqrt{y}-a) \ge D_0(w) := \frac{y(1-w)(2-w)}{9},
$$
with $y(w) = 6/(2+w^2)$, $C_0(w)$, and $D_0(w)$ strictly decreasing on $w \in [0, 1]$.
4. **Two-Term Bessel:** Choose a Hermitian unitary $W = I - 2B$ ($W^2 = I$) equal to the sign of $\rho^\Gamma$ on its support, where $B$ is the spectral projector onto the negative eigenspace of $\rho^\Gamma$ (of rank $k \in \{0, 1, \dots, 9\}$). Setting $m := \operatorname{Tr}(W P^\Gamma) \le y$ and $n := \operatorname{Tr}(W \tau^\Gamma)$, we have $t = q m + r n$ and $m^2 + n^2 \le \|W\|_F^2 = 9$ (as $\operatorname{Tr}(P^\Gamma \tau^\Gamma) = \operatorname{Tr}(P\tau) = 0$, $\|P^\Gamma\|_F = 1$, $\|\tau^\Gamma\|_F \le 1$). Thus whenever $y \le Y \le 3q/\sqrt{q^2 + r^2}$, $t \le q Y + r\sqrt{9 - Y^2}$.

The two-term Bessel bound alone leaves a tiny sliver near $(q, w) \approx (0.862, 0.484)$ where $2qC_0 \le r$. We eliminate this sliver unconditionally with a three-term Gram–Bessel inequality.

**Lemma 2.1 (Three-Term Gram–Bessel Inequality).**  
*Let $s_\tau := \operatorname{Tr}(\tau^2) \in (0, 1]$ and $\tau_W := \operatorname{Tr}(W) = 9 - 2k \in \{-9, -7, \dots, 7, 9\}$. Then:*
- *(a) If $s_\tau \le 1/8$, then $n \le 3/\sqrt{8}$.*
- *(b) If $s_\tau \in (1/8, 1]$, then $(m, n)$ lies in the strictly convex ellipse*
$$
\mathcal{E}_{\tau_W} := \Big\{(m, n) \in \mathbb{R}^2 : E_1(m, n) := 8n^2 - 2(\tau_W - m)n + (\tau_W - m)^2 - 7(9 - m^2) \le 0\Big\}.
$$
*Moreover, for any interval $[\mathrm{lo}, \mathrm{hi}] \subset [81/100, 1]$ and upper bound $Y \ge 2$ on $m$, if*
1. *$T - q_v Y > 0$ and $8(T - q_v Y)^2 > 9(1 - q_v)^2$ for both $q_v \in \{\mathrm{lo}, \mathrm{hi}\}$, and*
2. *for every odd integer $\tau_W \in \{-9, -7, \dots, 9\}$ and both $q_v \in \{\mathrm{lo}, \mathrm{hi}\}$ (with $r_v = 1 - q_v$), the convex quadratic*
$$
P_{q_v, \tau_W}(m) := r_v^2\, E_1\!\left(m,\, \frac{T - q_v m}{r_v}\right)
= 8(T - q_v m)^2 - 2r_v(\tau_W - m)(T - q_v m) + r_v^2\big((\tau_W - m)^2 - 7(9 - m^2)\big)
$$
*satisfies $\min_{m \le Y} P_{q_v, \tau_W}(m) > 0$,*

*then $t = q m + (1-q) n < T = 5/2$ for all $q \in [\mathrm{lo}, \mathrm{hi}]$ and all $m \le Y$.*

*Proof.*  
(a) By Cauchy–Schwarz, $n = \operatorname{Tr}(W\tau^\Gamma) \le \|W\|_F \|\tau^\Gamma\|_F = 3\sqrt{s_\tau} \le 3/\sqrt{8}$. Since $q m + (1-q)n \le q Y + (1-q)(3/\sqrt{8})$ is affine in $q$, condition (1) gives $t < T$ for all $q \in [\mathrm{lo}, \mathrm{hi}]$.

(b) In the real Hilbert space of $9\times 9$ Hermitian matrices, the Gram matrix of $(P^\Gamma, \tau^\Gamma, I)$ is
$$
G = \begin{pmatrix} 1 & 0 & 1 \\ 0 & s_\tau & 1 \\ 1 & 1 & 9 \end{pmatrix}, \qquad \det(G) = 8s_\tau - 1 > 0.
$$
By Bessel's inequality for the projection of $W$ onto $\operatorname{span}\{P^\Gamma, \tau^\Gamma, I\}$, the vector $v = (m, n, \tau_W)^T$ satisfies $v^T G^{-1} v \le \|W\|_F^2 = 9$. Multiplying $(v^T G^{-1} v - 9)$ by $\det(G) = 8s_\tau - 1 > 0$ yields the exact polynomial identity (verified symbolically in `verify_all.py`, Check 3):
$$
E_{s_\tau}(m, n) := 8n^2 - 2(\tau_W - m)n + s_\tau(\tau_W - m)^2 - (9 - m^2)(8s_\tau - 1) \le 0.
$$
Notice $E_{s_\tau}(m, n)$ is affine in $s_\tau \in [1/8, 1]$, and at $s_\tau = 1/8$ it is a perfect square:
$$
E_{1/8}(m, n) = 8\left(n - \frac{\tau_W - m}{8}\right)^2 \ge 0.
$$
Writing $E_{s_\tau} = \frac{1 - s_\tau}{7/8} E_{1/8} + \frac{s_\tau - 1/8}{7/8} E_1$ with $\frac{1 - s_\tau}{7/8} \ge 0$ and $\frac{s_\tau - 1/8}{7/8} > 0$, we conclude unconditionally that $E_{s_\tau}(m, n) \le 0 \implies E_1(m, n) \le 0$.

The Hessian of $E_1(m, n)$ is $\left(\begin{smallmatrix} 16 & 2 \\ 2 & 16 \end{smallmatrix}\right) \succ 0$, so $\mathcal{E}_{\tau_W} \cap \{m \le Y\}$ is convex. Its center $(m_c, n_c) = (\tau_W/9, \tau_W/9)$ satisfies $E_1(m_c, n_c) = \frac{7}{9}(\tau_W^2 - 81) \le 0$, $m_c \le 1 < 2 \le Y$, and $q_v m_c + (1-q_v) n_c = \tau_W/9 \le 1 < 5/2 = T$. If any $(m, n) \in \mathcal{E}_{\tau_W} \cap \{m \le Y\}$ achieved $q m + (1-q) n \ge T$ for some $q \in [\mathrm{lo}, \mathrm{hi}]$, then by linearity in $q$ it achieves $q_v m + (1-q_v) n \ge T$ for some endpoint $q_v \in \{\mathrm{lo}, \mathrm{hi}\}$. By convexity, the segment from $(m_c, n_c)$ to $(m, n)$ intersects the line $q_v m' + (1-q_v) n' = T$ at a point $(m', n') \in \mathcal{E}_{\tau_W}$ with $m' \le Y$, giving $P_{q_v, \tau_W}(m') = r_v^2 E_1(m', n') \le 0$, contradicting condition (2). $\square$

---

## 3. Canonical Real Polar Reduction to $\mathcal{D}_+$

Since $C_\psi \in \mathbb{C}^{3\times 3}$ is invertible ($c > 0$), it admits a unique polar decomposition
$$
C_\psi = U H, \qquad U \in U(3), \qquad H = H^\dagger \succ 0.
$$
Because $U^T U$ is symmetric unitary, its real and imaginary parts are commuting real symmetric matrices, hence simultaneously diagonalizable by $O_2 \in O(3)$: $O_2^T (U^T U) O_2 = \operatorname{diag}(e^{2i\theta_1}, e^{2i\theta_2}, e^{2i\theta_3})$. Setting $D = \operatorname{diag}(e^{i\theta_1}, e^{i\theta_2}, e^{i\theta_3})$ and $O_1 = U O_2 D^\dagger$, one has $O_1^T O_1 = I_3 = O_1^\dagger O_1$, so $O_1 \in O(3)$ and $O_1^T U O_2 = D$.

Transforming $\rho \mapsto (O_1^T \otimes O_2^T)\rho(O_1 \otimes O_2)$ preserves positivity, trace one, $\Pi(\rho) \succeq 0$, and $\|\rho^\Gamma\|_1$, while replacing $C_\psi$ by $O_1^T C_\psi O_2 = D(O_2^T H O_2)$ with $O_2^T H O_2 \succ 0$. We may further apply:
- axis sign flips on the first system ($O_1 = \operatorname{diag}(\pm 1, \pm 1, \pm 1) \in O(3)$, $O_2 = I_3$), which shift individual phases $\theta_k \mapsto \theta_k + \pi$;
- simultaneous coordinate permutations ($O_1 = O_2 = P_\pi \in O(3)$), which permute $(\theta_1, \theta_2, \theta_3)$;
- a global phase $|\psi\rangle \mapsto e^{i\phi}|\psi\rangle$ (leaving $[\psi]$ and $\rho$ unchanged), which shifts all $\theta_k \mapsto \theta_k + \phi$;
- entrywise complex conjugation $\rho \mapsto \bar\rho$ (preserving $\rho \succeq 0$, $\operatorname{Tr}\rho = 1$, $\Pi(\bar\rho) = \Pi(\rho) \succeq 0$, and $\|\bar\rho^\Gamma\|_1 = \|\rho^\Gamma\|_1$), which sends $\theta_k \mapsto -\theta_k$.

Viewing $\theta_1, \theta_2, \theta_3$ as three points on $\mathbb{R}/\pi\mathbb{Z}$, the three complementary arcs sum to $\pi$, so the smallest arc has length $\alpha \in [0, \pi/3]$. Permuting and shifting global phase places its endpoints at $\theta_1 = -\alpha/2$ and $\theta_2 = +\alpha/2$; flipping the sign of axis $3$ on system $1$ if needed puts $\theta_3 \in [3\alpha/2, \pi - 3\alpha/2]$. Finally, if $\theta_3 > \pi/2$, applying complex conjugation, swapping $1 \leftrightarrow 2$, and flipping the sign of axis $3$ on system $1$ maps $(-\alpha/2, +\alpha/2, \theta_3) \mapsto (-\alpha/2, +\alpha/2, \pi - \theta_3)$ with $\pi - \theta_3 \in [3\alpha/2, \pi/2]$.

Setting $s := \sin(\alpha/2) \in [0, 1/2]$ and $c := \cos(\theta_3) \in [0, \cos(3\alpha/2)]$, and using the triple-angle identity $\cos(3\alpha/2) = (1 - 4s^2)\sqrt{1 - s^2}$, we obtain without loss of generality
$$
U = \operatorname{diag}(u_1, u_2, u_3), \qquad u_1 = \sqrt{1-s^2} - i s,\quad u_2 = \sqrt{1-s^2} + i s,\quad u_3 = c + i\sqrt{1-c^2},
$$
with $(s, c)$ in the compact algebraic domain
$$
\mathcal{D}_+ := \Big\{(s, c) \in \mathbb{R}^2 : 0 \le s \le \frac{1}{2},\quad 0 \le c \le (1 - 4s^2)\sqrt{1 - s^2}\Big\},
$$
and $C_\psi = U H$ with $H = H^\dagger \succ 0$. Note that $u_1 u_2 = 1$ identically on $\mathcal{D}_+$.

---

## 4. Anti-Unitary Involution $\Theta_L$ and Interpolating Sign-Rotation Bound

Let $L := \operatorname{vec}(U) = u_1|11\rangle + u_2|22\rangle + u_3|33\rangle$ and $F := [L]^\Gamma$. Then $F = F^\dagger$, $F^2 = I_9$, and $F$ splits $\mathbb{C}^3 \otimes \mathbb{C}^3 = \mathcal{S} \oplus \mathcal{A}$ into its $6$-dimensional $+1$ eigenspace $\mathcal{S}$ and $3$-dimensional $-1$ eigenspace $\mathcal{A}$ (with projectors $P_{\mathcal{S}} = (I+F)/2$ and $A = P_{\mathcal{A}} = (I-F)/2$). In the Schmidt basis of $|\psi\rangle$, $F$ is the standard swap operator and $P^\Gamma \succeq c^2 I$ on $\mathcal{S}$, $P^\Gamma \preceq -bc\,I$ on $\mathcal{A}$, while $\tau^\Gamma \succeq -\frac{1}{2} I$ on $\mathcal{S}$ and $\tau^\Gamma_{\mathcal{A}\mathcal{A}} \preceq \frac{1}{2} I_{\mathcal{A}}$ (proposers' note, Section 8). Thus whenever $2qC_0 > r$, $\rho^\Gamma$ is strictly positive definite on $\mathcal{S}$ and strictly negative definite on $\mathcal{A}$, so its negative spectral projector $B$ has exact rank $3$, $W = I - 2B$ satisfies $\operatorname{Tr}(W - F) = 0$, and with $h := 3 - \operatorname{Tr}(AB) \ge 0$ one has $\|W - F\|_F^2 = 8h$ and $\operatorname{Tr}((W - F)P^\Gamma) \le -2h(c^2 + bc) \le -2D_0 h$.

Define the anti-unitary involution $\Theta_L : \mathbb{C}^3 \otimes \mathbb{C}^3 \to \mathbb{C}^3 \otimes \mathbb{C}^3$ on matrix vectorizations $|X\rangle = \operatorname{vec}(X)$ ($X \in \mathbb{C}^{3\times 3}$) by
$$
\Theta_L |X\rangle := \big|U X^\dagger U\big\rangle.
$$
Clearly $\Theta_L^2 = I_9$ and $\langle \Theta_L X | \Theta_L Y \rangle = \langle Y | X \rangle$.

**Lemma 4.1 (Twisted Swap–Involution Identity).**  
*For every $X, Y \in \mathbb{C}^{3\times 3}$,*
$$
F\big(|X\rangle\langle Y|\big)^\Gamma F = \big(|\Theta_L Y\rangle\langle \Theta_L X|\big)^\Gamma.
$$
*In particular, if a unit vector $|v\rangle \in \mathbb{C}^3\otimes\mathbb{C}^3$ satisfies $\Theta_L|v\rangle = \pm |v\rangle$, then $[v]^\Gamma$ commutes with $F$ (hence $([v]^\Gamma)_{\mathcal{S}\mathcal{A}} = 0$), and*
$$
\operatorname{Tr}\big((W - F)[v]^\Gamma\big) \le 2h.
$$

*Proof.*  
Write $U_1 := U \otimes I_3$, so that $F = U_1 F_{\mathrm{swap}} U_1^\dagger$ and $(|X\rangle\langle Y|)^\Gamma = U_1 (|U^\dagger X\rangle\langle U^\dagger Y|)^\Gamma U_1^\dagger$. For the standard swap $F_{\mathrm{swap}}$, entry $(ij,kl)$ of $F_{\mathrm{swap}}(|A\rangle\langle B|)^\Gamma F_{\mathrm{swap}}$ is $(|A\rangle\langle B|)^\Gamma_{ji,lk} = A_{jk}\overline{B_{li}} = (B^\dagger)_{il}\overline{(A^\dagger)_{kj}} = (|B^\dagger\rangle\langle A^\dagger|)^\Gamma_{ij,kl}$. Applying this to $A = U^\dagger X$, $B = U^\dagger Y$ and conjugating by $U_1$ yields $U_1(|Y^\dagger U\rangle\langle X^\dagger U|)^\Gamma U_1^\dagger = (|U Y^\dagger U\rangle\langle U X^\dagger U|)^\Gamma = (|\Theta_L Y\rangle\langle \Theta_L X|)^\Gamma$ (also verified symbolically on all $81$ pairs of matrix units in `verify_all.py`, Check 4).

If $\Theta_L|v\rangle = \pm |v\rangle$, then $F[v]^\Gamma F = [\pm v]^\Gamma = [v]^\Gamma$, so $[v]^\Gamma$ is block-diagonal on $\mathcal{S} \oplus \mathcal{A}$. Writing $W - F = 2(A - B)$, the diagonal blocks satisfy $(A - B)_{\mathcal{S}\mathcal{S}} = -B_{\mathcal{S}\mathcal{S}} \preceq 0$ of trace $-h$ and $(A - B)_{\mathcal{A}\mathcal{A}} = I_{\mathcal{A}} - B_{\mathcal{A}\mathcal{A}} \succeq 0$ of trace $+h$. Since $[v]^\Gamma \succeq -\frac{1}{2}I$ on $\mathcal{S}$ and $([v]^\Gamma)_{\mathcal{A}\mathcal{A}} \preceq \frac{1}{2}I_{\mathcal{A}}$, we obtain
$$
\operatorname{Tr}\big((W - F)[v]^\Gamma\big) = 2\operatorname{Tr}\big(-B_{\mathcal{S}\mathcal{S}}([v]^\Gamma)_{\mathcal{S}\mathcal{S}}\big) + 2\operatorname{Tr}\big((I_{\mathcal{A}} - B_{\mathcal{A}\mathcal{A}})([v]^\Gamma)_{\mathcal{A}\mathcal{A}}\big) \le 2\cdot\frac{1}{2}h + 2\cdot\frac{1}{2}h = 2h. \qquad \square
$$

Now define, for every $(s, c) \in \mathcal{D}_+$, the two orthonormal vectors
$$
|\phi_0(s,c)\rangle := \frac{3u_1|11\rangle + 3u_2|22\rangle + 4u_3|33\rangle}{\sqrt{34}}, \qquad |V_{12}\rangle := \frac{|12\rangle - |21\rangle}{\sqrt{2}},
$$
and the $2$-dimensional subspace $\mathcal{K}(s, c) := \operatorname{span}\{|\phi_0(s,c)\rangle,\, |V_{12}\rangle\}$ with orthogonal projectors $P_{\mathcal{K}} = [\phi_0] + [V_{12}]$ and $P_{\mathcal{K}^\perp} = I_9 - P_{\mathcal{K}}$. Observe that:
1. $\Theta_L|\psi\rangle = |U(UH)^\dagger U\rangle = |UH\rangle = +|\psi\rangle$ (polar alignment!).
2. $\Theta_L|\phi_0\rangle = +|\phi_0\rangle$, since $C_{\phi_0} = U\operatorname{diag}(3,3,4)/\sqrt{34}$.
3. $\Theta_L|V_{12}\rangle = -u_1 u_2 |V_{12}\rangle = -|V_{12}\rangle$, since $u_1 u_2 = 1$ on $\mathcal{D}_+$!

Thus $\Theta_L$ preserves both $\mathcal{K}$ and $\mathcal{K}^\perp$. Let
$$
\delta := \|P_{\mathcal{K}^\perp}|\psi\rangle\|^2 \in [0, 1], \qquad \varepsilon := \operatorname{Tr}(P_{\mathcal{K}^\perp}\tau) \in [0, 1].
$$

**Lemma 4.2 (Interpolating Sign-Rotation Inequality and $(\delta, \varepsilon)$-Elimination).**  
*Assume $2qC_0 > r$ and $qD_0 > r$. Then there exists a scalar $\beta \in [0, 1]$ such that*
$$
q\delta + r\varepsilon \ge r\beta + (q - r\beta)\delta \ge r\beta
\qquad\text{and}\qquad
\operatorname{Tr}\big((W - F)\rho^\Gamma\big) \le \frac{r^2\big(2\beta - \frac{10}{9}\beta^2\big)}{q D_0 - r(1-\beta)}.
$$

*Proof.*  
**Case 1 ($\delta = 1$):** Set $\beta := 1$. Since $q > 81/100 > 19/100 > r$, we have $q\delta + r\varepsilon = q + r\varepsilon \ge q = r\cdot 1 + (q-r)\cdot 1 \ge r\beta$. The standard $\beta = 1$ bound of the proposers' note (Section 8) directly gives $\operatorname{Tr}((W-F)\rho^\Gamma) \le \frac{8r^2}{9qD_0}$, which equals the right-hand side at $\beta = 1$.

**Case 2 ($\delta < 1$):** Write $|\psi\rangle = \sqrt{1-\delta}\,|\hat\psi_{\mathcal{K}}\rangle + |\psi_\perp\rangle$ with unit $|\hat\psi_{\mathcal{K}}\rangle \in \mathcal{K}$ and $|\psi_\perp\rangle = P_{\mathcal{K}^\perp}|\psi\rangle$. Because $\Theta_L|\psi\rangle = +|\psi\rangle$ and $\Theta_L$ preserves $\mathcal{K}$ and $\mathcal{K}^\perp$, we have $\Theta_L|\hat\psi_{\mathcal{K}}\rangle = +|\hat\psi_{\mathcal{K}}\rangle$. Expanding $|\hat\psi_{\mathcal{K}}\rangle = a_0|\phi_0\rangle + a_1|V_{12}\rangle$ gives $\bar a_0 = a_0$ (real) and $-\bar a_1 = a_1$ (purely imaginary), so $|\hat\psi_{\mathcal{K}}\rangle = \cos\theta\,|\phi_0\rangle + i\sin\theta\,|V_{12}\rangle$ for some $\theta \in \mathbb{R}$. Its unit orthogonal complement in $\mathcal{K}$ is
$$
|v_{\mathcal{K}}\rangle := i\sin\theta\,|\phi_0\rangle + \cos\theta\,|V_{12}\rangle,
$$
which satisfies $\Theta_L|v_{\mathcal{K}}\rangle = -i\sin\theta\,|\phi_0\rangle - \cos\theta\,|V_{12}\rangle = -|v_{\mathcal{K}}\rangle$. By Lemma 4.1, $\operatorname{Tr}((W - F)[v_{\mathcal{K}}]^\Gamma) \le 2h$.

Define $\beta := 1 - \langle v_{\mathcal{K}}|\tau|v_{\mathcal{K}}\rangle = \langle\hat\psi_{\mathcal{K}}|\tau|\hat\psi_{\mathcal{K}}\rangle + \varepsilon \in [0, 1]$. From $\tau|\psi\rangle = 0$ we get $\sqrt{1-\delta}\,\tau^{1/2}|\hat\psi_{\mathcal{K}}\rangle = -\tau^{1/2}|\psi_\perp\rangle$, whence taking squared norms gives
$$
(1-\delta)\langle\hat\psi_{\mathcal{K}}|\tau|\hat\psi_{\mathcal{K}}\rangle = \langle\psi_\perp|\tau|\psi_\perp\rangle = \langle\psi_\perp|P_{\mathcal{K}^\perp}\tau P_{\mathcal{K}^\perp}|\psi_\perp\rangle \le \|\psi_\perp\|^2 \|P_{\mathcal{K}^\perp}\tau P_{\mathcal{K}^\perp}\|_\infty \le \delta\varepsilon.
$$
Therefore $\beta \le \min(1, \frac{\varepsilon}{1-\delta})$, so $\varepsilon \ge (1-\delta)\beta$, and hence (using $q > r \ge r\beta$)
$$
q\delta + r\varepsilon \ge q\delta + r(1-\delta)\beta = r\beta + (q - r\beta)\delta \ge r\beta.
$$
Now decompose $\tau = (1-\beta)[v_{\mathcal{K}}] + \Delta$. Since $\langle v_{\mathcal{K}}|\Delta|v_{\mathcal{K}}\rangle = 0$ and $\operatorname{Tr}(\Delta) = \beta$,
$$
\|\Delta^\Gamma\|_F^2 = \|\Delta\|_F^2 = \operatorname{Tr}(\tau^2) - 2(1-\beta)\langle v_{\mathcal{K}}|\tau|v_{\mathcal{K}}\rangle + (1-\beta)^2 = \operatorname{Tr}(\tau^2) - (1-\beta)^2 \le 1 - (1-\beta)^2 = 2\beta - \beta^2.
$$
Because $\operatorname{Tr}(W - F) = 0$ and $\|W - F\|_F = \sqrt{8h}$, Cauchy–Schwarz on $\Delta^\Gamma - \frac{\beta}{9}I_9$ yields
$$
\operatorname{Tr}\big((W - F)\Delta^\Gamma\big) \le \sqrt{8h}\sqrt{\|\Delta^\Gamma\|_F^2 - \frac{\beta^2}{9}} \le \sqrt{8h}\sqrt{2\beta - \frac{10}{9}\beta^2}.
$$
Combining the contributions of $q P^\Gamma$, $r(1-\beta)[v_{\mathcal{K}}]^\Gamma$, and $r\Delta^\Gamma$,
$$
\operatorname{Tr}\big((W - F)\rho^\Gamma\big) \le -2\big(q D_0 - r(1-\beta)\big) h + r\sqrt{8\big(2\beta - \tfrac{10}{9}\beta^2\big)}\,\sqrt{h}.
$$
Maximizing the concave quadratic in $\sqrt{h} \ge 0$ (noting $q D_0 - r(1-\beta) \ge q D_0 - r > 0$) gives
$$
\operatorname{Tr}\big((W - F)\rho^\Gamma\big) \le \frac{8r^2\big(2\beta - \frac{10}{9}\beta^2\big)}{8\big(q D_0 - r(1-\beta)\big)} = \frac{r^2\big(2\beta - \frac{10}{9}\beta^2\big)}{q D_0 - r(1-\beta)}. \qquad \square
$$

---

## 5. Explicit Rank-$\le 3$ Universal Dual Certificates on $\mathcal{D}_+$

For $1 \le i < j \le 3$ and $\sigma \in \{+1, -1\}$, define the real unit vectors $w_{ij}(\sigma) := (|ij\rangle - \sigma|ji\rangle)/\sqrt{2}$ (so $w_{ij}(+1) = V_{ij}$ and $w_{ij}(-1) = U_{ij}$). For any real triple $(d_{12}, d_{13}, d_{23})$ with $d_{12} \ge 0$, define the rank-$\le 3$ real positive semidefinite matrix
$$
Q(d_{12}, d_{13}, d_{23}) := d_{12}[V_{12}] + |d_{13}|[w_{13}(\operatorname{sgn} d_{13})] + |d_{23}|[w_{23}(\operatorname{sgn} d_{23})] \succeq 0.
$$
By direct calculation (verified symbolically in `verify_all.py`, Check 4), $2\Pi(Q)$ is block-diagonal with respect to the decomposition $\mathbb{C}^9 = \operatorname{span}\{|11\rangle, |22\rangle, |33\rangle\} \oplus \operatorname{span}\{|12\rangle, |21\rangle\} \oplus \operatorname{span}\{|13\rangle, |31\rangle\} \oplus \operatorname{span}\{|23\rangle, |32\rangle\}$:
- On $\operatorname{span}\{|11\rangle, |22\rangle, |33\rangle\}$, $2\Pi(Q) = -\frac{1}{2} D$ where $D = \left(\begin{smallmatrix} 0 & d_{12} & d_{13} \\ d_{12} & 0 & d_{23} \\ d_{13} & d_{23} & 0 \end{smallmatrix}\right)$.
- On each $2$-dimensional off-diagonal block $\operatorname{span}\{|ij\rangle, |ji\rangle\}$, $2\Pi(Q)$ has eigenvalues $\frac{3}{2}|d_{ij}|$ on $w_{ij}(\operatorname{sgn} d_{ij})$ and $\frac{1}{2}|d_{ij}|$ on $w_{ij}(-\operatorname{sgn} d_{ij})$.

Consequently, for $\Lambda = \frac{5}{2} - \mu$, the dual slack matrix $M := \Lambda I_9 - [L] - 2\Pi(Q)$ satisfies $M \succeq c_0 P_{\mathcal{K}(s,c)^\perp}$ if and only if:
1. $d_{12} \le \frac{2}{3}\Lambda$, $\Lambda - \frac{1}{2} d_{12} \ge c_0$, and $\Lambda - \frac{3}{2}|d_{13}| \ge c_0$, $\Lambda - \frac{3}{2}|d_{23}| \ge c_0$ (ensuring the off-diagonal blocks satisfy $M \succeq c_0 P_{\mathcal{K}^\perp}$, since $V_{12} \in \mathcal{K}$);
2. On the $3\times 3$ diagonal block, $M_{\mathrm{diag}} := \Lambda I_3 + \frac{1}{2} D - u u^\dagger \succeq c_0 (I_3 - [\phi_0])$.

We partition $\mathcal{D}_+$ into four exhaustive closed zones (setting $S = \sqrt{1-s^2}$, $C = \sqrt{1-c^2}$, $t_\mu = \Lambda / (5/2)$):

| Zone | Domain in $\mathcal{D}_+$ | $(\mu,\, c_0)$ | Dual weights $(d_{12}, d_{13}, d_{23})$ | Certification method |
| :--- | :--- | :--- | :--- | :--- |
| **Zone 1** | $s \le \frac{1}{8}$ and $c \le \frac{1}{5}$ | $(0,\; \frac{29}{20})$ | $(\frac{5}{3},\; -\frac{10}{3} s C,\; +\frac{10}{3} s C)$ | **Closed-form 4-term polynomial** |
| **Zone 2a** | $\notin\text{Z1}$ and $4s^2 + c^2 \le \frac{4}{25}$ | $(\frac{3}{250},\; \frac{11}{10})$ | $\frac{5}{3} t_\mu(1,\; c S - 2 s C,\; c S + 2 s C)$ | Exact `Fraction` interval Sylvester (2,545 leaves) |
| **Zone 2b** | $\frac{4}{25} \le 4s^2 + c^2 \le \frac{7}{25}$ | $(\frac{7}{200},\; \frac{7}{10})$ | $\frac{5}{3} t_\mu(1,\; c S - 2 s C,\; c S + 2 s C)$ | Exact `Fraction` interval Sylvester (1,067 leaves) |
| **Zone 3** | $4s^2 + c^2 \ge \frac{7}{25}$ | $(\frac{19}{250},\; 0)$ | $\frac{5}{3} t_\mu(1,\; \operatorname{clip}_1(2(cS - sC)),\; \operatorname{clip}_1(2(cS + sC)))$ | Exact `Fraction` interval Schur (7,535 leaves) |

**Proposition 5.1 (Exact Closed-Form Proof of Zone 1).**  
*For every $(s, c) \in [0, 1/8] \times [0, 1/5]$, the choice $d_{12} = 5/3$, $d_{13} = -d_{23} = -\frac{10}{3} s\sqrt{1-c^2}$ satisfies*
$$
\frac{5}{2} I_9 - [L] - 2\Pi(Q) \;\succeq\; \frac{29}{20}\, P_{\mathcal{K}(s, c)^\perp}.
$$

*Proof.*  
For the off-diagonal blocks: $d_{12} = 5/3 = \frac{2}{3}\cdot\frac{5}{2}$, $\frac{5}{2} - \frac{1}{2}\cdot\frac{5}{3} = \frac{5}{3} > \frac{29}{20}$, and $\frac{5}{2} - \frac{3}{2}\cdot\frac{10}{3} s C = \frac{5}{2} - 5 s C \ge \frac{5}{2} - \frac{5}{8} = \frac{15}{8} > \frac{29}{20}$.

For the $3\times 3$ diagonal block, conjugate $M_{\mathrm{diag}} - \frac{29}{20}(I_3 - [\phi_0])$ by $U = \operatorname{diag}(u_1, u_2, u_3)$ and then by the rational orthogonal matrix $B = [e_0, e_1, e_2]$ with $e_0 = (3,3,4)^T/\sqrt{34}$, $e_1 = (1,-1,0)^T/\sqrt{2}$, $e_2 = (2,2,-3)^T/\sqrt{17}$, setting $M_{\mathrm{sub}} := B^T U^\dagger M_{\mathrm{diag}} U B - \operatorname{diag}(0, \frac{29}{20}, \frac{29}{20})$. Exact algebraic simplification (all radicals $\sqrt{1-s^2}, \sqrt{1-c^2}$ cancel identically; verified in `verify_all.py`, Check 5) gives the three Sylvester minors in index order $(1, 2, 0)$:
$$
\begin{aligned}
(M_{\mathrm{sub}})_{11} &= \frac{100s^2 + 13}{60} > 0, \\
\det(M_{\mathrm{sub}}[1\!:\!2, 1\!:\!2]) &= \frac{18343 - 400500 s^2 + 180000 s^4(1-c^2) + 451200 c^2 s^2}{61200} \ge \frac{18343 - \frac{400500}{64}}{61200} = \frac{193363}{979200} > 0, \\
\det(M_{\mathrm{sub}}) &= \frac{s^2}{36720}\Big(7885 - 92296 c^2 - 251400 s^2(1-c^2)\Big) \ge \frac{s^2}{36720}\left(7885 - \frac{92296}{25} - \frac{251400}{64}\right) = \frac{53007\,s^2}{7344000}.
\end{aligned}
$$
For $s > 0$, all three minors are strictly positive, so $M_{\mathrm{sub}} \succ 0$ by Sylvester's criterion. At $s = 0$, direct evaluation gives $M_{\mathrm{sub}} = \operatorname{diag}(0, 13/60, 83/60) \succeq 0$. $\square$

**Proposition 5.2 (Exact Rational Interval Certification of Zones 2a, 2b, 3).**  
*In Zones 2a and 2b, $U^\dagger M_{\mathrm{diag}} U - c_0(I_3 - [e_0]) \succ 0$ (where $[e_0]$ has exact rational entries $\frac{1}{34}(3,3,4)^T(3,3,4)$) and the off-diagonal gap $\Lambda - \frac{3}{2}|d_{ij}| \ge c_0$ holds throughout; in Zone 3, $A := \Lambda I_3 + \frac{1}{2}D \succ 0$ and $\det(A - u u^\dagger) = \det(A) - \operatorname{Tr}(\operatorname{adj}(A)\operatorname{Re}(u u^\dagger)) > 0$ throughout.*

*Proof.*  
`verify_all.py` (Check 6) bisects $(s, c)$ using exact `Fraction` interval arithmetic, enclosing $\sqrt{x}$ by exact integer square roots (`math.isqrt`) at precision $10^{-9}$, skipping only boxes strictly outside the target zone or strictly above the decreasing upper boundary $c \le (1-4s^2)\sqrt{1-s^2}$ of $\mathcal{D}_+$, and certifying Sylvester's criterion (and off-diagonal gaps) strictly on every remaining box. All three zones terminate cleanly (Zone 2a: depth 18, 2,545 leaves; Zone 2b: depth 21, 1,067 leaves; Zone 3: depth 22, 7,535 leaves). $\square$

---

## 6. Exact Rational Two-Parabola Certification and Uniqueness

Combining Section 5 with $\Pi(\rho) \succeq 0$ (so $\operatorname{Tr}(Q(s,c)\Pi(\rho)) \ge 0$) yields, for every $(s,c)$ in a zone with parameters $(\mu, c_0)$:
$$
\langle L|\rho|L\rangle \le \frac{5}{2} - \mu - c_0\operatorname{Tr}(P_{\mathcal{K}^\perp}\rho) = \frac{5}{2} - \mu - c_0(q\delta + r\varepsilon).
$$
We also always have the spectral-overlap bound $\langle L|\rho|L\rangle \le q y + r(3 - y) =: B_2(q, y)$ (since $|\langle L|\psi\rangle|^2 = y$, $\|L\|^2 = 3$, and $\tau \perp \psi$). In the sign-rank-3 regime ($2qC_0 > r$, $qD_0 > r$), Lemma 4.2 eliminates $(\delta, \varepsilon)$ completely via $q\delta + r\varepsilon \ge r\beta$, giving a single-variable upper bound in $\beta \in [0, 1]$:
$$
t = \|\rho^\Gamma\|_1 = \langle L|\rho|L\rangle + \operatorname{Tr}\big((W - F)\rho^\Gamma\big) \;\le\; \min\!\big(\tfrac{5}{2} - \mu - c_0 r\beta,\; B_2\big) + \frac{r^2\big(2\beta - \frac{10}{9}\beta^2\big)}{q D_0 - r(1-\beta)}. \tag{1}
$$

On any closed rational box $[\mathrm{lo}, \mathrm{hi}] \times [\mathrm{left}, \mathrm{right}] \subset [81/100, 1] \times [0, 1]$ in $(q, w)$, let $Y = y(\mathrm{left})$, $r_{\mathrm{lo}} = 1 - \mathrm{hi}$, $r_{\mathrm{hi}} = 1 - \mathrm{lo}$, $c_2 = C_0(\mathrm{right})$, $d_{\mathrm{lo}} = D_0(\mathrm{right})$, $D_{\mathrm{lo}} = \mathrm{lo}\cdot d_{\mathrm{lo}}$, $B_2^+ = \mathrm{hi}\cdot Y + r_{\mathrm{lo}}(3 - Y)$ (valid since $B_2$ increases in $q$ for $y > 3/2$ and in $y$ for $q > 1/2$), and $C_1^+ = 8 r_{\mathrm{hi}}^2 / (9\,\mathrm{lo}\,d_{\mathrm{lo}})$. We prune a box by the first passing exact rational rule:

1. **Purity / Triangle / 2-Term Bessel / 3-Term Gram–Bessel** (Lemma 2.1): proves $t < 5/2$ strictly.
2. **Old sign bound** (requiring $2\,\mathrm{lo}\,c_2 > r_{\mathrm{hi}}$): $\min(5/2 - \mu, B_2^+) + C_1^+ < 5/2$ proves $t < 5/2$ strictly.
3. **Exact slope bound** (requiring $c_0 > 0$, $D_{\mathrm{lo}} > r_{\mathrm{hi}}$): if $c_0(D_{\mathrm{lo}} - r_{\mathrm{hi}}) \ge 2 r_{\mathrm{hi}}$, then for all $r \in [0, r_{\mathrm{hi}}]$ and $\beta \in [0, 1]$,
$$
(\mu + c_0 r\beta)(q D_0 - r + r\beta) \ge c_0 r\beta(D_{\mathrm{lo}} - r_{\mathrm{hi}}) \ge 2r_{\mathrm{hi}} r\beta \ge r^2\big(2\beta - \tfrac{10}{9}\beta^2\big),
$$
so (1) gives $t \le \frac{5}{2} - \mu \le \frac{5}{2}$, with strict inequality whenever $\mu > 0$, $\delta > 0$, or ($r > 0$ and $\beta > 0$).
4. **Exact two-parabola bound** (requiring $c_0 > 0$, $D_{\mathrm{lo}} > r_{\mathrm{hi}}$, $r_{\mathrm{lo}} > 0$): let $\beta_0 := \operatorname{clip}_{[0,1]}\!\big(\frac{5/2 - \mu - B_2^+}{c_0 r_{\mathrm{lo}}}\big)$. Replacing the correction in (1) by its exact box upper bound $g_+(\beta) = \frac{r_{\mathrm{hi}}^2(2\beta - \frac{10}{9}\beta^2)}{A_{\mathrm{den}} + B_{\mathrm{den}}\beta}$ with $A_{\mathrm{den}} = D_{\mathrm{lo}} - r_{\mathrm{hi}} > 0$, $B_{\mathrm{den}} = r_{\mathrm{hi}} > 0$:
   - On $[0, \beta_0]$ (when $\beta_0 > 0$): $B_2^+ + g_+(\beta) < 5/2 \iff P_1(\beta) := \frac{10}{9}\beta^2 + (\lambda B_{\mathrm{den}} - 2)\beta + \lambda A_{\mathrm{den}} > 0$ (with $\lambda = (5/2 - B_2^+)/r_{\mathrm{hi}}^2 > 0$).
   - On $[\beta_0, 1]$ (when $\beta_0 < 1$): $(5/2 - \mu - c_0 r_{\mathrm{lo}}\beta) + g_+(\beta) \le 5/2 \iff P_2(\beta) := (c_0 r_{\mathrm{lo}} B_{\mathrm{den}} + \frac{10}{9}r_{\mathrm{hi}}^2)\beta^2 + (\mu B_{\mathrm{den}} + c_0 r_{\mathrm{lo}} A_{\mathrm{den}} - 2r_{\mathrm{hi}}^2)\beta + \mu A_{\mathrm{den}} \ge 0$ (strict $> 0$ whenever $\beta_0 > 0$ or $\mu > 0$; when $\beta_0 = \mu = 0$, $P_2(0) = 0$ and $P_2(\beta) > 0$ for all $\beta > 0$).
   Both $P_1, P_2$ have strictly positive leading coefficients, so their exact minima on $[0, \beta_0]$ and $[\beta_0, 1]$ occur at clamped rational vertices with zero square roots.

In `verify_all.py` (Check 7), exact `Fraction` bisection certifies all four zones on $[81/100, 1] \times [0, 1]$ at $T = 5/2$ in under $0.5\text{ s}$:
- **Zone 1** ($\mu = 0$, $c_0 = 29/20$): depth $19$, $1{,}472$ leaves.
- **Zone 2a** ($\mu = 3/250$, $c_0 = 11/10$): depth $15$, $435$ leaves.
- **Zone 2b** ($\mu = 7/200$, $c_0 = 7/10$): depth $15$, $249$ leaves.
- **Zone 3** ($\mu = 19/250$, $c_0 = 0$): depth $17$, $310$ leaves.

This completes the proof that $\|\rho^\Gamma\|_1 \le 5/2$ (i.e., $\mathcal{N}(\rho) \le 3/4$) for every density matrix $\rho$ with $\Pi(\rho) \succeq 0$.

### Proof of Uniqueness of the Extremizer $\rho_{3/5}$

Suppose $\Pi(\rho) \succeq 0$ and $\|\rho^\Gamma\|_1 = 5/2$. Because every leaf in Zones 2a, 2b, and 3 yields strict inequality $t < 5/2$, the canonical polar phases must lie in Zone 1 ($0 \le s \le 1/8$, $0 \le c \le 1/5$), and every inequality along the Zone-1 chain must be tight:
1. $\delta = 0$ (since $q - r\beta \ge q - r > 0$), $\varepsilon = 0$, $\operatorname{Tr}(Q(s, c)\Pi(\rho)) = 0$, and $\operatorname{Tr}(M(s,c)\rho) = 0$.
2. If $s > 0$, Proposition 5.1 shows $M_{\mathrm{sub}} \succ 0$ strictly, hence $M_{\mathrm{diag}} \succ 0$ strictly (its only kernel direction in $\mathbb{C}^9$ is $V_{12}$); thus $\operatorname{Tr}(M\rho) = 0$ would force $\rho = [V_{12}]$, giving $\langle L|\rho|L\rangle = 0$ and $\|\rho^\Gamma\|_1 = 2 < 5/2$, contradiction. Hence $s = 0$, so $u = (1, 1, c + i\sqrt{1-c^2})$ with $c \in [0, 1/5]$, and $\ker(M(0,c)) = \mathcal{K}(0,c) = \operatorname{span}\{|\phi_0\rangle, |V_{12}\rangle\}$.
3. Furthermore, if $r = 0$, then $\rho = [\psi]$ is pure in $\mathcal{K}(0,c)$ with $\Theta_L|\psi\rangle = +|\psi\rangle$, and since $\langle V_{12}|\Pi([\phi_0])|V_{12}\rangle = -9/68 < 0$, $\langle V_{12}|\Pi(\rho)|V_{12}\rangle \ge 0$ forces $|\langle\phi_0|\psi\rangle|^2 < 1$, giving $\langle L|\rho|L\rangle < \frac{50}{17}\cdot 1$ and in fact $\operatorname{Tr}(M\rho) = 0, \langle V_{12}|\Pi(\rho)|V_{12}\rangle = 0$ gives $\langle L|\rho|L\rangle = \frac{5}{2}$ which forces $q = 17/20 < 1$, contradicting $r = 0$. More directly, since $\beta = 0$ (otherwise strict inequality holds in `slope_exact` and `two_parabola`), $h = 0$ and $t = \langle L|\rho|L\rangle = 5/2$.
4. Write the most general density matrix supported on $\mathcal{K}(0, c) = \operatorname{span}\{|\phi_0\rangle, |V_{12}\rangle\}$ as $\rho = \alpha[\phi_0] + (1-\alpha)[V_{12}] + \xi|\phi_0\rangle\langle V_{12}| + \bar\xi|V_{12}\rangle\langle\phi_0|$. Since $\langle L|V_{12}\rangle = 0$ and $|\langle L|\phi_0\rangle|^2 = 50/17$, $\langle L|\rho|L\rangle = 5/2$ forces $\alpha = \frac{5/2}{50/17} = \frac{17}{20}$ and $1-\alpha = \frac{3}{20}$.
5. Direct expansion of $\Pi(\rho)$ (verified symbolically in `verify_all.py`, Check 8) shows that the four diagonal entries $\Pi(\rho)_{13,13} = \Pi(\rho)_{31,31} = \Pi(\rho)_{23,23} = \Pi(\rho)_{32,32} = 0$, so by $\Pi(\rho) \succeq 0$ every entry in those rows must vanish:
   - $\Pi(\rho)_{13,31} = \frac{3}{20} c = 0 \implies c = 0$ (so $u_3 = i$);
   - at $c = 0$, $\Pi(\rho)_{13,32} = -\frac{\sqrt{17}}{17}\operatorname{Im}(\xi) = 0$ (and $\Pi(\rho)_{23,31} = +\frac{\sqrt{17}}{17}\operatorname{Im}(\xi) = 0$) $\implies \operatorname{Im}(\xi) = 0$;
   - finally, $\langle V_{12}|\Pi(\rho)|V_{12}\rangle = 0$ with $\Pi(\rho) \succeq 0$ forces $\Pi(\rho)|V_{12}\rangle = 0$, whose $|11\rangle$ entry is $\frac{3\sqrt{34}}{34}\operatorname{Re}(\xi) = 0 \implies \operatorname{Re}(\xi) = 0$.
6. Thus $\rho = \frac{17}{20}[\phi_0(0,0)] + \frac{3}{20}[V_{12}] = \rho_{3/5}$ identically! Since complex conjugation maps $\rho_{3/5}$ to $\bar\rho_{3/5} = (\operatorname{diag}(1,1,-1)\otimes I_3)\rho_{3/5}(\operatorname{diag}(1,1,-1)\otimes I_3)^T$, every extremizer lies in the $O(3)\times O(3)$ orbit of $\rho_{3/5}$. $\square$

---

## 7. Independent Verification Summary

Running `python3 verify_all.py` executes all nine verification suites in ~10 seconds on a single CPU core with zero failures:
- **Check 1:** Exact SymPy verification of $\rho_{3/5}$, $\sigma_{3/5} = \Pi(\rho_{3/5})$, $\mathcal{N}(\rho_{3/5}) = 3/4$, and exact spectrum of the rank-1 dual matrix $M_* = \frac{5}{2}I - [L_*] - \frac{10}{3}\Pi([V_{12}])$.
- **Check 2:** Exact SymPy verification of the Bell-mixture obstruction $\rho_{\mathrm{Bell}}$ ($3F = 5/2$, $\mathcal{N} = \sqrt{7/12} > 3/4$, $\Pi(\rho_{\mathrm{Bell}}) \not\succeq 0$).
- **Check 3:** Exact SymPy proof of Lemma 2.1 (Gram–Bessel determinant, algebraic identity, $s_\tau = 1/8$ SOS, $E_1$ Hessian and center).
- **Check 4:** Exact SymPy proof of Lemma 4.1 across all $81$ matrix-unit pairs and full $9\times 9$ block decomposition of $2\Pi(Q)$.
- **Check 5:** Exact SymPy closed-form proof of Zone 1 ($0 \le s \le 1/8$, $0 \le c \le 1/5$, $\mu = 0$, $c_0 = 29/20$).
- **Check 6:** Exact `Fraction` interval-arithmetic Sylvester certification of Phase Zones 2a, 2b, 3 ($11{,}147$ total leaves).
- **Check 7:** Exact `Fraction` box-bisection certification of $(q, w) \in [81/100, 1]\times[0,1]$ at exact $T = 5/2$ across all four zones ($2{,}466$ total leaves).
- **Check 8:** Exact SymPy verification of the uniqueness proof for $\rho_{3/5}$ up to $O(3)\times O(3)$.
- **Check 9:** Independent tolerance-robust numerical cross-checks ($4{,}000$ random $9\times 9$ PSD matrix checks across $\mathcal{D}_+$, $5{,}000$ random phase reductions $(S^1)^3 \to \mathcal{D}_+$, and $>800$ random quantum state tests of Lemma 4.2).

---

## References

1. X. Zhang and Z. Cui, *How much entanglement can two spin-one decays hide?* (PC-90954 proposal materials, pinned commit `3801776f2c87265a0e338ffdacc08169925cfd50`), https://github.com/DelicateNorman/spin-alignment/tree/3801776f2c87265a0e338ffdacc08169925cfd50
2. X. Chen, S. Wang, and Y. Mao, *Understanding Polarization Correlation of Entangled Vector Meson Pairs*, https://arxiv.org/abs/1202.4206v3
3. G. Vidal and R. F. Werner, *Computable measure of entanglement*, Phys. Rev. A 65, 032314 (2002), https://doi.org/10.1103/PhysRevA.65.032314 and https://arxiv.org/abs/quant-ph/0102117
4. C. H. Bennett et al., *Unextendible Product Bases and Bound Entanglement*, https://arxiv.org/abs/quant-ph/9808030
5. V. Kanachova, F. Liu, and Z. Tu, *Qubit–Qutrit Quantum Tomography of hadronic $\Lambda\phi$ and $\Lambda K^{\ast 0}$ systems*, https://arxiv.org/abs/2609.11151v1
6. D. Sharma, V. Rawoot, and S. K. Haldar, *Quantum Correlations in the Decay of $B^0$ meson and Entanglement Entropy*, https://arxiv.org/abs/2606.28034v1
