# Nonexistence of Exact Half-Frequency Bound Modes in a Two-Tone Time-Modulated Dielectric Slab (PC-91013)

## Main Theorem

**Theorem 1 (Negative Resolution of PC-91013).**
Let
$$e(t) = a + b\cos t + c\cos(2t + \phi), \qquad a, \phi \in \mathbb{R}, \quad b, c > 0, \quad \min_{t \in \mathbb{R}} e(t) > 0,$$
inside $|x| < L$ ($L > 0$), with $e \equiv 1$ in $|x| > L$, and let $3/2 < k < 5/2$. Consider the two source-free Maxwell scalar systems with tangential factor $\exp(iky)$:

- **TE:** $E_{xx} - k^2 E = \partial_t^2(e E)$ on each layer, with $E$ and $E_x$ continuous across $x = \pm L$.
- **TM:** $U_{xx} - k^2 U = e\,\partial_t^2 U$ on each layer, with $U$ and $e^{-1} U_x$ continuous across $x = \pm L$.

Then for **every** choice of $(a, b, c, \phi, L, k)$ in this domain, **neither** system admits a nonzero complex solution that is smooth up to each interface within each layer, antiperiodic in time ($u(x, t + 2\pi) = -u(x, t)$), and square integrable over $\mathbb{R}_x \times [0, 2\pi]_t$.

---

## Proof Strategy Overview

The obstacle left open by the proposers' single-tone and single-frequency theory [1] is that for two-tone modulation ($b, c > 0$) in the window $3/2 < k < 5/2$, two absolute exterior evanescent frequencies $|\nu| = 1/2$ and $|\nu| = 3/2$ coexist with distinct vacuum decay rates $\alpha_{1/2} > \alpha_{3/2} > 0$, while the temporal operator $J = W e W$ has second-neighbor Fourier couplings and (for generic $\phi$) broken time-reflection symmetry.

We resolve the problem completely by analyzing the complex-time Liouville map $s(t) = \int_0^t e(\tau)^{-1/2}\,d\tau$ on the genus-1 elliptic curve $y^2 = P_4(z)$ (or its rational degeneration when $P_4$ has a double root inside the unit disk), where $z = e^{it}$ and $e(t) = z^{-2} P_4(z)$:

1. **Complex-plane geometry of the Liouville potential (Section 2).** Because $c > 0$, $P_4(0) = \frac{c}{2} e^{-i\phi} \neq 0$, so $z = 0$ ($\operatorname{Im} t \to +\infty$) lies at a *finite* complex optical height $H_0 > 0$ in the upper half $s$-plane. The antiholomorphic inversion symmetry $\tau(z, y) = (1/\bar{z}, \bar{y}/\bar{z}^2)$ forces the elliptic lattice to be rectangular, $\Lambda = \mathbb{Z} T + 4 i H_{\mathrm{branch}} \mathbb{Z}$, and the two points $O_\pm$ over $z = 0$ satisfy $\operatorname{Im} s(O_+) + \operatorname{Im} s(O_-) = 2 H_{\mathrm{branch}}$. Consequently, the minimal singularity height $H_0 = \min(\operatorname{Im} s(O_+), \operatorname{Im} s(O_-))$ satisfies $0 < H_0 \le H_{\mathrm{branch}} \le \infty$, and the Liouville potential $Q(s) = \rho_{ss}/\rho$ is holomorphic on $\{|\operatorname{Im} s| < H_0\}$ with double poles $-\frac{1}{4}(s - s_0)^{-2}$ at the points over $z = 0$ (and, only when $\operatorname{Im} s(O_+) = \operatorname{Im} s(O_-) = H_{\mathrm{branch}}$, also $+\frac{3}{4}(s - B_j)^{-2}$ at the two branch points $B_1, B_2$). Crucially, when $\operatorname{Im} s(O_+) = \operatorname{Im} s(O_-)$, the divisor symmetry of $z(s)$ together with $b > 0$ forces the horizontal separation $\Delta x = \operatorname{Re}(s(O_-) - s(O_+))$ to satisfy $\Delta x / T \in (0, 1) \setminus \{1/2\}$.
2. **Rigorous Bessel-matched complex WKB on the indented strip $\operatorname{Im} s = H_0$ (Section 3).** Using a direct Variation-of-Parameters / Grönwall bound along a contour at height $\operatorname{Im} s = H_0$ indented below each pole by a semicircle of radius $1/\omega$, we match the exact Hill solutions to the order-0 (at $z = 0$) and order-1 (at $B_j$) Hankel model functions. A six-line Wronskian identity proves directly that the vertical-side boundary error is $O(\omega^{-1} e^{-H_0 \omega})$, strictly dominated by the pole contributions at $s_0^\pm$. Evaluating the Hankel integrals in closed form via Fubini's theorem and the Beta function yields the exact universal Fourier-tail hierarchy on the 2D spectral subspace $V_n$ of the $n$-th antiperiodic gap: for the unit vector $v_n^+ \in V_n$ with $v_n^+(-3/2) = 0$,
   $$v_n^+(+3/2) = \Theta(\omega_n e^{-H_0 \omega_n} A_n), \qquad \omega_n \frac{v_n^+(+1/2)}{v_n^+(+3/2)} = \kappa_1 \frac{B_n}{A_n} + O\!\left(\frac{\log \omega_n}{\omega_n}\right), \qquad \frac{v_n^+(-1/2)}{v_n^+(+3/2)} = O\!\left(\frac{\log \omega_n}{\omega_n^2}\right),$$
   with universal nonzero constant $|\kappa_1| = 3\sqrt{2}\big(\Gamma(3/4)/\Gamma(1/4)\big)^2 \sqrt{c} > 0$, where $A_n = B_n = 1$ in Case I ($\operatorname{Im} s(O_+) < \operatorname{Im} s(O_-)$ or double root) and $A_n = e^{i\omega_n x_0^+} + \eta_0 e^{i\omega_n x_0^-}$, $B_n = e^{i\omega_n x_0^+} - \eta_0 e^{i\omega_n x_0^-}$ ($|\eta_0| = 1$) in Case II ($\operatorname{Im} s(O_+) = \operatorname{Im} s(O_-)$).
3. **Elimination of all face-trace configurations and all $L > 0$ (Sections 4–5).** Because the Hill gap width satisfies $\lambda_n^+ - \lambda_n^- = O(n^{-K})$ for every $K > 0$ (and in fact $O(\omega_n e^{-2 H_0 \omega_n})$), the exact midplane matching equation holds uniformly on the entire 2D subspace $V_n$ up to $O(\omega_n^{-7} e^{-H_0 \omega_n})$.
   - One-frequency traces ($f_1 = 0$ or $f_3 = 0$) are excluded by the Korotyaev entire-discriminant obstruction [1, 2] (reproduced self-contained in Section 4).
   - Pure cross-chirality two-frequency traces ($c_{+3/2}, c_{-1/2} \neq 0$, $c_{-3/2} = c_{+1/2} = 0$, or its conjugate) are excluded at $O(1)$ because $v_n^+$ forces the matching quotient to tend to $\alpha_3$ (TE) or $\beta_3^{-1}$ (TM), while $v_n^-$ forces it to tend to $\alpha_1$ (TE) or $\beta_1^{-1}$ (TM), contradicting $\alpha_1 > \alpha_3$ and $\beta_1 > \beta_3$.
   - All remaining two-frequency traces have $c_{+3/2} c_{+1/2} \neq 0$ (or its conjugate $c_{-3/2} c_{-1/2} \neq 0$). Leading-order phase matching along the nondegenerate odd indices forces $2 L / T = M \in \mathbb{Z}_{\ge 1}$ (using $\Delta x / T \notin \{0, 1/2\}$ in Case II). At commensurate thickness $2 L = M T$, the odd quasimomentum expansion $z_n^- = n\pi + Q_0/(n\pi) + O(n^{-3})$ [2] forces the spatial matching factor to have a purely even asymptotic expansion $K_* + O(n^{-2})$ with **zero $O(1/\omega_n)$ term**, whereas the right-hand side has a strictly nonzero $O(1/\omega_n)$ term proportional to $(\alpha_1 - \alpha_3) (c_{+1/2}/c_{+3/2}) \overline{\kappa_1} \overline{B_n/A_n}$ (TE) or $-(\beta_1 - \beta_3)\beta_3^{-2} (c_{+1/2}/c_{+3/2}) \overline{\kappa_1} \overline{B_n/A_n}$ (TM) along an infinite positive-density set of odd $n$ where $|A_n|, |B_n| \ge c_2 > 0$. This yields a contradiction in every case.

---

## 1. Self-Adjoint Formulation, Interface Matching, and Liouville Normalization

We work in the Hilbert space $L^2_{\mathrm{anti}}(\mathbb{T})$ of $2\pi$-antiperiodic functions on $\mathbb{R}$, with inner product $\langle u, w \rangle = \frac{1}{2\pi} \int_0^{2\pi} u(t) \overline{w(t)}\,dt$ and orthonormal Fourier basis $e_\nu(t) = e^{i\nu t}$ for $\nu \in \mathbb{Z} + \frac{1}{2}$. Let $D = -i\partial_t$ and $W = |D|$, so $W e_\nu = |\nu| e_\nu$ is strictly positive and invertible on $L^2_{\mathrm{anti}}(\mathbb{T})$.

In the exterior $|x| > L$, each temporal harmonic $\nu \in \mathbb{Z} + \frac{1}{2}$ obeys $u_\nu'' = (k^2 - \nu^2) u_\nu$. Square integrability over $\mathbb{R}_x \times [0, 2\pi]_t$ forces $u_\nu(x) \equiv 0$ for all $|\nu| \ge k$, and $u_\nu(x) = u_\nu(\pm L) \exp(-\alpha_\nu (|x| - L))$ for $|\nu| < k$, where $\alpha_\nu = \sqrt{k^2 - \nu^2} > 0$. Since $3/2 < k < 5/2$, the allowed exterior subspace is four-dimensional:
$$F_k = \operatorname{span}\{e_{-3/2}, e_{-1/2}, e_{+1/2}, e_{+3/2}\}, \qquad \alpha_1 := \alpha_{\pm 1/2} = \sqrt{k^2 - \tfrac{1}{4}} > \alpha_3 := \alpha_{\pm 3/2} = \sqrt{k^2 - \tfrac{9}{4}} > 0.$$

Inside $|x| < L$, define $u = W^{-1} E$ for TE and $u = W U$ for TM. In both polarizations, $u$ solves
$$u_{xx} + (J - k^2) u = 0, \qquad J := W e W.$$
The quadratic form $\langle J u, u \rangle = \frac{1}{2\pi} \int_0^{2\pi} e(t) |W u(t)|^2\,dt$ is positive, closed, and equivalent to the $H^1$-norm on $L^2_{\mathrm{anti}}(\mathbb{T})$, so $J$ is self-adjoint, strictly positive, and has compact resolvent. Moreover, since $e(t)$ is real-valued on $\mathbb{R}$, $J$ commutes with the antiunitary time-conjugation operator $(\mathcal{C} u)(t) := \overline{u(t)}$, which acts in Fourier coordinates as $(\mathcal{C} u)_\nu = \overline{u_{-\nu}}$.

Splitting a putative nonzero solution into even and odd parts under $x \mapsto -x$, at least one parity sector $\sigma \in \{+1, -1\}$ ($u(-x, t) = \sigma u(x, t)$) is nonzero. In that sector, let $f := u(L) \in F_k$ and $g := u_x(L^-)$. Interface continuity ($E, E_x$ continuous for TE; $U, e^{-1} U_x$ continuous for TM) gives $f \neq 0$ (if $f = 0$ then $g = 0$, forcing $u \equiv 0$ by projection onto the eigenbasis of $J$) and
$$f = f_1 + f_3, \qquad f_1 = c_{-1/2} e_{-1/2} + c_{+1/2} e_{+1/2}, \qquad f_3 = c_{-3/2} e_{-3/2} + c_{+3/2} e_{+3/2},$$
$$g = \begin{cases} -A f = -\alpha_1 f_1 - \alpha_3 f_3 & \text{(TE)}, \\ -J A W^{-2} f = -J(\beta_1 f_1 + \beta_3 f_3) & \text{(TM)}, \end{cases} \tag{1.1}$$
where $\beta_1 := 4 \alpha_1 > \beta_3 := \frac{4}{9} \alpha_3 > 0$. Setting $K = J - k^2$, propagating backward to $x = 0$ yields the exact midplane condition on every eigenfunction $u_\lambda$ of $J$ with eigenvalue $\lambda > k^2$ and $q := \sqrt{\lambda - k^2} > 0$:
$$\begin{aligned}
q \sin(L q) \langle f, u_\lambda \rangle + \cos(L q) \langle g, u_\lambda \rangle &= 0 \qquad (\text{even, } \sigma = +1), \\
q \cos(L q) \langle f, u_\lambda \rangle - \sin(L q) \langle g, u_\lambda \rangle &= 0 \qquad (\text{odd, } \sigma = -1).
\end{aligned} \tag{1.2}$$
Note also that $\mathcal{C}$ preserves $F_k$, commutes with $A$, $W$, and $J$, and maps $(c_\nu)$ to $(\overline{c_{-\nu}})$, so $\mathcal{C} u$ is also a solution in the same polarization and parity sector.

### Liouville Transformation and Exact Norm Isometry

Let $J u = \lambda u$ ($\lambda = \omega^2 > 0$) on $L^2_{\mathrm{anti}}(\mathbb{T})$, and set $U := W^{-1} u$. Then $W e W^2 U = \lambda W U$, hence
$$-U''(t) = \frac{\lambda}{e(t)} U(t), \qquad U(t + 2\pi) = -U(t). \tag{1.3}$$
Define the travel-time coordinate and Liouville weight
$$s(t) := \int_0^t e(\tau)^{-1/2}\,d\tau, \qquad T := s(2\pi) > 0, \qquad \rho(s) := e(t(s))^{-1/4}, \qquad v(s) := \rho(s) U(t(s)). \tag{1.4}$$
Since $\partial_t = \rho(s)^2 \partial_s$, direct differentiation yields $-e(t) \partial_t^2(v/\rho) = \rho^{-1}(-v_{ss} + Q(s) v)$, where
$$-v''(s) + Q(s) v(s) = \lambda v(s), \qquad v(s + T) = -v(s), \qquad Q(s) := \frac{\rho''(s)}{\rho(s)}. \tag{1.5}$$
Moreover, for any two eigenfunctions $u_1 = W U_1$, $u_2 = W U_2$ with $J u_1 = \lambda_1 u_1$, integrating by parts and changing variables $dt = e(t)^{1/2}\,ds$ gives the exact isometry
$$\langle u_1, u_2 \rangle_{L^2(\mathbb{T})} = \frac{1}{2\pi} \int_0^{2\pi} (-U_1'') \overline{U_2}\,dt = \frac{\lambda_1}{2\pi} \int_0^{2\pi} e(t)^{-1} U_1(t) \overline{U_2(t)}\,dt = \frac{\lambda_1}{2\pi} \int_0^T v_1(s) \overline{v_2(s)}\,ds. \tag{1.6}$$
In particular, if $\|u\|_{L^2(\mathbb{T})} = 1$, then $\|v\|_{L^2(0, T)} = \sqrt{2\pi}/\omega$, and its Fourier coefficients $u_\nu = \langle u, e_\nu \rangle = |\nu| U_\nu$ are given by
$$u_\nu = \frac{|\nu|}{2\pi} \int_0^{2\pi} U(t) e^{-i\nu t}\,dt = \frac{|\nu|}{2\pi} \int_0^T g_\nu(s) v(s)\,ds, \qquad g_\nu(s) := e(t(s))^{3/4} e^{-i\nu t(s)}. \tag{1.7}$$

The scaled Hill operator $-\partial_r^2 + p(r)$ on $r = s/T \in [0, 1]$ with $p(r) = T^2 Q(T r)$ has periodic ground state $\rho(Tr) > 0$ at energy $E_0^+ = 0$ (since $\int \rho^2 |(v/\rho)'|^2 \ge 0$). Its antiperiodic eigenvalues correspond to odd indices $n = 2m + 1$ ($m \ge 0$), forming pairs $0 < \lambda_n^- \le \lambda_n^+$ with $\omega_n^\pm := \sqrt{\lambda_n^\pm}$ and $z_n^\pm := T \omega_n^\pm$. By Korotyaev [2, Theorem 1.1, eqs. (1.11), (1.14), Remark 1, and (2.4)–(2.9)], since $p \in C^\infty(\mathbb{R}/\mathbb{Z})$:
1. The energy gaps $\gamma_n := T^2(\lambda_n^+ - \lambda_n^-)$ decay faster than any inverse power of $n$ (so $\lambda_n^+ - \lambda_n^- = O(n^{-K})$ for every $K > 0$, and in fact $O(\omega_n e^{-2 H_0 \omega_n})$ as proved directly in Section 3).
2. The quasimomentum $\kappa(z)$ satisfies $\kappa(z_n^\pm) = n\pi$, has the Herglotz representation $\kappa(z) = z + \int_{\mathbb{R}} \frac{d\mu(t)}{t - z}$ with nonnegative even measure $d\mu(t) = \operatorname{Im}\kappa(t+i0)\,dt/\pi$ (all odd moments $Q_{2j+1} = 0$), and obeys the edge asymptotic expansion to every order $m \ge 0$:
   $$\kappa(z_n^\pm) = z_n^\pm - \sum_{j=0}^m Q_{2j} (z_n^\pm)^{-2j-1} + O(n^{-2m-2}), \qquad Q_0 = \frac{1}{2} \int_0^1 p(r)\,dr = \frac{T}{2} \int_0^T \left(\frac{\rho_s}{\rho}\right)^2 ds > 0. \tag{1.8}$$
   Inverting (1.8) gives the purely odd asymptotic series
   $$z_n^\pm = n\pi + \frac{Q_0}{n\pi} + O(n^{-3}). \tag{1.9}$$

---

## 2. Complex Geometry of the Liouville Map and Poles of $Q(s)$

Introduce $z = e^{it}$, so $dt = \frac{dz}{iz}$ and $e(t) = z^{-2} P_4(z)$, where
$$P_4(z) := \frac{c}{2} e^{-i\phi} + \frac{b}{2} z + a z^2 + \frac{b}{2} z^3 + \frac{c}{2} e^{i\phi} z^4.$$
Since $c > 0$, $P_4(0) = \frac{c}{2} e^{-i\phi} \neq 0$. Since $e(t) > 0$ on $|z| = 1$, $P_4(z)$ has no roots on $|z| = 1$ and satisfies the reciprocal reality identity $z^4 \overline{P_4(1/\bar{z})} = P_4(z)$. Hence $P_4(z)$ has exactly two roots $z_1, z_2$ (counted with multiplicity) in the punctured unit disk $0 < |z| < 1$, and two reciprocal roots $1/\bar{z}_1, 1/\bar{z}_2$ in $|z| > 1$.

Along $|z| = 1$, the differential $ds = e(t)^{-1/2}\,dt$ takes the algebraic form
$$ds = \frac{dz}{i y}, \qquad y^2 = P_4(z), \tag{2.1}$$
where $y = z\sqrt{e(t)}$ on the physical unit circle $\Gamma_+$ ($|z| = 1$ with $y/z > 0$). Thus $z'(s) = i y(s)$, and
$$\rho(s)^4 = e(t(s))^{-1} = \frac{z(s)^2}{y(s)^2}, \qquad g_\nu(s) = e(t(s))^{3/4} z(s)^{-\nu} = y(s)^{3/2} z(s)^{-\nu - 3/2}. \tag{2.2}$$

**Lemma 2.1 (Global Analyticity Strip and Pole Classification).**
For every $a, \phi \in \mathbb{R}$ and $b, c > 0$ with $\min_t e(t) > 0$, the functions $z(s)$, $y(s)$, and $Q(s)$ extend meromorphically to $\mathbb{C}$ with real period $T$ and satisfy $z(\bar{s}) = 1/\overline{z(s)}$, $Q(\bar{s}) = \overline{Q(s)}$. There exists $H_0 > 0$ such that on the open strip $\Sigma_{H_0} := \{s \in \mathbb{C} : |\operatorname{Im} s| < H_0\}$, $z(s)$ and $y(s)$ are holomorphic and zero-free, $|z(s)| < 1$ for $0 < \operatorname{Im} s < H_0$, and $Q(s)$ is holomorphic. Exactly one of the following two cases holds on the upper boundary line $\operatorname{Im} s = H_0$:

- **Case I (Single pole per period).** Either $z_1 = z_2$ (double root) or $z_1 \neq z_2$ with $\operatorname{Im} s(O_+) < \operatorname{Im} s(O_-)$. Modulo $T\mathbb{Z}$, $z(s)$ has a **unique** zero $s_0^+ = x_0^+ + i H_0$ on $\operatorname{Im} s = H_0$ (which is simple), $y(s)$ is zero-free on $\{0 \le \operatorname{Im} s \le H_0\}$, and $s_0^+$ is the **unique** pole of $Q(s)$ modulo $T\mathbb{Z}$ on $\operatorname{Im} s = H_0$, with
  $$Q(s) = -\frac{1}{4(s - s_0^+)^2} + \frac{q_{-1}^+}{s - s_0^+} + O(1) \qquad (s \to s_0^+). \tag{2.3}$$
- **Case II (Two equal-height poles over $z = 0$ and two branch points).** $z_1 \neq z_2$ and $\operatorname{Im} s(O_+) = \operatorname{Im} s(O_-) = H_{\mathrm{branch}} = H_0$. Modulo $T\mathbb{Z}$, the poles of $Q(s)$ on $\operatorname{Im} s = H_0$ consist of **four pairwise distinct points**:
  1. two simple zeros $s_0^+ = x_0^+ + i H_0$ and $s_0^- = x_0^- + i H_0$ of $z(s)$ (with $y(s_0^-) = -y(s_0^+) \neq 0$), at each of which $Q(s)$ has the principal part (2.3);
  2. two simple zeros $B_1 = x_B + i H_0$ and $B_2 = x_B + \frac{T}{2} + i H_0$ of $y(s)$ (with $z(B_j) = z_j \neq 0$), at each of which $Q(s) = +\frac{3}{4(s - B_j)^2} + O(1)$.

  Furthermore, because $b > 0$, the real separation $\Delta x := (x_0^- - x_0^+) \bmod T$ satisfies
  $$\frac{\Delta x}{T} \in (0, 1) \setminus \left\{\tfrac{1}{2}\right\}. \tag{2.4}$$

*Proof.* We treat the double-root and distinct-root geometries separately.

**Subcase 1: $z_1 = z_2 \in \mathbb{D} \setminus \{0\}$.** Then $P_4(z) = \frac{c}{2} e^{i\phi} (z - z_1)^2 (z - 1/\bar{z}_1)^2$, so $y(z)$ is single-valued on $|z| \le 1$ and vanishes only at $z_1$ inside $|z| < 1$. Consider the Möbius disk automorphism $w(z) := \frac{z - z_1}{1 - \bar{z}_1 z}$. Direct differentiation gives
$$\frac{dw}{w} = \frac{(1 - |z_1|^2)\,dz}{(z - z_1)(1 - \bar{z}_1 z)} = \frac{-(1 - |z_1|^2) \bar{z}_1^{-1}\,dz}{(z - z_1)(z - 1/\bar{z}_1)},$$
so $ds = \frac{dz}{i y(z)}$ is a constant multiple of $\frac{dw}{i w}$. Since $s$ increases by $T > 0$ as $z$ (and hence $w$) traverses the unit circle once counterclockwise, we have $w(z(s)) = e^{2\pi i (s - s_{\mathrm{ref}}) / T}$ for a real constant $s_{\mathrm{ref}}$, and hence
$$z(s) = \frac{w + z_1}{1 + \bar{z}_1 w}, \qquad w = e^{2\pi i (s - s_{\mathrm{ref}}) / T}.$$
Thus $|z(s)| < 1$ on the entire upper half-plane $\operatorname{Im} s > 0$, $y(s) = \frac{1}{i} z'(s)$ is holomorphic and zero-free on $\operatorname{Im} s \ge 0$, and $z(s) = 0$ holds if and only if $w = -z_1$, giving a unique simple zero $s_0^+ \pmod T$ in $\operatorname{Im} s > 0$ at height $H_0 = \frac{T}{2\pi} \log(1/|z_1|) > 0$. This lies in Case I.

**Subcase 2: $z_1 \neq z_2$ in $\mathbb{D} \setminus \{0\}$.** The compact Riemann surface $E = \{(z, y) : y^2 = P_4(z)\}$ (completed at $\infty$) is a smooth genus-1 elliptic curve carrying the nowhere-vanishing holomorphic 1-form $\omega = \frac{dz}{iy}$. It admits:
- the antiholomorphic involution $\tau(z, y) = (1/\bar{z}, \bar{y}/\bar{z}^2)$, which satisfies $\tau^* \omega = \overline{\omega}$ and fixes pointwise the two disjoint real ovals $\Gamma_+$ ($|z|=1, y/z > 0$) and $\Gamma_-$ ($|z|=1, y/z < 0$);
- the hyperelliptic involution $\iota(z, y) = (z, -y)$, which satisfies $\iota^* \omega = -\omega$, swaps $\Gamma_+$ and $\Gamma_-$, and fixes the four branch points $(z_1, 0), (z_2, 0), (1/\bar{z}_1, 0), (1/\bar{z}_2, 0)$.

Under the Abel–Jacobi uniformization $E \xrightarrow{\sim} \mathbb{C}/\Lambda$ with $s(1, \sqrt{P_4(1)}) = 0$, $\Gamma_+$ maps to $\mathbb{R}/T\mathbb{Z}$ (with $T = \int_{\Gamma_+} \omega > 0$) and $\tau$ acts as $s \mapsto \bar{s}$. Because $\tau$ fixes two disjoint circles on $\mathbb{C}/\Lambda$ ($\Gamma_+$ and $\Gamma_-$), the lattice $\Lambda$ must be rectangular (a rhombic lattice $\mathbb{Z} T + \mathbb{Z}(T/2 + i Y)$ has only one fixed circle under $s \mapsto \bar{s}$). Hence $\Lambda = \mathbb{Z} T + \mathbb{Z}(4 i H_{\mathrm{branch}})$ for a unique $H_{\mathrm{branch}} > 0$, with $\Gamma_+ = \{\operatorname{Im} s = 0\}$ and $\Gamma_- = \{\operatorname{Im} s = 2 H_{\mathrm{branch}}\}$. The preimage $\mathcal{D} = \{|z| < 1\} \subset E$ is a connected cylinder bounded by $\Gamma_+ \sqcup \Gamma_-$ and maps biholomorphically onto $\{0 < \operatorname{Im} s < 2 H_{\mathrm{branch}}\} / T\mathbb{Z}$.

Since $\iota^* ds = -ds$ and $\iota$ swaps $\Gamma_+$ and $\Gamma_-$, we have $\iota(s) = 2 x_B + 2 i H_{\mathrm{branch}} - s \pmod{\Lambda}$ for some $x_B \in \mathbb{R}$. Its two fixed points in $\mathcal{D}$ are the branch points $B_1 = x_B + i H_{\mathrm{branch}}$ and $B_2 = x_B + \frac{T}{2} + i H_{\mathrm{branch}}$, which are simple zeros of $y(s)$. The two points $O_+ = (0, +\sqrt{P_4(0)})$ and $O_- = (0, -\sqrt{P_4(0)})$ over $z = 0$ are distinct (since $P_4(0) \neq 0$), lie inside $\mathcal{D}$ away from $\{B_1, B_2\}$, and are exchanged by $\iota$. Therefore their coordinates $s_0^\pm := s(O_\pm) \in \{0 < \operatorname{Im} s < 2 H_{\mathrm{branch}}\}$ satisfy
$$s_0^+ + s_0^- \equiv 2 x_B + 2 i H_{\mathrm{branch}} \pmod{\Lambda} \implies \operatorname{Im} s_0^+ + \operatorname{Im} s_0^- = 2 H_{\mathrm{branch}}.$$
Labeling $O_+, O_-$ so that $H_0 := \operatorname{Im} s_0^+ \le \operatorname{Im} s_0^-$, we immediately obtain $0 < H_0 \le H_{\mathrm{branch}}$. If $H_0 < H_{\mathrm{branch}}$, then $\operatorname{Im} s_0^- > H_{\mathrm{branch}} > H_0$, placing us in Case I. If $H_0 = H_{\mathrm{branch}}$, then $\operatorname{Im} s_0^+ = \operatorname{Im} s_0^- = H_{\mathrm{branch}}$, and $s_0^+, s_0^-, B_1, B_2$ are four pairwise distinct points modulo $T\mathbb{Z}$ on $\operatorname{Im} s = H_0$ (Case II).

To verify (2.3) and the residue at $B_j$: at any simple zero $s_0$ of $z(s)$ with $y(s_0) \neq 0$, $\rho(s) = z(s)^{1/2} y(s)^{-1/2} = (s - s_0)^{1/2} \psi(s)$ with $\psi$ holomorphic and $\psi(s_0) \neq 0$, whence $Q(s) = \rho''/\rho = -\frac{1}{4}(s - s_0)^{-2} + O((s - s_0)^{-1})$. At any simple zero $B_j$ of $y(s)$ with $z(B_j) \neq 0$, $\rho(s) = (s - B_j)^{-1/2} \tilde{\psi}(s)$ with $\tilde{\psi}$ holomorphic and $\tilde{\psi}(B_j) \neq 0$, whence $Q(s) = \rho''/\rho = +\frac{3}{4}(s - B_j)^{-2} + O(1)$ (the $O((s - B_j)^{-1})$ residue vanishes because $\rho^4$ is even in $s - B_j$ by $\iota$, though $O((s - B_j)^{-1})$ would already suffice).

Finally, to prove (2.4) in Case II: since $s_0^+ \not\equiv s_0^- \pmod T$, we have $\Delta x / T \in (0, 1)$. Suppose for contradiction that $\Delta x = T/2$, so $s_0^- \equiv s_0^+ + T/2 \pmod{\Lambda}$ and $\overline{s_0^-} \equiv \overline{s_0^+} + T/2 \pmod{\Lambda}$. On the elliptic curve $\mathbb{C}/\Lambda$, the degree-2 meromorphic function $z(s)$ has divisor $(s_0^+) + (s_0^-) - (\overline{s_0^+}) - (\overline{s_0^-})$, which is invariant under $s \mapsto s + T/2$. Hence $z(s + T/2) = \lambda z(s)$ for a constant $\lambda \in \mathbb{C}^\times$ with $\lambda^2 = 1$. Since $z$ is injective on $[0, T)$, $\lambda \neq 1$, so $z(s + T/2) = -z(s)$. Differentiating gives $y(s + T/2) = -y(s)$, hence $e(t(s + T/2)) = y(s + T/2)^2 / z(s + T/2)^2 = e(t(s))$. Since $z(s + T/2) = -z(s) = e^{i(t(s) + \pi)}$, this means $e(t + \pi) = e(t)$ for all $t \in \mathbb{R}$, contradicting $b > 0$. $\square$

### Branch of $g_\nu(s)$ on the Strip $0 \le \operatorname{Im} s \le H_0$

Since $\{0 \le \operatorname{Im} s < H_0\}$ is simply connected and $y(s)$ is holomorphic and zero-free there, $y(s)^{3/2}$ has a unique holomorphic branch on $\{0 \le \operatorname{Im} s < H_0\}$ agreeing with $z(s)^{3/2} e(t(s))^{3/4}$ on $\mathbb{R}$ (where $y(s) = z(s)\sqrt{e(t(s))}$ winds once around $0$ over $[0, T]$, so $y(s + T)^{3/2} = -y(s)^{3/2}$). Because $-\nu - 3/2 \in \mathbb{Z}$ for $\nu \in \mathbb{Z} + \frac{1}{2}$, the function $g_\nu(s) = y(s)^{3/2} z(s)^{-\nu - 3/2}$ is holomorphic on $\{0 \le \operatorname{Im} s < H_0\}$, satisfies $g_\nu(s + T) = -g_\nu(s)$ and $\overline{g_\nu(\bar{s})} = g_{-\nu}(s)$, and extends continuously to $\operatorname{Im} s = H_0$ away from $\{s_0^\pm\}$.

Let $y_+ := y(s_0^+) \in \{\pm \sqrt{c/2} e^{-i\phi/2}\}$ and let $Y_+ := \lim_{s \to s_0^+, \operatorname{Im} s < H_0} y(s)^{3/2} \neq 0$. Since $z'(s) = i y(s)$, near $s_0^+$ we have $z(s) = i y_+ (s - s_0^+) + O((s - s_0^+)^2)$, so
$$g_{+3/2}(s) = \frac{Y_+}{(i y_+)^3} (s - s_0^+)^{-3} + O(|s - s_0^+|^{-2}), \qquad g_{+1/2}(s) = \frac{Y_+}{(i y_+)^2} (s - s_0^+)^{-2} + O(|s - s_0^+|^{-1}), \tag{2.5}$$
while $g_{-1/2}(s) = O(|s - s_0^+|^{-1})$ and $g_{-3/2}(s) = O(1)$.

In Case II, let $y_- := y(s_0^-) = -y_+$ and $Y_- := \lim_{s \to s_0^-, \operatorname{Im} s < H_0} y(s)^{3/2}$. Since $(Y_- / Y_+)^2 = (y_- / y_+)^3 = -1$, there is a sign $\varepsilon_0 \in \{+1, -1\}$ such that $Y_- = i \varepsilon_0 Y_+$. Defining $\eta_0 := -i \varepsilon_0 \in \{\pm i\}$, we have
$$\frac{Y_-}{(i y_-)^3} = \frac{i \varepsilon_0 Y_+}{-(i y_+)^3} = \eta_0 \frac{Y_+}{(i y_+)^3}, \qquad \frac{Y_-}{(i y_-)^2} = \frac{i \varepsilon_0 Y_+}{(i y_+)^2} = -\eta_0 \frac{Y_+}{(i y_+)^2}. \tag{2.6}$$
Notice the crucial **opposite sign** between the $\nu = +3/2$ and $\nu = +1/2$ residues at $s_0^-$ relative to $s_0^+$, caused by $y_- = -y_+$. At the branch points $B_1, B_2$, $y(s) = O(|s - B_j|)$ while $z(B_j) \neq 0$, so $g_\nu(s) = O(|s - B_j|^{3/2})$ is bounded for every $\nu$.

---

## 3. Rigorous Bessel-Matched Complex WKB and Universal Fourier-Tail Asymptotics

Fix $x_{\mathrm{cut}} \in \mathbb{R}$ such that $x_{\mathrm{cut}} + i H_0$ avoids the finite set $\mathcal{P} \subset \{\operatorname{Im} s = H_0\}$ of poles of $Q(s)$ inside $(x_{\mathrm{cut}}, x_{\mathrm{cut}} + T) + i H_0$ ($\mathcal{P} = \{s_0^+\}$ in Case I; $\mathcal{P} = \{s_0^+, s_0^-, B_1, B_2\}$ in Case II). Choose $\delta_0 > 0$ smaller than one-third of the minimum pairwise distance among $\mathcal{P} \cup \{x_{\mathrm{cut}} + i H_0, x_{\mathrm{cut}} + T + i H_0\}$ and smaller than $H_0 / 3$. For $\omega > 2/\delta_0$, let $\Gamma_\omega$ be the indented horizontal contour from $s_L := x_{\mathrm{cut}} + i H_0$ to $s_R := x_{\mathrm{cut}} + T + i H_0$ running along $\operatorname{Im} s = H_0$ except that around each $p \in \mathcal{P}$ it follows the lower semicircle $p + \omega^{-1} e^{i\theta}$ ($\theta$ from $-\pi$ to $0$). Thus $\Gamma_\omega$ lies entirely in $\{0 < \operatorname{Im} s \le H_0\}$ and stays at distance $\ge \omega^{-1}$ from every pole of $Q(s)$.

### 3.1. Exact Local Hankel Model and Grönwall Bound

For $\nu_{\mathrm{B}} \in \{0, 1\}$, set $c_{\nu_{\mathrm{B}}} := \nu_{\mathrm{B}}^2 - \frac{1}{4} \in \{-\frac{1}{4}, +\frac{3}{4}\}$ and define the normalized Hankel solutions of $-h''(\xi) + (c_{\nu_{\mathrm{B}}} \xi^{-2} - 1) h(\xi) = 0$:
$$h_1^{(\nu_{\mathrm{B}})}(\xi) := \sqrt{\frac{\pi}{2}} e^{i(\nu_{\mathrm{B}} \frac{\pi}{2} + \frac{\pi}{4})} \sqrt{\xi}\, H_{\nu_{\mathrm{B}}}^{(1)}(\xi), \qquad h_2^{(\nu_{\mathrm{B}})}(\xi) := \sqrt{\frac{\pi}{2}} e^{-i(\nu_{\mathrm{B}} \frac{\pi}{2} + \frac{\pi}{4})} \sqrt{\xi}\, H_{\nu_{\mathrm{B}}}^{(2)}(\xi). \tag{3.1}$$
By standard Hankel asymptotics and analytic continuation [3, §10.11, §10.17]:
1. $W(h_1^{(\nu_{\mathrm{B}})}, h_2^{(\nu_{\mathrm{B}})}) = h_1^{(\nu_{\mathrm{B}})} (h_2^{(\nu_{\mathrm{B}})})' - (h_1^{(\nu_{\mathrm{B}})})' h_2^{(\nu_{\mathrm{B}})} = -2i$.
2. On the sector $-2\pi < \arg \xi < \pi$ (which contains the entire closed lower half-plane $-\pi \le \arg \xi \le 0$), $h_2^{(\nu_{\mathrm{B}})}(\xi) = e^{-i\xi}(1 + O(|\xi|^{-1}))$ and $(h_2^{(\nu_{\mathrm{B}})})'(\xi) = -i e^{-i\xi}(1 + O(|\xi|^{-1}))$ uniformly as $|\xi| \to \infty$, with **no Stokes jump**.
3. As $\xi \to +\infty$ ($\arg \xi = 0$), $h_1^{(\nu_{\mathrm{B}})}(\xi) = e^{+i\xi}(1 + O(|\xi|^{-1}))$ and $(h_1^{(\nu_{\mathrm{B}})})'(\xi) = i e^{+i\xi}(1 + O(|\xi|^{-1}))$. Continuing clockwise through the lower half-plane to $\xi = r e^{-i\pi}$ ($r > 0$), [3, (10.11.1)–(10.11.5)] yields the exact connection identities
   $$h_1^{(\nu_{\mathrm{B}})}(r e^{-i\pi}) = h_2^{(\nu_{\mathrm{B}})}(r) + \gamma_{\nu_{\mathrm{B}}} h_1^{(\nu_{\mathrm{B}})}(r), \qquad h_2^{(\nu_{\mathrm{B}})}(r e^{-i\pi}) = h_1^{(\nu_{\mathrm{B}})}(r), \qquad \gamma_0 = -2i, \quad \gamma_1 = +2i. \tag{3.2}$$
   (Note that at $\xi = r e^{-i\pi}$, $e^{+i\xi} = e^{-ir} \sim h_2^{(\nu_{\mathrm{B}})}(r)$ and $e^{-i\xi} = e^{+ir} \sim h_1^{(\nu_{\mathrm{B}})}(r)$, so $h_1^{(\nu_{\mathrm{B}})}(\xi) = e^{+i\xi}(1 + O(|\xi|^{-1})) + \gamma_{\nu_{\mathrm{B}}} e^{-i\xi}(1 + O(|\xi|^{-1}))$.)
4. On the local contour $\Gamma_{\mathrm{loc}}(\omega) := [-\omega\delta_0, -1] \cup \{e^{i\theta} : -\pi \le \theta \le 0\} \cup [1, \omega\delta_0]$, we have $|\xi| \ge 1$ and $|\operatorname{Im} \xi| \le 1$, so $|h_j^{(\nu_{\mathrm{B}})}(\xi)|, |(h_j^{(\nu_{\mathrm{B}})})'(\xi)| \le C_1$ uniformly in $\xi \in \Gamma_{\mathrm{loc}}(\omega)$ and $\omega$.

**Lemma 3.1 (Local Bessel Scattering and Uniform Approximation).**
Let $p \in \mathcal{P}$ have order $\nu_{\mathrm{B}} \in \{0, 1\}$, so $Q(p + \zeta) = c_{\nu_{\mathrm{B}}} \zeta^{-2} + q_{-1} \zeta^{-1} + R(\zeta)$ with $R$ holomorphic on $|\zeta| \le 2\delta_0$. Let $v(s)$ solve $-v'' + Q(s) v = \omega^2 v$, and define $(A(s), B(s))$ at $s = p \pm \delta_0$ via
$$v(s) = e^{-H_0 \omega}\big(A(s) e^{i\omega \operatorname{Re} s} + B(s) e^{-i\omega \operatorname{Re} s}\big), \qquad v'(s) = i\omega e^{-H_0 \omega}\big(A(s) e^{i\omega \operatorname{Re} s} - B(s) e^{-i\omega \operatorname{Re} s}\big). \tag{3.3}$$
Write $A_+ := A(p + \delta_0)$, $B_+ := B(p + \delta_0)$, $A_- := A(p - \delta_0)$, $B_- := B(p - \delta_0)$, and set $\tilde{v}(\xi) := v(p + \xi/\omega)$ for $\xi \in \Gamma_{\mathrm{loc}}(\omega)$. Then with $\tilde{v}_{\mathrm{mod}}(\xi) := e^{-H_0 \omega}\big(A_+ e^{i\omega \operatorname{Re} p} h_1^{(\nu_{\mathrm{B}})}(\xi) + B_+ e^{-i\omega \operatorname{Re} p} h_2^{(\nu_{\mathrm{B}})}(\xi)\big)$,
$$\sup_{\xi \in \Gamma_{\mathrm{loc}}(\omega)} \Big(|\tilde{v}(\xi) - \tilde{v}_{\mathrm{mod}}(\xi)| + |\tilde{v}'(\xi) - \tilde{v}_{\mathrm{mod}}'(\xi)|\Big) \le C \frac{\log \omega}{\omega} e^{-H_0 \omega} (|A_+| + |B_+|), \tag{3.4}$$
and at the left exit $s = p - \delta_0$,
$$A_- = A_+ + O\!\left(\frac{\log \omega}{\omega}(|A_+| + |B_+|)\right), \qquad B_- = B_+ + \gamma_{\nu_{\mathrm{B}}} e^{2 i \omega \operatorname{Re} p} A_+ + O\!\left(\frac{\log \omega}{\omega}(|A_+| + |B_+|)\right). \tag{3.5}$$

*Proof.* In the variable $\xi = \omega(s - p)$, $\tilde{v}$ obeys $-\tilde{v}'' + (c_{\nu_{\mathrm{B}}} \xi^{-2} - 1)\tilde{v} = -V_\omega(\xi) \tilde{v}$ where $V_\omega(\xi) := \frac{q_{-1}}{\omega \xi} + \frac{R(\xi/\omega)}{\omega^2}$. Matching $\tilde{v}$ and $\tilde{v}'$ at $\xi_R := +\omega\delta_0$ to a linear combination $\tilde{v}_0(\xi) = \alpha_1 h_1^{(\nu_{\mathrm{B}})}(\xi) + \alpha_2 h_2^{(\nu_{\mathrm{B}})}(\xi)$, the $O(\omega^{-1})$ asymptotics of $h_{1,2}^{(\nu_{\mathrm{B}})}(\omega\delta_0)$ give $|\tilde{v}_0(\xi) - \tilde{v}_{\mathrm{mod}}(\xi)| + |\tilde{v}_0'(\xi) - \tilde{v}_{\mathrm{mod}}'(\xi)| \le C \omega^{-1} e^{-H_0 \omega}(|A_+| + |B_+|)$ on $\Gamma_{\mathrm{loc}}(\omega)$. By variation of parameters with $W(h_1^{(\nu_{\mathrm{B}})}, h_2^{(\nu_{\mathrm{B}})}) = -2i$,
$$\tilde{v}(\xi) = \tilde{v}_0(\xi) + \frac{1}{2i} \int_{\xi_R}^{\xi} \Big(h_1^{(\nu_{\mathrm{B}})}(\xi) h_2^{(\nu_{\mathrm{B}})}(\tau) - h_2^{(\nu_{\mathrm{B}})}(\xi) h_1^{(\nu_{\mathrm{B}})}(\tau)\Big) V_\omega(\tau) \tilde{v}(\tau)\,d\tau$$
along $\Gamma_{\mathrm{loc}}(\omega)$ (traversed from $\xi_R$ to $\xi$). Since $|h_j^{(\nu_{\mathrm{B}})}|, |(h_j^{(\nu_{\mathrm{B}})})'| \le C_1$ on $\Gamma_{\mathrm{loc}}(\omega)$ and
$$\int_{\Gamma_{\mathrm{loc}}(\omega)} |V_\omega(\tau)|\,|d\tau| \le \frac{|q_{-1}|}{\omega}\big(2\log(\omega\delta_0) + \pi\big) + \frac{\|R\|_\infty}{\omega^2}(2\omega\delta_0 + \pi) \le C_2 \frac{\log \omega}{\omega},$$
Grönwall's inequality immediately yields $|\tilde{v}(\xi) - \tilde{v}_0(\xi)| \le C_3 \frac{\log\omega}{\omega} \sup |\tilde{v}_0|$, and substituting into the differentiated variation-of-parameters formula yields the same bound for $|\tilde{v}'(\xi) - \tilde{v}_0'(\xi)|$, proving (3.4). Evaluating (3.4) at $\xi = -\omega\delta_0 = (\omega\delta_0) e^{-i\pi}$ and applying (3.2) yields (3.5). $\square$

### 3.2. Global WKB Solution $\psi_+$, Exact Wronskian Reflection Bound, and Contour Shift

Define $\psi_+(s; \omega)$ as the unique solution of $-v'' + Q(s) v = \omega^2 v$ with initial data at $s_R = x_{\mathrm{cut}} + T + i H_0$:
$$\psi_+(s_R) = e^{i\omega s_R}, \qquad \psi_+'(s_R) = i\omega e^{i\omega s_R} \qquad (\text{so } A(s_R) = 1, \; B(s_R) = 0). \tag{3.6}$$
Set $\psi_-(s; \omega) := \overline{\psi_+(\bar{s}; \omega)}$ (which also solves $-v'' + Q(s) v = \omega^2 v$ since $Q(\bar{s}) = \overline{Q(s)}$).

**Lemma 3.2 (Global Bounds and Exponentially Small Period Defect).**
For all sufficiently large antiperiodic eigenvalues $\lambda = \omega^2 \in \{\lambda_n^-, \lambda_n^+\}$:
1. Along the indented contour $\Gamma_\omega$, $A(s) = 1 + O(\frac{\log\omega}{\omega})$ and $B(s) = O(1)$ on all horizontal segments outside the $\delta_0$-disks, and $|\psi_+(s)| \le C e^{-H_0 \omega}$ uniformly for $s \in \Gamma_\omega$.
2. On the real interval $[x_{\mathrm{cut}}, x_{\mathrm{cut}} + T]$, $\psi_+(x) = e^{i\omega x}(1 + O(\omega^{-1}))$ and $\psi_+'(x) = i\omega e^{i\omega x}(1 + O(\omega^{-1}))$, so $W(\psi_-, \psi_+) = 2 i \omega (1 + O(\omega^{-1}))$.
3. Every real-valued $T$-antiperiodic eigenfunction $v$ at $\lambda = \omega^2$ with $\|v\|_{L^2(0, T)} = \sqrt{2\pi}/\omega$ has the exact representation $v(s) = c_+ \psi_+(s) + \overline{c_+} \psi_-(s)$ with $|c_+| = \frac{\sqrt{\pi}}{\sqrt{T}\,\omega}(1 + O(\omega^{-1}))$.
4. The period defect satisfies the exact identity
   $$\psi_+(s) + \psi_+(s + T) = \alpha_1 \psi_+(s) + \beta_1 \psi_-(s), \qquad |\alpha_1| = |\beta_1| = O(e^{-2 H_0 \omega}), \tag{3.7}$$
   and consequently
   $$\left|\int_{x_{\mathrm{cut}}}^{x_{\mathrm{cut}} + i H_0} g_\nu(s)\big(\psi_+(s) + \psi_+(s + T)\big)\,ds\right| = O\!\left(\frac{e^{-H_0 \omega}}{\omega}\right) \qquad (\nu \in \{\pm\tfrac{3}{2}, \pm\tfrac{1}{2}\}). \tag{3.8}$$

*Proof.*
(1) On each horizontal segment of $\Gamma_\omega$ outside the $\delta_0$-disks, $\operatorname{Im} s = H_0$ is constant and $|Q(s)| \le M_0$, so the variation-of-parameters amplitudes $(A, B)$ in (3.3) satisfy $A' = \frac{Q}{2i\omega}(A + B e^{-2i\omega x})$ and $B' = -\frac{Q}{2i\omega}(A e^{2i\omega x} + B)$. By Grönwall's inequality, $(A, B)$ changes by $O(\omega^{-1}(|A| + |B|))$ across each horizontal segment. Composing these horizontal transfers with the lower-triangular scattering maps (3.5) across the finitely many poles in $\mathcal{P}$ (starting from $A(s_R) = 1, B(s_R) = 0$) gives $A(s) = 1 + O(\frac{\log\omega}{\omega})$ and $B(s) = O(1)$ on every outer horizontal segment, in particular at $s_L$: $A(s_L) = 1 + O(\frac{\log\omega}{\omega})$ and $B(s_L) = O(1)$. Together with (3.4), this yields $|\psi_+(s)| \le C e^{-H_0 \omega}$ everywhere on $\Gamma_\omega$.

(2) Write $\psi_+(s) = a(s) e^{i\omega s} + b(s) e^{-i\omega s}$, $\psi_+'(s) = i\omega(a(s) e^{i\omega s} - b(s) e^{-i\omega s})$ along the right vertical segment $s = x_R + i(H_0 - u)$ for $u \in [0, H_0]$ ($x_R := x_{\mathrm{cut}} + T$), where $Q$ is uniformly bounded. Putting $\tilde{b}(u) := e^{2\omega(H_0 - u)} b(x_R + i(H_0 - u))$ gives $\tilde{b}(0) = 0$, $a(0) = 1$, and
$$\frac{da}{du} = -\frac{Q}{2\omega}\big(a + \tilde{b} e^{-2 i \omega x_R}\big), \qquad \frac{d\tilde{b}}{du} = -2\omega \tilde{b} + \frac{Q}{2\omega}\big(a e^{2 i \omega x_R} + \tilde{b}\big).$$
Integrating the $\tilde{b}$ equation with the damping factor $e^{-2\omega(u - u')}$ gives $|\tilde{b}(u)| \le \frac{\|Q\|_\infty}{4\omega^2} \sup_{[0, u]}(|a| + |\tilde{b}|)$, hence $|\tilde{b}(u)| \le C \omega^{-2}$ and $|a(u) - 1| \le C \omega^{-1}$ uniformly on $u \in [0, H_0]$. In particular, at $u = H_0$ ($s = x_R \in \mathbb{R}$), $\psi_+(x_R) = e^{i\omega x_R}(1 + O(\omega^{-1}))$ and $\psi_+'(x_R) = i\omega e^{i\omega x_R}(1 + O(\omega^{-1}))$. Integrating the real-axis Volterra equation backward across $[x_{\mathrm{cut}}, x_R]$ preserves this estimate uniformly on $[x_{\mathrm{cut}}, x_R]$, and evaluating $W(\psi_-, \psi_+)$ at $x_R$ gives $W(\psi_-, \psi_+) = 2 i \omega (1 + O(\omega^{-1}))$.

(3) Since $W(\psi_-, \psi_+) \neq 0$, every real solution has the form $v = c_+ \psi_+ + \overline{c_+} \psi_-$. Integrating $|v(x)|^2$ over $[x_{\mathrm{cut}}, x_{\mathrm{cut}} + T]$ and using $\int_{x_{\mathrm{cut}}}^{x_{\mathrm{cut}}+T} e^{\pm 2 i \omega x}\,dx = O(\omega^{-1})$ yields $\|v\|_{L^2(0, T)}^2 = 2 T |c_+|^2 (1 + O(\omega^{-1}))$, whence $|c_+| = \frac{\sqrt{\pi}}{\sqrt{T}\,\omega}(1 + O(\omega^{-1}))$.

(4) Since $Q(s + T) = Q(s)$, $\psi_+(\cdot + T)$ solves the same ODE, so $\psi_+(s) + \psi_+(s + T) = \alpha_1 \psi_+(s) + \beta_1 \psi_-(s)$ for constants $\alpha_1, \beta_1 \in \mathbb{C}$, with $\beta_1 = W(\psi_+(\cdot + T), \psi_+) / W(\psi_-, \psi_+)$. Because $W(\psi_+(\cdot + T), \psi_+)$ is constant in $s$, we evaluate it at $s = s_L$ (where $s_L + T = s_R$):
- By (3.6), $\psi_+(s_L + T) = e^{i\omega T} e^{i\omega s_L}$ and $\psi_+'(s_L + T) = i\omega e^{i\omega T} e^{i\omega s_L}$.
- By (3.3), $\psi_+(s_L) = A(s_L) e^{i\omega s_L} + b_L e^{-i\omega s_L}$ and $\psi_+'(s_L) = i\omega(A(s_L) e^{i\omega s_L} - b_L e^{-i\omega s_L})$, where $b_L := e^{-2 H_0 \omega} B(s_L) = O(e^{-2 H_0 \omega})$ by part (1).

Computing the Wronskian at $s_L$, the $A(s_L) e^{2 i \omega s_L}$ terms cancel identically, leaving
$$W\big(\psi_+(\cdot + T), \, \psi_+\big) = -2 i \omega \, e^{i\omega T} b_L = O\big(\omega e^{-2 H_0 \omega}\big) \implies \beta_1 = \frac{W(\psi_+(\cdot + T), \psi_+)}{W(\psi_-, \psi_+)} = O(e^{-2 H_0 \omega}).$$
By conjugation, $\psi_-(s) + \psi_-(s + T) = \overline{\beta_1} \psi_+(s) + \overline{\alpha_1} \psi_-(s)$. Since $v(s) + v(s + T) = 0$ identically, the coefficient of $\psi_+$ vanishes: $c_+ \alpha_1 + \overline{c_+} \overline{\beta_1} = 0$, so $|\alpha_1| = |\beta_1| = O(e^{-2 H_0 \omega})$, proving (3.7). Finally, on the vertical segment $s = x_{\mathrm{cut}} + i y$ ($0 \le y \le H_0$), $|Q(s)|$ and $|g_\nu(s)|$ are uniformly bounded, $|\psi_+(x_{\mathrm{cut}} + iy)| \le C e^{-\omega y}$ (by the same downward estimate on the left edge from $s_L$, where $|A(s_L)|, |B(s_L)| = O(1)$), and $|\psi_-(x_{\mathrm{cut}} + iy)| \le C e^{+\omega y}$ (by Grönwall upward from $y = 0$, where $|\psi_-(x_{\mathrm{cut}})| = O(1)$, $|\psi_-'(x_{\mathrm{cut}})| = O(\omega)$). Substituting into (3.7) yields
$$\left|\int_{x_{\mathrm{cut}}}^{x_{\mathrm{cut}} + i H_0} g_\nu(s)\big(\psi_+(s) + \psi_+(s + T)\big)\,ds\right| \le C e^{-2 H_0 \omega} \int_0^{H_0} \big(e^{-\omega y} + e^{+\omega y}\big)\,dy = O\!\left(\frac{e^{-H_0 \omega}}{\omega}\right). \qquad \square$$

### 3.3. Closed-Form Evaluation of the Hankel Pole Integrals

Define the infinite indented contour $\Gamma_\infty := (-\infty, -1] \cup \{e^{i\theta} : -\pi \le \theta \le 0\} \cup [1, +\infty)$ (traversed left to right).

**Lemma 3.3 (Exact Fubini–Beta Evaluation).**
For $p \in \{2, 3\}$,
$$\int_{\Gamma_\infty} \xi^{-p} h_2^{(0)}(\xi)\,d\xi = 0, \qquad \int_{\Gamma_\infty} \xi^{-p} h_1^{(0)}(\xi)\,d\xi = \sqrt{\frac{\pi}{2}} e^{i\pi/4} J_p, \tag{3.9}$$
where
$$J_p := \frac{2\sqrt{\pi}\, i \cdot i^{p - 3/2}}{\Gamma(p - \tfrac{1}{2})} \frac{\Gamma\!\left(\frac{2p - 1}{4}\right)}{\Gamma\!\left(\frac{2p + 1}{4}\right)} \neq 0, \qquad \frac{J_2}{J_3} = -18 i \left(\frac{\Gamma(3/4)}{\Gamma(1/4)}\right)^2. \tag{3.10}$$

*Proof.* On $\operatorname{Im} \xi \le 0$, $h_2^{(0)}(\xi) = e^{-i\xi}(1 + O(|\xi|^{-1}))$ is holomorphic and decays exponentially as $\operatorname{Im} \xi \to -\infty$, while $|\xi^{-p}| = O(|\xi|^{-2})$. Closing $\Gamma_\infty$ in the lower half-plane by Cauchy's theorem gives $\int_{\Gamma_\infty} \xi^{-p} h_2^{(0)}(\xi)\,d\xi = 0$. Consequently, since $H_0^{(1)} + H_0^{(2)} = 2 J_0$,
$$\int_{\Gamma_\infty} \xi^{-p} h_1^{(0)}(\xi)\,d\xi = \sqrt{\frac{\pi}{2}} e^{i\pi/4} \int_{\Gamma_\infty} \xi^{-p + 1/2} H_0^{(1)}(\xi)\,d\xi = \sqrt{\frac{\pi}{2}} e^{i\pi/4} \cdot 2 \int_{\Gamma_\infty} \xi^{-p + 1/2} J_0(\xi)\,d\xi.$$
Insert the Bessel integral $J_0(\xi) = \frac{1}{\pi} \int_{-1}^1 \frac{e^{i\xi u}}{\sqrt{1 - u^2}}\,du$. On $\Gamma_\infty$, $\operatorname{Im} \xi \in [-1, 0]$, so $|e^{i\xi u}| \le e$ uniformly for $u \in [-1, 1]$, while $|\xi|^{-p + 1/2} \in L^1(\Gamma_\infty)$ for $p \in \{2, 3\}$ (since $-p + 1/2 \le -3/2 < -1$). By Fubini's theorem we may interchange the integrals:
- For $u \in [-1, 0]$, $e^{i\xi u}$ is bounded and decays in the lower half-plane, so closing $\Gamma_\infty$ below yields $\int_{\Gamma_\infty} \xi^{-p+1/2} e^{i\xi u}\,d\xi = 0$.
- For $u \in (0, 1]$, deforming $\Gamma_\infty$ around the upper branch cut $[0, +i\infty)$ (Hankel's Gamma representation, with $\arg \xi \in [-\pi, 0]$ on $\Gamma_\infty$ and $p - 1/2 > 0$) gives $\int_{\Gamma_\infty} \xi^{-p + 1/2} e^{i\xi u}\,d\xi = \frac{2\pi i (i u)^{p - 3/2}}{\Gamma(p - 1/2)}$.

Integrating over $u \in (0, 1]$ with $t = u^2$ yields the Beta integral
$$2 \int_{\Gamma_\infty} \xi^{-p+1/2} J_0(\xi)\,d\xi = \frac{4 i \cdot i^{p-3/2}}{\Gamma(p - \tfrac{1}{2})} \int_0^1 \frac{u^{p - 3/2}}{\sqrt{1 - u^2}}\,du = \frac{2\sqrt{\pi}\, i \cdot i^{p-3/2}}{\Gamma(p - \tfrac{1}{2})} \frac{\Gamma\!\left(\frac{2p-1}{4}\right)}{\Gamma\!\left(\frac{2p+1}{4}\right)} = J_p.$$
Substituting $\Gamma(3/2) = \frac{\sqrt{\pi}}{2}$, $\Gamma(5/2) = \frac{3\sqrt{\pi}}{4}$, $\Gamma(5/4) = \frac{1}{4}\Gamma(1/4)$, and $\Gamma(7/4) = \frac{3}{4}\Gamma(3/4)$ gives $J_3 = \frac{8 i \cdot i^{3/2}}{9} \frac{\Gamma(1/4)}{\Gamma(3/4)}$ and $J_2 = 16 i \cdot i^{1/2} \frac{\Gamma(3/4)}{\Gamma(1/4)}$, whence $J_2 / J_3 = -18 i (\Gamma(3/4)/\Gamma(1/4))^2$. $\square$

### 3.4. Asymptotic Fourier Tail of the 2D Antiperiodic Eigenspace $V_n$

For each sufficiently large odd integer $n = 2m + 1$, let $V_n \subset L^2_{\mathrm{anti}}(\mathbb{T})$ be the two-dimensional spectral subspace spanned by two real-valued orthonormal eigenfunctions $u_n^{(1)}, u_n^{(2)}$ of $J$ at eigenvalues $\lambda_n^- \le \lambda_n^+$ (with $\omega_n := \sqrt{\lambda_n^-} = \frac{n\pi}{T} + O(n^{-1})$). Define the oscillatory factors:
- In **Case I**: $A_n := 1$, $B_n := 1$.
- In **Case II**: $A_n := e^{i\omega_n x_0^+} + \eta_0 e^{i\omega_n x_0^-}$, $B_n := e^{i\omega_n x_0^+} - \eta_0 e^{i\omega_n x_0^-}$, where $\eta_0 \in \{\pm i\}$ from (2.6).

Also define the universal nonzero constant
$$\kappa_1 := \frac{1}{3} (i y_+) \frac{J_2}{J_3} = \pm 3\sqrt{2}\left(\frac{\Gamma(3/4)}{\Gamma(1/4)}\right)^2 \sqrt{c}\, e^{-i\phi/2}, \qquad |\kappa_1| = 3\sqrt{2}\left(\frac{\Gamma(3/4)}{\Gamma(1/4)}\right)^2 \sqrt{c} > 0. \tag{3.11}$$

**Theorem 3.4 (High-Frequency Fourier Tail on $V_n$).**
1. In Case I, set $\mathcal{N}_A = \mathcal{N}_{AB} := \{2m + 1 : m \ge m_0\}$. In Case II, there exist constants $c_1, c_2 > 0$ such that:
   - $\mathcal{N}_A := \{n = 2m+1 \ge n_0 : |A_n| \ge c_1\}$ contains at least one index in every pair $\{n, n+2\}$;
   - $\mathcal{N}_{AB} := \{n = 2m+1 \ge n_0 : |A_n| \ge c_2 \text{ and } |B_n| \ge c_2\}$ contains at least one index in every triple $\{n, n+2, n+4\}$;
   - and $\mathcal{N}_B := \{n = 2m+1 \ge n_0 : |B_n| \ge c_1\}$ contains at least one index in every pair $\{n, n+2\}$.
2. For every $n \in \mathcal{N}_A$, the unique (up to unit phase) unit vector $v_n^+ \in V_n$ with $v_n^+(-3/2) = 0$ satisfies
   $$|v_n^+(+3/2)| \asymp \omega_n e^{-H_0 \omega_n}, \qquad \omega_n \frac{v_n^+(+1/2)}{v_n^+(+3/2)} = \kappa_1 \frac{B_n}{A_n} + O\!\left(\frac{\log \omega_n}{\omega_n}\right), \qquad \frac{v_n^+(-1/2)}{v_n^+(+3/2)} = O\!\left(\frac{\log \omega_n}{\omega_n^2}\right), \tag{3.12}$$
   and its conjugate $v_n^- := \mathcal{C} v_n^+ \in V_n$ has $v_n^-(+3/2) = 0$ and $v_n^-(\nu) = \overline{v_n^+(-\nu)}$.
3. Moreover, for all sufficiently large odd $n$, $\|P_{V_n} e_\nu\| = O(\omega_n e^{-H_0 \omega_n})$ for every $\nu \in \{\pm 3/2, \pm 1/2\}$, and for every $n \in \mathcal{N}_B$ there is a unit vector $w_n^+ \in V_n$ satisfying $|w_n^+(+1/2)| \asymp e^{-H_0 \omega_n}$ and $|w_n^+(-1/2)| = O(\frac{\log\omega_n}{\omega_n} e^{-H_0 \omega_n})$ (with conjugate $w_n^- := \mathcal{C} w_n^+ \in V_n$ satisfying $|w_n^-(-1/2)| \asymp e^{-H_0 \omega_n}$ and $|w_n^-(+1/2)| = O(\frac{\log\omega_n}{\omega_n} e^{-H_0 \omega_n})$).

*Proof.*
**Step 1 (Asymptotics of $I_\nu^+(\omega) := \frac{1}{2\pi} \int_{x_{\mathrm{cut}}}^{x_{\mathrm{cut}} + T} g_\nu(s) \psi_+(s; \omega)\,ds$).**
Since $g_\nu(s) \psi_+(s)$ is holomorphic on $\{0 \le \operatorname{Im} s < H_0\}$ and $g_\nu(s + T) = -g_\nu(s)$, Cauchy's theorem shifts the integration path from $[x_{\mathrm{cut}}, x_{\mathrm{cut}} + T]$ up to $\Gamma_\omega$:
$$I_\nu^+(\omega) = \frac{1}{2\pi} \int_{\Gamma_\omega} g_\nu(s) \psi_+(s)\,ds + \frac{1}{2\pi} \int_{x_{\mathrm{cut}}}^{x_{\mathrm{cut}} + i H_0} g_\nu(s)\big(\psi_+(s) + \psi_+(s + T)\big)\,ds.$$
By (3.8), the vertical boundary integral is $O(\omega^{-1} e^{-H_0 \omega})$. On all horizontal segments of $\Gamma_\omega$ outside the $\delta_0$-disks around $\mathcal{P}$, and on the $\delta_0$-disks around $B_1, B_2$ (where $g_\nu(s) = O(|s - B_j|^{3/2})$ is bounded), Lemma 3.2(1) gives $|\int g_\nu \psi_+ \,ds| = O(e^{-H_0 \omega})$.

It remains to evaluate the integral over each local contour $\Gamma_{\mathrm{loc}}(s_*)$ for $s_* \in \{s_0^+\}$ (Case I) or $s_* \in \{s_0^+, s_0^-\}$ (Case II). Put $s = s_* + \xi/\omega$ ($\xi \in \Gamma_{\mathrm{loc}}(\omega)$). By Lemma 3.1 and Lemma 3.2(1), $A_+ = 1 + O(\frac{\log\omega}{\omega})$, $B_+ = O(1)$, and $\psi_+(s_* + \xi/\omega) = e^{-H_0\omega}(A_+ e^{i\omega x_*} h_1^{(0)}(\xi) + B_+ e^{-i\omega x_*} h_2^{(0)}(\xi)) + O(\frac{\log\omega}{\omega} e^{-H_0\omega})$ uniformly on $\Gamma_{\mathrm{loc}}(\omega)$ (where $x_* := \operatorname{Re} s_*$).
- For $\nu = +3/2$: using (2.5)–(2.6), $g_{+3/2}(s) = c_3(s_*) (s - s_*)^{-3} + O(|s - s_*|^{-2})$. Substituting $s - s_* = \xi/\omega$ ($ds = \omega^{-1} d\xi$) and Lemma 3.3 (noting the tail $\int_{\Gamma_\infty \setminus \Gamma_{\mathrm{loc}}(\omega)} |\xi|^{-3} |d\xi| = O(\omega^{-2})$):
  - the $h_1^{(0)}$ term gives $c_3(s_*) \omega^2 e^{-H_0 \omega} e^{i\omega x_*} \sqrt{\frac{\pi}{2}} e^{i\pi/4} J_3 \big(1 + O(\frac{\log\omega}{\omega})\big)$;
  - the $h_2^{(0)}$ term gives $O(\omega^2 e^{-H_0 \omega} \cdot \omega^{-2}) = O(e^{-H_0 \omega})$ because $\int_{\Gamma_\infty} \xi^{-3} h_2^{(0)} = 0$;
  - the Grönwall error $O(\frac{\log\omega}{\omega} e^{-H_0\omega})$ integrated against $\omega^2 |\xi|^{-3} |d\xi|$ gives $O(\omega \log\omega \, e^{-H_0\omega})$;
  - the $O(|s - s_*|^{-2})$ Taylor remainder gives $O(\omega e^{-H_0 \omega})$.
- For $\nu = +1/2$: similarly, $g_{+1/2}(s) = c_2(s_*)(s - s_*)^{-2} + O(|s - s_*|^{-1})$, with tail $\int_{\Gamma_\infty \setminus \Gamma_{\mathrm{loc}}(\omega)} |\xi|^{-2} |d\xi| = O(\omega^{-1})$:
  - the $h_1^{(0)}$ term gives $c_2(s_*) \omega e^{-H_0 \omega} e^{i\omega x_*} \sqrt{\frac{\pi}{2}} e^{i\pi/4} J_2 \big(1 + O(\frac{\log\omega}{\omega})\big)$;
  - the $h_2^{(0)}$ term gives $O(\omega e^{-H_0 \omega} \cdot \omega^{-1}) = O(e^{-H_0 \omega})$;
  - the Grönwall error and $O(|s - s_*|^{-1})$ Taylor remainder give $O(\log\omega \, e^{-H_0\omega})$.
- For $\nu = -1/2$: $g_{-1/2}(s) = O(|s - s_*|^{-1})$, so $\int_{\Gamma_{\mathrm{loc}}} |g_{-1/2} \psi_+|\,|ds| = O(\log\omega \, e^{-H_0\omega})$.
- For $\nu = -3/2$: $g_{-3/2}(s) = O(1)$, so $\int_{\Gamma_{\mathrm{loc}}} |g_{-3/2} \psi_+|\,|ds| = O(e^{-H_0\omega})$.

Summing over $s_* \in \{s_0^+\}$ (Case I) or $\{s_0^+, s_0^-\}$ (Case II) using (2.5)–(2.6), with $\mathcal{C}_3 := \frac{1}{2\pi} \frac{Y_+}{(i y_+)^3} \sqrt{\frac{\pi}{2}} e^{i\pi/4} J_3 \neq 0$ and $\mathcal{C}_2 := \frac{1}{2\pi} \frac{Y_+}{(i y_+)^2} \sqrt{\frac{\pi}{2}} e^{i\pi/4} J_2 = 3 \kappa_1 \mathcal{C}_3 \neq 0$ (and absorbing $e^{i\omega x_0^+}$ into $\mathcal{C}_3, \mathcal{C}_2$ in Case I, or leaving $e^{i\omega x_0^+}$ inside $A_n, B_n$ in Case II), we obtain
$$\begin{aligned}
I_{+3/2}^+(\omega) &= \mathcal{C}_3 A_n(\omega) \, \omega^2 e^{-H_0 \omega} + O(\omega \log\omega \, e^{-H_0 \omega}), \\
I_{+1/2}^+(\omega) &= 3 \kappa_1 \mathcal{C}_3 B_n(\omega) \, \omega e^{-H_0 \omega} + O(\log\omega \, e^{-H_0 \omega}), \\
I_{-1/2}^+(\omega) &= O(\log\omega \, e^{-H_0 \omega}), \qquad I_{-3/2}^+(\omega) = O(e^{-H_0 \omega}).
\end{aligned} \tag{3.13}$$
Since $\omega_n^+ - \omega_n^- = O(n^{-K})$, $A_n(\omega_n^+) = A_n(\omega_n^-) + O(n^{-K})$, $B_n(\omega_n^+) = B_n(\omega_n^-) + O(n^{-K})$, and $e^{-H_0 \omega_n^+} = e^{-H_0 \omega_n^-}(1 + O(n^{-K}))$.

**Step 2 (Construction of $v_n^+$ in $V_n$).**
By Lemma 3.2(3) and $\overline{g_\nu(\bar{s})} = g_{-\nu}(s)$, each real orthonormal eigenfunction $u_n^{(j)}$ ($j = 1, 2$) has Fourier coefficients
$$u_n^{(j)}(\nu) = |\nu| \Big(c_+^{(j)} I_\nu^+(\omega_n^{(j)}) + \overline{c_+^{(j)}} \, \overline{I_{-\nu}^+(\omega_n^{(j)})}\Big), \qquad c_+^{(j)} = \frac{\sqrt{\pi}}{\sqrt{T}\,\omega_n} e^{i\theta_j}\big(1 + O(\omega_n^{-1})\big). \tag{3.14}$$
Because $u_n^{(1)} \perp u_n^{(2)}$ in $L^2_{\mathrm{anti}}(\mathbb{T})$, (1.6) gives $0 = \langle v_n^{(1)}, v_n^{(2)} \rangle_{L^2(0, T)} = \frac{2\pi}{\omega_n^2} \cos(\theta_1 - \theta_2) + O(\omega_n^{-3})$, so $|\sin(\theta_1 - \theta_2)| = 1 + O(\omega_n^{-2})$. By (3.13)–(3.14), $\|P_{V_n} e_\nu\| = \sqrt{|u_n^{(1)}(\nu)|^2 + |u_n^{(2)}(\nu)|^2} = O(\omega_n e^{-H_0 \omega_n})$. Setting $w_n^+ := \frac{1}{\sqrt{2}}(e^{-i\theta_2} u_n^{(1)} - e^{-i\theta_1} u_n^{(2)}) \in V_n$ (unit norm since $u_n^{(1)} \perp u_n^{(2)}$), the $\overline{c_+^{(j)}}$ combination in $w_n^+$ equals $\frac{\sqrt{\pi}}{\sqrt{2T}\,\omega_n} O(\omega_n^{-1})$ while the $c_+^{(j)}$ combination equals $\frac{\sqrt{2\pi}}{\sqrt{T}\,\omega_n} i\sin(\theta_1 - \theta_2)(1 + O(\omega_n^{-1}))$; hence by (3.13), $|w_n^+(+1/2)| \asymp |B_n| e^{-H_0 \omega_n}$ and $|w_n^+(-1/2)| = O(\frac{\log\omega_n}{\omega_n} e^{-H_0 \omega_n})$, proving part (3).

Now let $n \in \mathcal{N}_A$ (so $|A_n| \ge c_1 > 0$). By (3.13)–(3.14),
$$u_n^{(j)}(-3/2) = \frac{3}{2} \frac{\sqrt{\pi}}{\sqrt{T}} \overline{\mathcal{C}_3 A_n} \, e^{-i\theta_j} \, \omega_n e^{-H_0 \omega_n} \left(1 + O\!\left(\frac{\log\omega_n}{\omega_n}\right)\right) \neq 0.$$
Define the unit vector
$$v_n^+ := \frac{u_n^{(2)}(-3/2)\, u_n^{(1)} - u_n^{(1)}(-3/2)\, u_n^{(2)}}{\sqrt{|u_n^{(2)}(-3/2)|^2 + |u_n^{(1)}(-3/2)|^2}} \in V_n.$$
By construction, $v_n^+(-3/2) = 0$. Dividing numerator and denominator by $\frac{3}{2}\frac{\sqrt{\pi}}{\sqrt{T}} \overline{\mathcal{C}_3 A_n} \omega_n e^{-H_0\omega_n}$ yields
$$v_n^+ = \frac{1}{\sqrt{2}}\left(e^{-i\theta_2} u_n^{(1)} - e^{-i\theta_1} u_n^{(2)}\right) + O\!\left(\frac{\log\omega_n}{\omega_n}\right) u_n^{(1)} + O\!\left(\frac{\log\omega_n}{\omega_n}\right) u_n^{(2)},$$
where the coefficients of $u_n^{(1)}, u_n^{(2)}$ cancel the leading $\overline{c_+^{(j)}}$ combination to relative accuracy $O(\frac{\log\omega_n}{\omega_n})$ while giving $\frac{1}{\sqrt{2}}(e^{i(\theta_1-\theta_2)} - e^{i(\theta_2-\theta_1)}) = \sqrt{2}\, i \sin(\theta_1 - \theta_2)$ (modulus $\sqrt{2} + O(\omega_n^{-2})$) on the $c_+^{(j)}$ combination. Evaluating $v_n^+(\nu)$ for $\nu = +3/2, +1/2, -1/2$ via (3.13)–(3.14):
- $v_n^+(+3/2) = \frac{3}{2} \frac{\sqrt{2\pi}}{\sqrt{T}} i \sin(\theta_1 - \theta_2) \mathcal{C}_3 A_n \, \omega_n e^{-H_0 \omega_n} + O(\log\omega_n \, e^{-H_0 \omega_n})$;
- $v_n^+(+1/2) = \frac{1}{2} \frac{\sqrt{2\pi}}{\sqrt{T}} i \sin(\theta_1 - \theta_2) (3\kappa_1 \mathcal{C}_3 B_n) e^{-H_0 \omega_n} + O(\frac{\log\omega_n}{\omega_n} e^{-H_0 \omega_n})$;
- $v_n^+(-1/2) = O(\frac{\log\omega_n}{\omega_n} e^{-H_0 \omega_n})$ (combining $O(1) \cdot \omega_n^{-1} I_{-1/2}^+$ and $O(\frac{\log\omega_n}{\omega_n}) \cdot \omega_n^{-1} \overline{I_{+1/2}^+}$).

Dividing by $v_n^+(+3/2)$ (and noting $\frac{1/2}{3/2} \cdot 3\kappa_1 = \kappa_1$) proves (3.12).

**Step 3 (Block nondegeneracy in Case II).**
In Case II, write $\phi_n := \omega_n \Delta x + \arg \eta_0 \pmod{2\pi}$, so $|A_n| = 2 |\cos(\phi_n/2)|$ and $|B_n| = 2 |\sin(\phi_n/2)|$. By (1.9), as $n$ advances by $+2$, $\phi_{n+2} - \phi_n = \alpha + O(n^{-2})$ where $\alpha := 2\pi \frac{\Delta x}{T} \in (0, 2\pi) \setminus \{\pi\}$ by (2.4).
- On the circle $\mathbb{R}/2\pi\mathbb{Z}$, $\cos(\phi/2) = 0 \iff \phi \equiv \pi$. Since $\alpha \not\equiv 0 \pmod{2\pi}$, the continuous function $F_2(\phi) := \max(|\cos(\phi/2)|, |\cos((\phi + \alpha)/2)|)$ is strictly positive everywhere on $\mathbb{R}/2\pi\mathbb{Z}$, hence bounded below by a constant $2 c_1' > 0$; thus for large $n$, every pair $\{n, n+2\}$ contains an index with $|A_n| \ge c_1 := c_1'$. The identical argument on $\sin(\phi/2)$ gives $\mathcal{N}_B$.
- Similarly, $\cos(\phi/2) \sin(\phi/2) = 0 \iff \phi \in \{0, \pi\} \pmod{2\pi}$. Because $\alpha \notin \{0, \pi\} \pmod{2\pi}$, no three-term arithmetic progression $\{\phi, \phi + \alpha, \phi + 2\alpha\}$ can lie inside the two-point set $\{0, \pi\} \pmod{2\pi}$ (if two terms hit $0$ and $\pi$, they cannot be adjacent with step $\alpha$ and also have the third hit $\{0, \pi\}$, since $2\alpha \not\equiv 0 \pmod{2\pi}$ and $\alpha \not\equiv 0, \pi$). By compactness of $\mathbb{R}/2\pi\mathbb{Z}$, $F_3(\phi) := \max_{j \in \{0, 1, 2\}} \min(|\cos(\frac{\phi + j\alpha}{2})|, |\sin(\frac{\phi + j\alpha}{2})|) \ge 2 c_2' > 0$. Thus for large $n$, every triple $\{n, n+2, n+4\}$ contains an index with both $|A_n| \ge c_2$ and $|B_n| \ge c_2$. $\square$

---

## 4. Exclusion of One-Absolute-Frequency Face Traces

Before analyzing two-frequency traces, we recall (and verify cleanly using Theorem 3.4) that neither $f_1 = 0$ nor $f_3 = 0$ can occur.

**Proposition 4.1 (Exclusion of Single-Frequency Traces, cf. [1, §3, §6–8]).**
If $f \in F_k \setminus \{0\}$ satisfies (1.1)–(1.2) for some $L > 0$, then both $f_1 \neq 0$ and $f_3 \neq 0$.

*Proof.* Suppose $f_1 = 0$ (so $f = f_3 \neq 0$) or $f_3 = 0$ (so $f = f_1 \neq 0$). By (1.1), on every eigenspace $P_\lambda$ of $J$, $P_\lambda g = R(\lambda) P_\lambda f$ where $R(\lambda) = -\alpha_\nu$ (TE) or $R(\lambda) = -\lambda \beta_\nu$ (TM) is a nonzero polynomial in $\lambda$. Let $\mathcal{A} := \{n \text{ odd} : P_{V_n} f \neq 0\}$. By Theorem 3.4 (applying (3.12) on $v_n^+$ or $v_n^-$ if $f = f_3$, or part (3) on $w_n^+$ or $w_n^-$ on $\mathcal{N}_B$ if $f = f_1$), $\mathcal{A}$ contains at least one index in every pair $\{n, n+2\}$ for $n \ge n_0$, so $\mathcal{A}$ has positive lower density ($\ge 1/2$ among odd integers).

For each $n \in \mathcal{A}$, choose an eigenvalue $\lambda_n \in \{\lambda_n^-, \lambda_n^+\}$ with $P_{\lambda_n} f \neq 0$, and put $q_n := \sqrt{\lambda_n - k^2}$. Equation (1.2) yields
$$e^{2 i L q_n} = B(q_n) := \sigma \frac{q_n - i R(q_n^2 + k^2)}{q_n + i R(q_n^2 + k^2)}. \tag{4.1}$$
Because $R(q^2 + k^2)$ is a nonzero even polynomial in $q$, $B(q)$ is a nonconstant rational function with limit $b_* \in \{+1, -1\}$ as $q \to \infty$ ($b_* = \sigma$ for TE, $b_* = -\sigma$ for TM). Since $q_n = n\pi/T + o(1)$, we have $e^{2\pi i n L/T} \to b_*$ along $n \in \mathcal{A}$. If $L/T$ were irrational, then in every block of $M$ consecutive odd integers the phases $e^{2\pi i n L/T}$ would have a uniform positive minimum separation $\delta(M) > 0$, so at most one index per $M$-block could lie near $b_*$, contradicting lower density $\ge 1/2$ for $M \ge 3$. Thus $L/T \in \mathbb{Q}$, and $e^{2\pi i n L/T} = b_*$ **exactly** for all sufficiently large $n \in \mathcal{A}$.

Near $z = \infty$, define the analytic branch $q(z) := \sqrt{z^2/T^2 - k^2} \sim z/T$ and
$$F(z) := T q(z) - \frac{T}{2 i L} \log\!\big(B(q(z)) / b_*\big),$$
with $\log 1 = 0$. Since $q_n - n\pi/T = o(1)$, (4.1) gives $\kappa(z_n) = n\pi = F(z_n)$ for all sufficiently large $n \in \mathcal{A}$. Because $F(z) - z$ is analytic in $1/z$ at $\infty$, comparing powers of $1/z$ with the asymptotic expansion (1.8) along the unbounded sequence $z_n$ forces the convergent Laurent coefficients of $F(z) - z$ to equal $-Q_{2j}$ to all orders. Hence $Q_{2j} \le C D^{2j}$ for fixed $C, D > 0$. Since $d\mu \ge 0$, Chebyshev's inequality $\mu(\{|t| \ge R_0\}) \le C(D/R_0)^{2j} \to 0$ ($R_0 > D$) shows that $\mu$ has compact support, so the Herglotz integral $\kappa(z) = z + \int \frac{d\mu(t)}{t - z}$ has a convergent Laurent series at $\infty$ that must coincide identically with $F(z)$ near $\infty$.

Consequently, the even entire function $\Delta(T\sqrt{q^2 + k^2}) = \cos \kappa(T\sqrt{q^2 + k^2})$ agrees on a neighborhood of $q = \infty$ with
$$\frac{1}{2}\left[e^{i T q}\big(B(q)/b_*\big)^{-T/(2L)} + e^{-i T q}\big(B(q)/b_*\big)^{T/(2L)}\right]. \tag{4.2}$$
Since $B(q)$ is a nonconstant rational function with finite nonzero limit $b_*$ at $\infty$, $B(q)/b_*$ has a finite zero or pole $q_* \in \mathbb{C}$. Analytically continuing along a path avoiding the finitely many zeros and poles of $B$ and approaching $q_*$ radially, one term in (4.2) diverges in modulus while the other vanishes because $T/(2L) > 0$ is real—contradicting the fact that $\Delta(T\sqrt{q^2 + k^2})$ is entire in $q$. $\square$

---

## 5. Proof of Theorem 1 (Elimination of All Two-Frequency Traces)

Assume for contradiction that a nonzero solution exists for some $(a, b, c, \phi, L, k)$ in TE or TM, in parity sector $\sigma \in \{+1, -1\}$. By Proposition 4.1, both $f_1 \neq 0$ and $f_3 \neq 0$. Replacing $f$ by $\mathcal{C} f$ if necessary (which preserves (1.1)–(1.2) and sends $c_\nu \mapsto \overline{c_{-\nu}}$), we may assume without loss of generality that $c_{+3/2} \neq 0$.

### 5.1. Uniform Matching Relation on the 2D Subspace $V_n$

For each sufficiently large odd integer $n = 2m + 1$ with $\lambda_n^- > k^2$, put $q_n^\pm := \sqrt{\lambda_n^\pm - k^2}$ and define
$$S_n^\pm := \begin{cases} q_n^\pm \sin(L q_n^\pm) & (\sigma = +1), \\ q_n^\pm \cos(L q_n^\pm) & (\sigma = -1), \end{cases} \qquad C_n^\pm := \begin{cases} \cos(L q_n^\pm) & (\sigma = +1), \\ -\sin(L q_n^\pm) & (\sigma = -1). \end{cases} \tag{5.1}$$
Then (1.2) reads $S_n^- \langle f, u_n^{(1)} \rangle + C_n^- \langle g, u_n^{(1)} \rangle = 0$ and $S_n^+ \langle f, u_n^{(2)} \rangle + C_n^+ \langle g, u_n^{(2)} \rangle = 0$.

Let $v = \gamma_1 u_n^{(1)} + \gamma_2 u_n^{(2)} \in V_n$ be **any** unit vector ($|\gamma_1|^2 + |\gamma_2|^2 = 1$). Because $\lambda_n^+ - \lambda_n^- = O(\omega_n^{-10})$ (Section 1), we have $|q_n^+ - q_n^-| = O(\omega_n^{-11})$, $|S_n^- - S_n^+| = O(\omega_n^{-10})$, and $|C_n^- - C_n^+| = O(\omega_n^{-11})$. By Theorem 3.4(3), $\|P_{V_n} f\| = O(\omega_n e^{-H_0 \omega_n})$.

- **TE:** Since $\|P_{V_n} g\| \le \alpha_1 (\|P_{V_n} f_1\| + \|P_{V_n} f_3\|) = O(\omega_n e^{-H_0 \omega_n})$,
  $$S_n^- \langle f, v \rangle + C_n^- \langle g, v \rangle = \overline{\gamma_2}\Big((S_n^- - S_n^+)\langle f, u_n^{(2)} \rangle + (C_n^- - C_n^+)\langle g, u_n^{(2)} \rangle\Big) = O(\omega_n^{-9} e^{-H_0 \omega_n}). \tag{5.2}$$
- **TM:** Put $\tilde{f} := \beta_1 f_1 + \beta_3 f_3$, so $\langle g, u_n^{(1)} \rangle = -\lambda_n^- \langle \tilde{f}, u_n^{(1)} \rangle$ and $\langle g, u_n^{(2)} \rangle = -\lambda_n^+ \langle \tilde{f}, u_n^{(2)} \rangle$, with $\|P_{V_n} \tilde{f}\| = O(\omega_n e^{-H_0 \omega_n})$ and $|\lambda_n^+ C_n^+ - \lambda_n^- C_n^-| = O(\omega_n^{-9})$. Dividing by $\lambda_n^- = \omega_n^2$ yields
  $$\frac{S_n^-}{\lambda_n^-} \langle f, v \rangle - C_n^- \langle \tilde{f}, v \rangle = O(\omega_n^{-10} e^{-H_0 \omega_n}). \tag{5.3}$$

### 5.2. Case A: Pure Cross-Chirality Trace ($c_{+1/2} = c_{-3/2} = 0$, $c_{+3/2} \neq 0$, $c_{-1/2} \neq 0$)

Restrict to the infinite sequence $n \in \mathcal{N}_{AB}$ (Theorem 3.4(1)), where $|A_n|, |B_n| \ge c_2 > 0$. By Theorem 3.4(2):
1. On $v = v_n^+$ (where $v_n^+(-3/2) = 0$):
   $$\langle f_3, v_n^+ \rangle = c_{+3/2} \overline{v_n^+(+3/2)} \asymp \omega_n e^{-H_0 \omega_n}, \qquad \langle f_1, v_n^+ \rangle = c_{-1/2} \overline{v_n^+(-1/2)} = O\!\left(\frac{\log\omega_n}{\omega_n} e^{-H_0 \omega_n}\right),$$
   so $\langle f_1, v_n^+ \rangle / \langle f_3, v_n^+ \rangle = O(\frac{\log\omega_n}{\omega_n^2})$.
   - In **TE**, dividing (5.2) by $\langle f_3, v_n^+ \rangle$ yields
     $$S_n^- - \alpha_3 C_n^- = O\!\left(\frac{\log\omega_n}{\omega_n^2}\right) (|S_n^-| + |C_n^-|) + O(\omega_n^{-10}).$$
     Since $|S_n^-| = q_n^- |\sin(L q_n^-)|$ (even) or $q_n^- |\cos(L q_n^-)|$ (odd) and $\sin^2 + \cos^2 = 1$, this forces $|C_n^-| = 1 + O(\omega_n^{-2})$ and $S_n^- / C_n^- = \alpha_3 + O(\frac{\log\omega_n}{\omega_n^2})$.
   - In **TM**, dividing (5.3) by $\langle f_3, v_n^+ \rangle$ yields
     $$\frac{S_n^-}{\lambda_n^-} - \beta_3 C_n^- = O\!\left(\frac{\log\omega_n}{\omega_n^2}\right) \left(\frac{|S_n^-|}{\lambda_n^-} + |C_n^-|\right) + O(\omega_n^{-11}).$$
     Since $|S_n^-| / \lambda_n^- \le q_n^- / \lambda_n^- \sim \omega_n^{-1}$, this forces $|C_n^-| = O(\omega_n^{-1})$, hence $|\sin(L q_n^-)|$ (even) or $|\cos(L q_n^-)|$ (odd) equals $1 + O(\omega_n^{-2})$, so $|S_n^- / \lambda_n^-| \sim \omega_n^{-1}$ and therefore $\frac{\lambda_n^- C_n^-}{S_n^-} = \frac{1}{\beta_3} + O(\frac{\log\omega_n}{\omega_n^2})$.
2. On $v = v_n^- = \mathcal{C} v_n^+$ (where $v_n^-(+3/2) = 0$ and $v_n^-(-1/2) = \overline{v_n^+(+1/2)}$):
   $$\langle f_3, v_n^- \rangle = c_{-3/2} v_n^+(+3/2) = 0, \qquad \langle f_1, v_n^- \rangle = c_{-1/2} v_n^+(+1/2) \asymp e^{-H_0 \omega_n}.$$
   - In **TE**, dividing (5.2) by $\langle f_1, v_n^- \rangle$ gives $S_n^- - \alpha_1 C_n^- = O(\omega_n^{-9})$, hence $S_n^- / C_n^- = \alpha_1 + O(\omega_n^{-9})$, contradicting $S_n^- / C_n^- = \alpha_3 + o(1)$ since $\alpha_1 > \alpha_3 > 0$.
   - In **TM**, dividing (5.3) by $\langle f_1, v_n^- \rangle$ gives $\frac{S_n^-}{\lambda_n^-} - \beta_1 C_n^- = O(\omega_n^{-10})$. Dividing by $S_n^- / \lambda_n^-$ (which has modulus $\sim \omega_n^{-1}$) gives $\frac{\lambda_n^- C_n^-}{S_n^-} = \frac{1}{\beta_1} + O(\omega_n^{-9})$, contradicting $\frac{\lambda_n^- C_n^-}{S_n^-} = \frac{1}{\beta_3} + o(1)$ since $\beta_1 > \beta_3 > 0$.

### 5.3. Case B: Co-Chiral Two-Frequency Trace ($c_{+3/2} c_{+1/2} \neq 0$ or $c_{-3/2} c_{-1/2} \neq 0$)

Since $c_{+3/2} \neq 0$, $f_1 \neq 0$, and Case A is excluded, either $c_{+1/2} \neq 0$ (so $c_{+3/2} c_{+1/2} \neq 0$) or $c_{+1/2} = 0$, $c_{-1/2} \neq 0$, and $c_{-3/2} \neq 0$ (so $c_{-3/2} c_{-1/2} \neq 0$). Replacing $f$ by $\mathcal{C} f$ in the second subcase, we may assume without loss of generality that
$$c_{+3/2} \neq 0 \qquad \text{and} \qquad c_{+1/2} \neq 0.$$

**Step 1 (Commensurate Thickness $2L/T \in \mathbb{Z}_{\ge 1}$).**
For every $n \in \mathcal{N}_A$, evaluating $\langle f, v_n^+ \rangle$ via Theorem 3.4(2) gives $\langle f_3, v_n^+ \rangle = c_{+3/2} \overline{v_n^+(+3/2)} \asymp \omega_n e^{-H_0 \omega_n}$ and
$$\frac{\langle f_1, v_n^+ \rangle}{\langle f_3, v_n^+ \rangle} = \frac{c_{+1/2}}{c_{+3/2}} \overline{\left(\frac{v_n^+(+1/2)}{v_n^+(+3/2)}\right)} + \frac{c_{-1/2}}{c_{+3/2}} \overline{\left(\frac{v_n^+(-1/2)}{v_n^+(+3/2)}\right)} = \frac{c_{+1/2}}{c_{+3/2}} \frac{\overline{\kappa_1}}{\omega_n} \overline{\left(\frac{B_n}{A_n}\right)} + O\!\left(\frac{\log\omega_n}{\omega_n^2}\right). \tag{5.4}$$
In particular, $\langle f_1, v_n^+ \rangle / \langle f_3, v_n^+ \rangle = O(\omega_n^{-1})$ on $\mathcal{N}_A$. Dividing (5.2) (TE) or (5.3) (TM) by $\langle f_3, v_n^+ \rangle$ yields, for all $n \in \mathcal{N}_A$:
$$\text{TE:}\quad \frac{S_n^-}{C_n^-} = \alpha_3 + (\alpha_1 - \alpha_3) \frac{\langle f_1, v_n^+ \rangle}{\langle f_3, v_n^+ \rangle} + O\!\left(\frac{1}{\omega_n^2}\right), \tag{5.5}$$
$$\text{TM:}\quad \frac{\lambda_n^- C_n^-}{S_n^-} = \frac{1}{\beta_3} - \frac{\beta_1 - \beta_3}{\beta_3^2} \frac{\langle f_1, v_n^+ \rangle}{\langle f_3, v_n^+ \rangle} + O\!\left(\frac{1}{\omega_n^2}\right). \tag{5.6}$$
(In (5.5) we used $\frac{\alpha_3 + \alpha_1 r}{1 + r} = \alpha_3 + (\alpha_1 - \alpha_3) r + O(r^2)$, and in (5.6) we used $\frac{1 + r}{\beta_3 + \beta_1 r} = \frac{1}{\beta_3} - \frac{\beta_1 - \beta_3}{\beta_3^2} r + O(r^2)$ for $r = O(\omega_n^{-1})$.)

In all four polarization/parity cases, (5.5)–(5.6) imply $\tan(L q_n^-) = O(\omega_n^{-1})$ (TE even, TM odd) or $\cot(L q_n^-) = O(\omega_n^{-1})$ (TE odd, TM even) along $n \in \mathcal{N}_A$, hence
$$e^{2 i L q_n^-} \longrightarrow b_* \in \{+1, -1\} \qquad (n \in \mathcal{N}_A, \; n \to \infty), \tag{5.7}$$
where $b_* = \sigma$ for TE and $b_* = -\sigma$ for TM. Since $q_n^- = n\pi/T + O(n^{-1})$ for $n = 2m + 1$, we have $e^{2\pi i (2m + 1) L / T} \to b_*$ along $n = 2m + 1 \in \mathcal{N}_A$.

We claim that $M := 2 L / T$ is a positive integer:
- If $2L/T$ were irrational, then in every block of $3$ consecutive odd integers $\{2m+1, 2m+3, 2m+5\}$, the phases $e^{2\pi i n L/T}$ have a uniform positive separation, so at most one index per block can lie close to $b_*$. However, Theorem 3.4(1) ensures that at least one index in every **pair** $\{n, n+2\}$ belongs to $\mathcal{N}_A$ (so at least two indices in every 4-block, or density $\ge 1/2$, whereas an irrational rotation can hit a small arc at most once per $K$-block for arbitrarily large $K$), a contradiction.
- Hence $2L/T = p/q$ in lowest terms with $q \in \mathbb{Z}_{\ge 1}$. Suppose $q \ge 2$. Since $e^{2\pi i (2m + 1) L/T} = e^{i\pi p/q} e^{2\pi i m p/q}$, convergence to $b_*$ forces all sufficiently large $n = 2m + 1 \in \mathcal{N}_A$ to lie in a **single** residue class $m \equiv m_0 \pmod q$. In Case I, $\mathcal{N}_A$ contains all large odd $n$, an immediate contradiction. In Case II, every sufficiently large $m \not\equiv m_0 \pmod q$ must lie outside $\mathcal{N}_A$, so $|A_{2m+1}| \to 0$ (i.e., $\phi_{2m+1} \to \pi \pmod{2\pi}$):
  - If $q \ge 3$, there exist infinitely many pairs of consecutive integers $m, m+1 \not\equiv m_0 \pmod q$, forcing $\alpha = \lim (\phi_{2m+3} - \phi_{2m+1}) \equiv 0 \pmod{2\pi}$, contradicting $\Delta x / T \in (0, 1)$.
  - If $q = 2$, every sufficiently large $m \equiv m_0 + 1 \pmod 2$ satisfies $\phi_{2m+1} \to \pi \pmod{2\pi}$, forcing $2\alpha = \lim (\phi_{2m+5} - \phi_{2m+1}) \equiv 0 \pmod{2\pi}$, hence $\alpha = \pi$ and $\Delta x / T = 1/2$, contradicting (2.4).

Therefore $M = 2 L / T \in \mathbb{Z}_{\ge 1}$, and (5.7) forces $(-1)^M = b_*$ (so $M$ is even for TE even and TM odd, and $M$ is odd for TE odd and TM even).

**Step 2 (Vanishing of the $O(1/\omega_n)$ Term on the Left-Hand Side vs. Nonzero $O(1/\omega_n)$ Term on the Right-Hand Side).**
By (1.9), $z_n^- = n\pi + \frac{Q_0}{n\pi} + O(n^{-3})$, so
$$q_n^- = \sqrt{\frac{(z_n^-)^2}{T^2} - k^2} = \frac{n\pi}{T} + \frac{d_1}{n\pi} + O(n^{-3}), \qquad d_1 := \frac{Q_0}{T} - \frac{k^2 T}{2}.$$
With $L = M T / 2$, we obtain
$$L q_n^- = \frac{M n \pi}{2} + \frac{M d_1 T}{2 n \pi} + O(n^{-3}).$$
Since $n$ is odd:
- For **TE even** ($M$ even, so $\frac{Mn\pi}{2} \in \pi\mathbb{Z}$): $S_n^-/C_n^- = q_n^- \tan(L q_n^-) = \frac{M d_1}{2} + O(n^{-2})$.
- For **TE odd** ($M$ odd, so $\frac{Mn\pi}{2} \in \frac{\pi}{2} + \pi\mathbb{Z}$): $S_n^-/C_n^- = -q_n^- \cot(L q_n^-) = q_n^- \tan(L q_n^- - \frac{Mn\pi}{2}) = \frac{M d_1}{2} + O(n^{-2})$.
- For **TM even** ($M$ odd): $\frac{\lambda_n^- C_n^-}{S_n^-} = \frac{\lambda_n^-}{q_n^-} \cot(L q_n^-) = -\frac{\lambda_n^-}{q_n^-} \tan(L q_n^- - \frac{Mn\pi}{2}) = -\frac{M d_1}{2} + O(n^{-2})$, using $\lambda_n^-/q_n^- = q_n^- + k^2/q_n^- = \frac{n\pi}{T} + O(n^{-1})$.
- For **TM odd** ($M$ even): $\frac{\lambda_n^- C_n^-}{S_n^-} = -\frac{\lambda_n^-}{q_n^-} \tan(L q_n^-) = -\frac{M d_1}{2} + O(n^{-2})$.

In every case, the left-hand side of (5.5) or (5.6) has the form $K_* + O(\omega_n^{-2})$ with **zero $O(\omega_n^{-1})$ term** ($K_* = \frac{M d_1}{2}$ for TE, $K_* = -\frac{M d_1}{2}$ for TM).

Now restrict to the infinite sequence $n \in \mathcal{N}_{AB} \subset \mathcal{N}_A$ (Theorem 3.4(1)), where $|A_n|, |B_n| \ge c_2 > 0$ (and $|A_n| \le 2$, so $|B_n / A_n| \ge c_2 / 2 > 0$). Substituting (5.4) into (5.5)–(5.6):
- **TE:**
  $$K_* + O(\omega_n^{-2}) = \alpha_3 + (\alpha_1 - \alpha_3) \frac{c_{+1/2}}{c_{+3/2}} \frac{\overline{\kappa_1}}{\omega_n} \overline{\left(\frac{B_n}{A_n}\right)} + O\!\left(\frac{\log\omega_n}{\omega_n^2}\right).$$
  Letting $n \to \infty$ along $\mathcal{N}_{AB}$ forces $K_* = \alpha_3$. Subtracting $\alpha_3$ and multiplying by $\omega_n$ yields
  $$(\alpha_1 - \alpha_3) \frac{c_{+1/2}}{c_{+3/2}} \overline{\kappa_1} \, \overline{\left(\frac{B_n}{A_n}\right)} = O\!\left(\frac{\log\omega_n}{\omega_n}\right) \longrightarrow 0 \qquad (n \in \mathcal{N}_{AB}, \; n \to \infty).$$
  This is impossible, because $\alpha_1 - \alpha_3 > 0$, $c_{+1/2}/c_{+3/2} \neq 0$, $|\kappa_1| > 0$, and $|B_n/A_n| \ge c_2/2 > 0$ for all $n \in \mathcal{N}_{AB}$.
- **TM:**
  $$K_* + O(\omega_n^{-2}) = \frac{1}{\beta_3} - \frac{\beta_1 - \beta_3}{\beta_3^2} \frac{c_{+1/2}}{c_{+3/2}} \frac{\overline{\kappa_1}}{\omega_n} \overline{\left(\frac{B_n}{A_n}\right)} + O\!\left(\frac{\log\omega_n}{\omega_n^2}\right).$$
  Letting $n \to \infty$ along $\mathcal{N}_{AB}$ forces $K_* = 1/\beta_3$. Subtracting $1/\beta_3$ and multiplying by $\omega_n$ yields
  $$-\frac{\beta_1 - \beta_3}{\beta_3^2} \frac{c_{+1/2}}{c_{+3/2}} \overline{\kappa_1} \, \overline{\left(\frac{B_n}{A_n}\right)} = O\!\left(\frac{\log\omega_n}{\omega_n}\right) \longrightarrow 0 \qquad (n \in \mathcal{N}_{AB}, \; n \to \infty),$$
  which is likewise impossible since $\beta_1 - \beta_3 > 0$, $c_{+1/2}/c_{+3/2} \neq 0$, $|\kappa_1| > 0$, and $|B_n/A_n| \ge c_2/2 > 0$.

This exhausts all cases and completes the proof of Theorem 1. $\blacksquare$

---

## References

1. X. Zhang and Z. Cui, *Can a modulated slab trap every sideband?*, pinned repository commit `1b278ad1e935bc80c4f9684468e1c519ba161017`, https://github.com/DelicateNorman/slab-sidebands/tree/1b278ad1e935bc80c4f9684468e1c519ba161017.
2. E. L. Korotyaev, *Sharp asymptotics of the quasimomentum*, arXiv:1110.4716v1 (2011), published in *Asymptotic Analysis* 80 (2012), 269–287; Theorem 1.1, eqs. (1.11), (1.14), Remark 1, and (2.4)–(2.9), https://arxiv.org/pdf/1110.4716v1.
3. NIST Digital Library of Mathematical Functions (DLMF), §10.11 (Analytic Continuation of Bessel and Hankel Functions, eqs. 10.11.1–10.11.5), https://dlmf.nist.gov/10.11, and §10.17 (Asymptotic Expansions for Large Argument, eqs. 10.17.5–10.17.6), https://dlmf.nist.gov/10.17.
