# Exact Critical Contrast for Two-Tone Acoustic Attenuation (PC-91016)

## Theorem (Main Result)

For each impedance contrast parameter $h > 0$, let $c = \sqrt{1+h}$, $s = \sqrt{h}$, and $Z_\pm = c \pm s$. Over all finite periodic acoustic cells with positive layer thicknesses $l_1, \dots, l_m > 0$ summing to $1$ and layer impedances $Z_j \in \{Z_+, Z_-\}$, let
$$P_n(l, Z) = \begin{pmatrix} \cos(n\pi l) & Z\sin(n\pi l) \\ -Z^{-1}\sin(n\pi l) & \cos(n\pi l) \end{pmatrix}, \qquad D_n = \frac{1}{2}\operatorname{tr}\!\left(\prod_{j=m}^{1} P_n(l_j, Z_j)\right) \quad (n = 1, 2),$$
$W = \min(|D_1|, |D_2|)$, and $B(h) = 1 + \frac{3}{2}h$ (attained by the $(1/3, 2/3)$ bilayer). Then the first contrast admitting a strict improvement over the $(1/3, 2/3)$ bilayer is **exactly**
$$h_{\mathrm{crit}} := \inf\{h > 0 : \text{some finite cell has } W > B(h)\} = h_4 := \frac{3 + \sqrt{73}}{8} \approx 1.4430004681646913.$$

More strongly, for every $h \in (0, h_4]$ and every relaxed measurable control $u \in L^\infty([0, 2\pi], [-1, 1])$ (and in particular every finite layer sequence of arbitrarily many layers and arbitrarily small thicknesses),
$$W = \min(|D_1|, |D_2|) \le 1 + \frac{3}{2}h = B(h),$$
while for every $h > h_4$ the four-equal-layer cell $(1/4, 1/4, 1/4, 1/4)$ achieves $W = 2h^2 - 1 > B(h)$.

---

## Proof Overview

The proof completely closes the open interval $h \in (1/400, h_4]$ (and in fact operates uniformly on all $h \in (0, h_4]$ without needing small-$h$ perturbation theory) via a five-stage reduction:

1. **Upper bound & 1-tone sign/winding restrictions (Section 1–2):** Four equal layers yield $h_{\mathrm{crit}} \le h_4$. A self-contained 1-tone classification proves $D_1 \le B(h)$ for all $h \in (0, h_4]$ and $D_2 \ge -1$ for all $h \in (0, 1/3]$. Any strict improvement $W > B(h)$ at $h \in (0, h_4]$ must therefore satisfy $D_1 < -B(h) < -1$ and $|D_2| > B(h) > 1$.
2. **Exact Prüfer-angle reduction on $\mathbb{T}^2$ (Section 3):** Introducing the growing Floquet eigensolutions $\mathbf{v}_n(\theta) = r_n(\theta)(\cos\alpha_n, \sin\alpha_n)^\top$ with $\phi_n = -2\alpha_n$, the attenuation rates $\mu_n = \operatorname{arcosh}(|D_n|)$ satisfy the exact autonomous control system
   $$\phi_1' = c - s u\cos\phi_1, \qquad \phi_2' = 2(c - s u\cos\phi_2), \qquad \mu_1 + \frac{1}{2}\mu_2 = -\frac{s}{2}\int_0^{2\pi} u(\theta)(\sin\phi_1 + \sin\phi_2)\,d\theta.$$
   The sign $D_1 < -1$ and speed bound $\phi_1' \le c + s < 3$ (valid for all $h \le h_4 < 16/9$) force winding number $k_1 = 1$. For $h \in (0, 1/3]$, the speed and sign bounds also force $k_2 = 2$; for $h \in (1/3, h_4]$, $k_2 \in \mathbb{Z}_{\ge 1}$. Any strict improvement obeys $\mu_1 + \frac{1}{2}\mu_2 > \frac{3}{2}\operatorname{arcosh}(B(h))$.
3. **Exclusion of all $k_2 \ge 3$ via certified smooth Fourier HJB supersolutions (Section 4, Lemma A):** For $h \in [1/3, h_4]$, dividing the 2-torus HJB inequality by $c(h) > 0$ renders the Hamiltonian affine in $\tau(h) = \sqrt{h/(1+h)}$; taking $\max_{u = \pm 1}$ yields an expression monotonically increasing in $\tau$. Thirteen explicit rational degree-$8$/$10$ trigonometric polynomials $V(\phi_1, \phi_2)$ with winding multiplier $\lambda_2 > 0$ certify $\mu_1 + \frac{1}{2}\mu_2 < \frac{3}{2}\operatorname{arcosh}(B(h))$ for all $k_2 \ge 3$ and all $h \in [1/3, h_4]$ via outward-rounded interval arithmetic with 40-digit `mpmath.iv` dyadic trigonometric tables.
4. **Free-time Pontryagin Maximum Principle & Exact Zero-Count Theorem for $k_2 \in \{1, 2\}$ (Section 5):** Relaxing the fixed period $T = 2\pi$ to arbitrary $T > 0$ (keeping $\Delta\phi_1 = 2\pi$, $\Delta\phi_2 = 2\pi k_2$) yields a compact affine control problem in $\tau = \theta/T \in [0, 1]$. Free-time transversality forces the Hamiltonian to vanish identically, giving an exact factorized switching function
   $$S(\theta) = -\sin\!\left(\frac{\phi_1 + \phi_2}{2}\right)\sqrt{1 + 16 p_2^2}\,\cos\chi(\theta), \qquad \chi(\theta) := \arctan(4 p_2(\theta)) - \frac{\phi_1(\theta) - \phi_2(\theta)}{2},$$
   with the exact identity $\chi'(\theta) = +\frac{1}{2}\phi_1'(\theta) \ge \frac{1}{2}(c - s) > 0$ at every zero of $\cos\chi$ (and ruling out abnormal extremals for $k_2 = 2$). Consequently, there are no singular arcs, $\sin\frac{\phi_1+\phi_2}{2}$ has exactly $k_2 + 1$ simple zeros, $\cos\chi$ has exactly $k_2 - 1$ simple zeros, and every maximizer is bang-bang with at most $2k_2$ alternating layers, each of length $l_j \in (0, 1)$.
5. **Exact closure of $k_2 = 1$ (Section 6) and arbitrary-length 4-layer $k_2 = 2$ (Section 7, Lemma B):** For $k_2 = 1$ ($\le 2$ layers), a 4-line analytic calculation proves $\mu_1 + \frac{1}{2}\mu_2 \le \frac{3}{2}\operatorname{arcosh}(\frac{1+3h}{2}) < \frac{3}{2}\operatorname{arcosh}(B(h))$ for all $h > 0$. For $k_2 = 2$ ($\le 4$ layers in $(0, 1)^4$), convexity at fixed $(A, B, P)$ reduces the 4-layer problem to two 3-variable subcases (Subcase B1: $l_2 = l_4$; Subcase B2: $u_A < 0, u_B < 0$). Rescaling via $\sin\alpha = \tau\xi$, $s = \sqrt{h} \in [0, \sqrt{h_4}]$, and $\psi(z; h) = 2\operatorname{arsinh}(\sqrt{hz})/\sqrt{h}$ eliminates all singularities at $h = 0$. The unique equality point $(\xi, m, a) = (0, -\pi/6, 0)$ is certified with zero slack by an exact rank-2 Hessian + strictly negative cubic kernel derivative + completing-the-square argument, while the global complement of B1 and all of B2 are certified strictly negative by outward-rounded interval branch-and-bound.

---

## 1. Relaxation, Bilayer Benchmark, and Upper Bound $h_{\mathrm{crit}} \le h_4$

Parametrize physical distance by $\theta \in [0, 2\pi]$ ($\theta = 2\pi x$) and set
$$J = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}, \qquad X = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \qquad Y = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}.$$
Notice the exact algebraic identity
$$\begin{pmatrix} 0 & Z_\pm \\ -Z_\pm^{-1} & 0 \end{pmatrix} = \begin{pmatrix} 0 & c \pm s \\ -(c \mp s) & 0 \end{pmatrix} = c J \pm s X.$$
For any measurable $2\pi$-periodic control $u : \mathbb{R} \to [-1, 1]$, let $U_n(\theta, \eta) \in SL(2, \mathbb{R})$ solve the Carathéodory ODE
$$\frac{\partial}{\partial \theta} U_n(\theta, \eta) = \frac{n}{2}\big(c J + s u(\theta) X\big) U_n(\theta, \eta), \qquad U_n(\eta, \eta) = I \qquad (n = 1, 2).$$
Constant pieces $u \equiv \pm 1$ on an interval of length $\Delta\theta = 2\pi l$ reproduce $P_n(l, Z_\pm)$ exactly, since $(c J \pm s X)^2 = -(c^2 - s^2) I = -I$. Let $M_n(\theta) := U_n(\theta + 2\pi, \theta)$ and $D_n := \frac{1}{2}\operatorname{tr} M_n(\theta)$ (independent of $\theta$ by conjugacy).

**Bilayer benchmark.** For two layers of lengths $A$ and $1 - A$, expanding $\frac{1}{2}\operatorname{tr}(P_n(1-A, Z_-) P_n(A, Z_+))$ gives
$$D_n = (-1)^n \big(1 + 2h\sin^2(n\pi A)\big).$$
At $A = 1/3$, $\sin^2(\pi/3) = \sin^2(2\pi/3) = 3/4$, so $-D_1 = D_2 = 1 + \frac{3}{2}h = B(h)$ and $W = B(h)$.

**Four-equal-layer witness ($h_{\mathrm{crit}} \le h_4$).** For $2r$ equal alternating layers of thickness $1/(2r)$ each, one pair has half-trace
$$d_n = \cos^2\!\left(\frac{n\pi}{2r}\right) - \frac{Z_+/Z_- + Z_-/Z_+}{2}\sin^2\!\left(\frac{n\pi}{2r}\right) = 1 - 2c^2\sin^2\!\left(\frac{n\pi}{2r}\right).$$
Since $\det(P_n(1/(2r), Z_-)P_n(1/(2r), Z_+)) = 1$, Cayley–Hamilton gives $D_n = T_r(d_n)$ where $T_r(\cos z) = \cos(rz)$. At $r = 2$:
$$D_1 = T_2(1 - c^2) = T_2(-h) = 2h^2 - 1, \qquad D_2 = T_2(1 - 2c^2) = 2(1 + 2h)^2 - 1 = 1 + 8h + 8h^2.$$
For all $h > 0$, $D_2 - B(h) = \frac{13}{2}h + 8h^2 > 0$, while
$$D_1 - B(h) = 2h^2 - \frac{3}{2}h - 2 = 2\left(h - \frac{3 + \sqrt{73}}{8}\right)\left(h - \frac{3 - \sqrt{73}}{8}\right) > 0 \iff h > h_4 = \frac{3 + \sqrt{73}}{8}.$$
Hence $W > B(h)$ for all $h > h_4$, proving $h_{\mathrm{crit}} \le h_4$.

---

## 2. Self-Contained One-Tone Classification

We recall and prove in full the one-tone sign restrictions from Zhang & Cui (2026) that exclude $D_1 > B(h)$ for $h \le h_4$ and $D_2 < -1$ for $h \le 1/3$.

**Lemma 2.1 (One-tone extremizers).** *Fix $h > 0$, $n \in \{1, 2\}$, and $\sigma \in \{-1, +1\}$. If $\sup_{u \in L^\infty([0,2\pi],[-1,1])} \sigma D_n(u) > 1$, then the supremum is attained by a cell of $2r$ equal alternating layers ($r \ge 1$), giving $D_n = T_r(1 - 2c^2\sin^2(n\pi/(2r)))$.*

*Proof.* Compactness in the weak-* topology of the unit ball of $L^\infty([0, 2\pi])$ and Arzelà–Ascoli for the Carathéodory integral equation $U_n(\theta, 0) = I + \frac{n}{2}\int_0^\theta (c J + s u(\xi) X) U_n(\xi, 0)\,d\xi$ imply that a global maximizer $u^*$ exists. Decompose $M_n(\theta) = D_n I + g_n(\theta) X + y_n(\theta) Y + z_n(\theta) J$. Since $M_n' = \frac{n}{2}[c J + s u X, M_n]$ and $\det M_n = 1$, using $[J, X] = 2Y$, $[J, Y] = -2X$, $[X, Y] = -2J$ gives a.e.
$$g_n' = -n c y_n, \qquad y_n' = n(c g_n - s u z_n), \qquad z_n' = -n s u y_n, \qquad g_n^2 + y_n^2 = D_n^2 - 1 + z_n^2. \tag{1}$$
By variation of constants and cyclicity of trace, the directional derivative along $v = \tilde u - u^*$ is
$$\delta(\sigma D_n)[v] = \frac{n s}{2}\int_0^{2\pi} \sigma g_n(\theta) v(\theta)\,d\theta \le 0,$$
forcing $u^*(\theta) = \sigma\operatorname{sgn}(g_n(\theta))$ a.e. on $\{g_n \ne 0\}$. Wherever $g_n(\theta) = 0$, the determinant identity in (1) gives $|y_n(\theta)| \ge \sqrt{D_n^2 - 1} > 0$, hence $|g_n'(\theta)| = n c |y_n(\theta)| > 0$. Thus all zeros of $g_n$ are simple, isolated, and finite in number (and at least one exists, since constant $u \equiv \pm 1$ yields $|D_n| = 1$). Between consecutive zeros, $u^* = \sigma\operatorname{sgn}(g_n) = \pm 1$ is constant, and
$$\frac{d}{d\theta}\!\left(z_n - \sigma\frac{s}{c}|g_n|\right) = -n s u^* y_n - \sigma\frac{s}{c}\operatorname{sgn}(g_n)(-n c y_n) = 0.$$
By continuity across zeros, $K := z_n - \sigma\frac{s}{c}|g_n|$ is constant on $[0, 2\pi]$. On every interval between consecutive zeros,
$$|g_n|'' = \operatorname{sgn}(g_n)(-n c y_n') = -n^2 c^2 |g_n| + n^2 c s (\sigma u^*) z_n = -n^2 c^2 |g_n| + n^2 c s\left(\sigma K + \frac{s}{c}|g_n|\right) = -n^2 |g_n| + \sigma n^2 c s K,$$
since $c^2 - s^2 = 1$. At every zero of $g_n$, $z_n = K$, so the entering slope $|g_n'| = n c \sqrt{D_n^2 - 1 + K^2}$ is identical at all zeros. By ODE uniqueness, $|g_n|$ traces the exact same positive arch on every inter-zero interval; hence all $2r$ intervals have equal length $\pi/r$. $\square$

**Corollary 2.2.**
1. *For every $h \in (0, h_4]$ and every measurable control $u \in L^\infty([0,2\pi],[-1,1])$, $D_1(u) \le B(h)$.*
2. *For every $h \in (0, 1/3]$ and every measurable control $u \in L^\infty([0,2\pi],[-1,1])$, $D_2(u) \ge -1$.*

*Proof.* (1) At $n = 1$ and $h \le h_4 < 3/2$ ($c^2 < 5/2$): $r = 1$ gives $D_1 = -1 - 2h < 0$; $r = 2$ gives $D_1 = 2h^2 - 1 \le B(h)$ (as $h \le h_4$); for $r \ge 3$, $\sin^2(\pi/(2r)) \le 1/4$, so $0 < 2c^2\sin^2(\pi/(2r)) < 5/4 < 2$, placing $1 - 2c^2\sin^2(\pi/(2r)) \in (-1, 1)$ and $|D_1| \le 1 < B(h)$.
(2) At $n = 2$ and $h \le 1/3$ ($c^2 \le 4/3$): $r = 1$ gives $D_2 = 1$; $r = 2$ gives $D_2 = 2(1+2h)^2 - 1 > 1$; for $r \ge 3$, $\sin^2(\pi/r) \le 3/4$, so $0 < 2c^2\sin^2(\pi/r) \le 2$, giving $|D_2| \le 1$. Thus $\max(-D_2) \le 1$. $\square$

---

## 3. Exact Prüfer-Angle Reduction on $\mathbb{T}^2$

Suppose for contradiction that at some $h \in (0, h_4]$, a measurable control $u \in L^\infty([0, 2\pi], [-1, 1])$ achieves $W = \min(|D_1|, |D_2|) > B(h)$. By Corollary 2.2(1), we must have
$$D_1 < -B(h) < -1, \qquad |D_2| > B(h) > 1.$$
Set $\mu_n := \operatorname{arcosh}(|D_n|) > \operatorname{arcosh}(B(h)) > 0$ ($n = 1, 2$), so that
$$\mu_1 + \frac{1}{2}\mu_2 > \frac{3}{2}\operatorname{arcosh}(B(h)). \tag{2}$$

Because $\det M_n(0) = 1$ and $|D_n| > 1$, the monodromy matrix $M_n(0)$ has a real eigenvalue $\operatorname{sgn}(D_n) e^{\mu_n}$ with a nonzero real eigenvector $\mathbf{v}_n(0) \in \mathbb{R}^2 \setminus \{0\}$. Define $\mathbf{v}_n(\theta) := U_n(\theta, 0)\mathbf{v}_n(0)$, which is Lipschitz continuous and nowhere vanishing, and write it in polar coordinates:
$$\mathbf{v}_n(\theta) = r_n(\theta)\begin{pmatrix} \cos\alpha_n(\theta) \\ \sin\alpha_n(\theta) \end{pmatrix}, \qquad r_n(\theta) > 0, \qquad \phi_n(\theta) := -2\alpha_n(\theta).$$

**Proposition 3.1 (Prüfer equations and winding numbers).** *The functions $(\phi_1, \phi_2, \ln r_1, \ln r_2)$ are Lipschitz continuous and satisfy a.e. on $[0, 2\pi]$:*
$$\phi_1'(\theta) = c - s u(\theta)\cos\phi_1(\theta), \qquad \phi_2'(\theta) = 2\big(c - s u(\theta)\cos\phi_2(\theta)\big), \tag{3}$$
$$\frac{r_n'(\theta)}{r_n(\theta)} = -\frac{n s}{2}\, u(\theta)\sin\phi_n(\theta) \qquad (n = 1, 2). \tag{4}$$
*Furthermore:*
1. *$\phi_n(2\pi) - \phi_n(0) = 2\pi k_n$ for integers $k_n \in \mathbb{Z}_{\ge 1}$ with $\operatorname{sgn}(D_n) = (-1)^{k_n}$, and*
   $$\mu_1 + \frac{1}{2}\mu_2 = -\frac{s}{2}\int_0^{2\pi} u(\theta)\big(\sin\phi_1(\theta) + \sin\phi_2(\theta)\big)\,d\theta. \tag{5}$$
2. *For all $h \in (0, h_4]$, $k_1 = 1$.*
3. *For all $h \in (0, 1/3]$, $k_2 = 2$.*

*Proof.* From $\mathbf{v}_n' = \frac{n}{2}(c J + s u X)\mathbf{v}_n$, we have $v_{n,1}' = \frac{n}{2}(c + s u) v_{n,2}$ and $v_{n,2}' = \frac{n}{2}(-c + s u) v_{n,1}$. Direct calculation yields
$$\frac{r_n'}{r_n} = \frac{v_{n,1} v_{n,1}' + v_{n,2} v_{n,2}'}{r_n^2} = n s u \cos\alpha_n\sin\alpha_n = \frac{n s}{2} u \sin(2\alpha_n) = -\frac{n s}{2} u \sin\phi_n,$$
$$\alpha_n' = \frac{v_{n,1} v_{n,2}' - v_{n,2} v_{n,1}'}{r_n^2} = \frac{n}{2}\big((-c + s u)\cos^2\alpha_n - (c + s u)\sin^2\alpha_n\big) = -\frac{n}{2}\big(c - s u\cos\phi_n\big),$$
proving (3)–(4). Since $c - s > 0$, $\phi_n'(\theta) \ge n(c - s) > 0$ a.e. Because $\mathbf{v}_n(2\pi) = \operatorname{sgn}(D_n) e^{\mu_n}\mathbf{v}_n(0)$, we have $\ln(r_n(2\pi)/r_n(0)) = \mu_n$ and $\alpha_n(2\pi) - \alpha_n(0) = -k_n \pi$ with $k_n \in \mathbb{Z}_{\ge 1}$ and $\operatorname{sgn}(D_n) = (-1)^{k_n}$; thus $\phi_n(2\pi) - \phi_n(0) = 2\pi k_n$, and integrating $\frac{r_1'}{r_1} + \frac{1}{2}\frac{r_2'}{r_2}$ gives (5).

For (2): $D_1 < -1$ forces $k_1$ to be odd. For $h \le h_4 < 16/9$, we have $c + s = \sqrt{1+h} + \sqrt{h} < \sqrt{25/9} + \sqrt{16/9} = 3$, hence $\phi_1'(\theta) \le c + s < 3$ a.e., so $2\pi k_1 = \int_0^{2\pi} \phi_1'\,d\theta < 6\pi \implies k_1 < 3$. As $k_1 \ge 1$ is odd, $k_1 = 1$.

For (3): at $h \le 1/3$, $c + s \le \frac{2+1}{\sqrt{3}} = \sqrt{3}$ and $c - s = \frac{1}{c+s} \ge \frac{1}{\sqrt{3}}$. Thus $\frac{2}{\sqrt{3}} \le \phi_2'(\theta) \le 2\sqrt{3}$ a.e., so $1 < \frac{2}{\sqrt{3}} \le k_2 \le 2\sqrt{3} < 4$, hence $k_2 \in \{2, 3\}$. Since $k_2 = 3$ would imply $D_2 < -1$, contradicting Corollary 2.2(2), we obtain $k_2 = 2$. $\square$

---

## 4. Exclusion of All $k_2 \ge 3$ on $h \in [1/3, h_4]$ (Lemma A)

**Lemma A (HJB supersolution for $k_2 \ge 3$).** *For every $h \in [1/3, h_4]$ and every Lipschitz trajectory $(\phi_1, \phi_2)$ of (3) on $[0, 2\pi]$ with $u \in L^\infty([0,2\pi],[-1,1])$, $k_1 = 1$, and any integer $k_2 \ge 3$,*
$$\mu_1 + \frac{1}{2}\mu_2 < \frac{3}{2}\operatorname{arcosh}(B(h)).$$

*Proof.* Let $V \in C^\infty(\mathbb{T}^2)$ be any $2\pi$-periodic function in both variables, let $\lambda_2 > 0$, and let $L_0 > 0$. Define on $[0, 2\pi]$ the absolutely continuous function
$$W(\theta) := V(\phi_1(\theta), \phi_2(\theta)) - L_0 \phi_1(\theta) + \lambda_2 \phi_2(\theta).$$
Differentiating along (3)–(5) and dividing by $c = \sqrt{1+h} > 0$, with $\tau(h) := s/c = \sqrt{h/(1+h)} \in (0, 1)$, gives a.e.
$$\frac{1}{c}\left[W'(\theta) - \frac{s}{2} u(\theta)(\sin\phi_1 + \sin\phi_2)\right] = (V_{\phi_1} - L_0)(1 - \tau u\cos\phi_1) + 2(V_{\phi_2} + \lambda_2)(1 - \tau u\cos\phi_2) - \frac{\tau}{2} u(\sin\phi_1 + \sin\phi_2).$$
Call the right-hand side $H_u(\phi_1, \phi_2; \tau, L_0)$. Since $H_u$ is affine in $u \in [-1, 1]$,
$$\max_{u \in [-1, 1]} H_u(\phi_1, \phi_2; \tau, L_0) = A(\phi_1, \phi_2; L_0) + \tau\big|B(\phi_1, \phi_2; L_0)\big|,$$
where $A = (V_{\phi_1} - L_0) + 2(V_{\phi_2} + \lambda_2)$ and $B = -(V_{\phi_1} - L_0)\cos\phi_1 - 2(V_{\phi_2} + \lambda_2)\cos\phi_2 - \frac{1}{2}(\sin\phi_1 + \sin\phi_2)$. Crucially, $A + \tau|B|$ is **monotonically increasing** in $\tau > 0$, and $H_u$ is **monotonically decreasing** in $L_0$ (as $1 - \tau u\cos\phi_1 > 0$).

Now fix a closed subinterval $h \in [h_a, h_b] \subset [1/3, 14431/10000]$ (note $h_4 < 14431/10000$, verified in `verify_all.py`), set $\tau_{\max} := \tau(h_b)$, and set
$$L_0 := \frac{3}{4\pi}\operatorname{arcosh}(B(h_a)) + 3\lambda_2 \le \frac{3}{4\pi}\operatorname{arcosh}(B(h)) + 3\lambda_2 \qquad \forall h \in [h_a, h_b].$$
Suppose $V(\phi_1, \phi_2)$ is a finite trigonometric polynomial with even total parity ($m_1 + m_2 \equiv 0 \pmod 2$, so $V(\phi_1 + \pi, \phi_2 + \pi) = V(\phi_1, \phi_2)$ and $H_{-u}(\phi_1+\pi, \phi_2+\pi) = H_u(\phi_1, \phi_2)$) satisfying
$$\max_{u \in \{-1, +1\}} H_u(\phi_1, \phi_2; \tau_{\max}, L_0) < 0 \qquad \forall (\phi_1, \phi_2) \in [0, \pi] \times [0, 2\pi]. \tag{6}$$
Then $W'(\theta) - \frac{s}{2} u(\theta)(\sin\phi_1 + \sin\phi_2) < 0$ a.e. on $[0, 2\pi]$ for every $h \in [h_a, h_b]$. Integrating over $[0, 2\pi]$ and using $V(\phi_1(2\pi), \phi_2(2\pi)) = V(\phi_1(0), \phi_2(0))$, $\Delta\phi_1 = 2\pi$, and $\Delta\phi_2 = 2\pi k_2 \ge 6\pi$ gives
$$\mu_1 + \frac{1}{2}\mu_2 < 2\pi L_0 - 2\pi \lambda_2 k_2 \le 2\pi L_0 - 6\pi \lambda_2 = \frac{3}{2}\operatorname{arcosh}(B(h_a)) \le \frac{3}{2}\operatorname{arcosh}(B(h)).$$

In `certA_data.json` and `verify_all.py`, we partition $[1/3, 14431/10000]$ into $13$ contiguous rational intervals with explicit rational Fourier polynomials $V$ of total degree $K \in \{8, 10\}$ ($40$–$60$ modes) and rational $\lambda_2 \in \{11/100, 12/100\}$. On each interval, `verify_all.py` rigorously certifies (6) on $[0, \pi] \times [0, 2\pi]$ via an adaptive dyadic quadtree using:
- exact global upper bounds $H_{11}, H_{12}, H_{22}$ on $|\partial^2 H_u / \partial\phi_i\partial\phi_j|$ computed in 40-digit `mpmath.iv`,
- a 40-digit `mpmath.iv`-certified dyadic table of $\sin(k\pi/4096)$ and $\cos(k\pi/4096)$, and
- outward-rounded IEEE-754 interval evaluation of the second-order Taylor upper bound $H_u(\phi_0) + |\partial_1 H_u(\phi_0)| w + |\partial_2 H_u(\phi_0)| w + \frac{1}{2}(H_{11} + 2H_{12} + H_{22}) w^2 < 0$.

All $13$ intervals pass with strictly negative upper bounds ($\le -2.0 \times 10^{-4}$), proving Lemma A. $\square$

---

## 5. Free-Time Pontryagin Maximum Principle & Exact Zero-Count Theorem ($k_2 \in \{1, 2\}$)

By Proposition 3.1 and Lemma A, any counterexample at $h \in (0, h_4]$ has $k_1 = 1$ and $k_2 \in \{1, 2\}$. Fix $h > 0$ and $k_2 \in \{1, 2\}$, and **drop the fixed-period constraint $T = 2\pi$**, considering the free-time periodic optimal control problem:
$$\text{Maximize} \quad J[T, u, \phi_1(0), \phi_2(0)] := \int_0^T \left(-\frac{s}{2} u(\theta)\big(\sin\phi_1(\theta) + \sin\phi_2(\theta)\big)\right) d\theta \tag{7}$$
over $T > 0$, $u \in L^\infty([0, T], [-1, 1])$, and $(\phi_1(0), \phi_2(0)) \in [0, 2\pi]^2$ subject to (3) and the periodic winding conditions
$$\phi_1(T) = \phi_1(0) + 2\pi, \qquad \phi_2(T) = \phi_2(0) + 2\pi k_2. \tag{8}$$
Since the original $T = 2\pi$ trajectory is admissible in (7)–(8), any upper bound on the maximum of (7)–(8) bounds $\mu_1 + \frac{1}{2}\mu_2$ for the original problem.

**Theorem 5.1 (Exact Pontryagin zero-count).** *For every $h > 0$ and $k_2 \in \{1, 2\}$, the problem (7)–(8) attains a global maximum at a piecewise-constant control $u^* \in \{-1, +1\}$ with at most $2k_2$ alternating layers of lengths $l_j = \Delta\theta_j/(2\pi) \in (0, 1)$ ($1 \le j \le 2m$, $m \le k_2$). Moreover, its half-traces $D_1, D_2$ satisfy $-D_1 \ge 1$, $(-1)^{k_2} D_2 \ge 1$, and*
$$J^* \le \operatorname{arcosh}(-D_1) + \frac{1}{2}\operatorname{arcosh}\!\big((-1)^{k_2} D_2\big).$$

*Proof.* **1. Existence.** Since $c - s \le \phi_1'(\theta) \le c + s$ a.e., condition $\phi_1(T) - \phi_1(0) = 2\pi$ forces $T \in [T_{\min}, T_{\max}] := [\frac{2\pi}{c+s}, \frac{2\pi}{c-s}]$. Rescaling time to $\tau = \theta/T \in [0, 1]$ yields an autonomous ODE system and integral objective that are **affine** in $u(\tau) \in [-1, 1]$:
$$\dot\phi_1 = T(c - s u\cos\phi_1), \qquad \dot\phi_2 = 2T(c - s u\cos\phi_2), \qquad J = T\int_0^1 \left(-\frac{s}{2} u(\tau)(\sin\phi_1 + \sin\phi_2)\right) d\tau.$$
Passing to a weak-* convergent subsequence of controls in $L^\infty([0,1],[-1,1])$, a convergent subsequence of $(T, \phi_1(0), \phi_2(0))$ in the compact set $[T_{\min}, T_{\max}] \times [0, 2\pi]^2$, and uniformly convergent subsequences of $(\phi_1, \phi_2)$ via Arzelà–Ascoli yields a global maximizer $(T^*, u^*, \phi_1^*, \phi_2^*)$. Because $|\cos\phi_1^*| < 1$ a.e. (as $\phi_1' > 0$), $T^*$ lies strictly in the open interval $(T_{\min}, T_{\max})$.

**2. Pontryagin Maximum Principle & free-time transversality.** Augmenting the state in $\tau \in [0, 1]$ by $\dot T = 0$ with periodic boundary manifold $\phi_1(1) - \phi_1(0) = 2\pi$, $\phi_2(1) - \phi_2(0) = 2\pi k_2$, $T(1) - T(0) = 0$, the Pontryagin Maximum Principle (Clarke, Ch. 22) provides a constant $p_0 \ge 0$ and Lipschitz costates $(p_1, p_2)$ on $[0, T^*]$ (written back in $\theta = T^*\tau$) with $(p_0, p_1, p_2) \not\equiv 0$ satisfying:
- Periodic transversality: $p_1(T^*) = p_1(0)$, $p_2(T^*) = p_2(0)$;
- Hamiltonian (in $\theta$-time):
  $$\tilde{\mathcal{H}}(\phi_1, \phi_2, p_1, p_2, u) = -\frac{p_0 s}{2} u(\sin\phi_1 + \sin\phi_2) + p_1(c - s u\cos\phi_1) + 2p_2(c - s u\cos\phi_2);$$
- Maximality: $u^*(\theta) \in \arg\max_{u \in [-1, 1]} \tilde{\mathcal{H}}$ a.e.;
- Costate ODE for $p_2$:
  $$p_2'(\theta) = -\frac{\partial \tilde{\mathcal{H}}}{\partial \phi_2} = s u^*(\theta)\left(\frac{p_0}{2}\cos\phi_2 - 2p_2\sin\phi_2\right) \quad \text{a.e.}; \tag{9}$$
- Free terminal time $T^* \in (T_{\min}, T_{\max})$: since $\tilde{\mathcal{H}}$ is autonomous and the terminal-time costate satisfies $p_T(0) = p_T(1) = 0$, the constant maximized Hamiltonian vanishes identically:
  $$\tilde{\mathcal{H}}\big(\phi_1(\theta), \phi_2(\theta), p_1(\theta), p_2(\theta), u^*(\theta)\big) \equiv 0 \qquad \text{a.e. on } [0, T^*]. \tag{10}$$

Solving (10) for $p_1(c - s u^*\cos\phi_1)$ and substituting into the switching derivative $\frac{\partial \tilde{\mathcal{H}}}{\partial u} = -\frac{p_0 s}{2}(\sin\phi_1 + \sin\phi_2) - s p_1\cos\phi_1 - 2 s p_2\cos\phi_2$ causes all $u^*$-terms in the numerator to cancel identically:
$$(c - s u^*\cos\phi_1)\frac{\partial \tilde{\mathcal{H}}}{\partial u} = c s\left[-\frac{p_0}{2}(\sin\phi_1 + \sin\phi_2) + 2p_2(\cos\phi_1 - \cos\phi_2)\right]. \tag{11}$$
Factoring $\sin\phi_1 + \sin\phi_2 = 2\sin\frac{\phi_1+\phi_2}{2}\cos\frac{\phi_1-\phi_2}{2}$ and $\cos\phi_1 - \cos\phi_2 = -2\sin\frac{\phi_1+\phi_2}{2}\sin\frac{\phi_1-\phi_2}{2}$, with $\delta := \frac{\phi_1 - \phi_2}{2}$, the bracket in (11) equals
$$S(\theta) := -\sin\!\left(\frac{\phi_1 + \phi_2}{2}\right)\Big[p_0\cos\delta + 4 p_2\sin\delta\Big]. \tag{12}$$
Since $c - s u^*\cos\phi_1 > 0$ and $c s > 0$, $u^*(\theta) = \operatorname{sgn}(S(\theta))$ a.e. wherever $S(\theta) \ne 0$.

**3. Abnormal extremals ($p_0 = 0$).** If $p_0 = 0$, then (9) becomes $p_2' = -2 s u^* p_2 \sin\phi_2$. If $p_2$ vanished anywhere, uniqueness would force $p_2 \equiv 0$, and then (10) would give $p_1 \equiv 0$, contradicting $(p_0, p_1, p_2) \not\equiv 0$. Hence $p_2$ has constant nonzero sign $\sigma_2 \in \{-1, +1\}$, and $u^* = \sigma_2 \operatorname{sgn}(\cos\phi_1 - \cos\phi_2)$ a.e. off $\{\cos\phi_1 = \cos\phi_2\}$.
- Note that $\frac{d}{d\theta}(\phi_1 + \phi_2) = 3c - s u^*(\cos\phi_1 + 2\cos\phi_2) \ge 3(c - s) > 0$ a.e. Wherever $\cos\phi_1 = \cos\phi_2$, $\frac{d}{d\theta}(\phi_2 - \phi_1) = 2(c - s u^*\cos\phi_1) - (c - s u^*\cos\phi_1) = \phi_1' \ge c - s > 0$. By uniform continuity in $(\phi_1, \phi_2)$ uniformly over $u \in [-1, 1]$, every zero of $\sin\frac{\phi_1+\phi_2}{2}$ or $\sin\frac{\phi_1-\phi_2}{2}$ is isolated, so $\cos\phi_1 \ne \cos\phi_2$ a.e.
- If $\sigma_2 = +1$, then $u^*(\cos\phi_1 - \cos\phi_2) > 0$ a.e., so $c - s u^*\cos\phi_2 > c - s u^*\cos\phi_1$ a.e., hence $\frac{d\phi_2}{d\phi_1} = 2\frac{c - s u^*\cos\phi_2}{c - s u^*\cos\phi_1} > 2$ a.e., giving $k_2 = \frac{1}{2\pi}\int_0^{2\pi} \frac{d\phi_2}{d\phi_1}\,d\phi_1 > 2$, contradicting $k_2 \in \{1, 2\}$.
- If $\sigma_2 = -1$, then symmetrically $\frac{d\phi_2}{d\phi_1} < 2$ a.e., forcing $k_2 < 2$, hence $k_2 = 1$ (excluding $p_0 = 0$ completely for $k_2 = 2$!). Moreover, for $k_2 = 1$, $\frac{\phi_1-\phi_2}{2}$ changes by $\frac{2\pi - 2\pi}{2} = 0$ over $[0, T^*]$ while strictly decreasing across every zero of $\sin\frac{\phi_1-\phi_2}{2}$, so $\sin\frac{\phi_1-\phi_2}{2}$ has $0$ zeros, and $\sin\frac{\phi_1+\phi_2}{2}$ has $k_2 + 1 = 2$ zeros, leaving at most $2$ switches.

**4. Normal extremals ($p_0 = 1$).** Normalize $p_0 = 1$ and define the Lipschitz angle
$$\chi(\theta) := \arctan(4 p_2(\theta)) - \delta(\theta), \qquad \delta(\theta) = \frac{\phi_1(\theta) - \phi_2(\theta)}{2}.$$
Then $T(\theta) := \cos\delta + 4 p_2\sin\delta = \sqrt{1 + 16 p_2^2}\,\cos\chi(\theta)$. At any point $\theta_0$ where $\cos\chi(\theta_0) = 0$, we have $\sin\delta(\theta_0) \ne 0$ (else $\cos\delta = \pm 1 \implies T = \pm 1 \ne 0$) and $4 p_2(\theta_0) = -\cot\delta(\theta_0)$, so $\frac{1}{1 + 16 p_2(\theta_0)^2} = \sin^2\delta(\theta_0)$. Computing $\chi'$ from (3) and (9) at $(\phi_1(\theta_0), \phi_2(\theta_0), p_2(\theta_0))$ for **arbitrary** $u \in [-1, 1]$ yields
\begin{align*}
\chi' &= \frac{4 p_2'}{1 + 16 p_2^2} - \delta' = 2 s u(\cos\phi_2 - 4 p_2\sin\phi_2)\sin^2\delta - \left(-\frac{c}{2} - \frac{1}{2} s u\cos\phi_1 + s u\cos\phi_2\right) \\
&= 2 s u\sin\delta\big(\cos\phi_2\sin\delta + \sin\phi_2\cos\delta\big) + \frac{c}{2} + \frac{1}{2} s u\cos\phi_1 - s u\cos\phi_2 \\
&= 2 s u\sin\frac{\phi_1-\phi_2}{2}\sin\frac{\phi_1+\phi_2}{2} + \frac{c}{2} + \frac{1}{2} s u\cos\phi_1 - s u\cos\phi_2 \\
&= s u(\cos\phi_2 - \cos\phi_1) + \frac{c}{2} + \frac{1}{2} s u\cos\phi_1 - s u\cos\phi_2 = \frac{1}{2}(c - s u\cos\phi_1) \ge \frac{1}{2}(c - s) > 0.
\end{align*}
Because the expression for $\chi'(\theta)$ is uniformly continuous in $(\phi_1, \phi_2, p_2)$ uniformly over $u \in [-1, 1]$, there is an open neighborhood of every zero $\theta_0$ of $\cos\chi$ on which $\chi'(\theta) \ge \frac{1}{4}(c - s) > 0$ a.e. Thus every zero of $\cos\chi$ is isolated and strictly an upward crossing of $\frac{\pi}{2} + \mathbb{Z}\pi$.

By periodicity $p_2(T^*) = p_2(0)$, $\arctan(4 p_2(\theta)) \in (-\frac{\pi}{2}, \frac{\pi}{2})$ has net change $0$ over $[0, T^*]$, so
$$\chi(T^*) - \chi(0) = -\big(\delta(T^*) - \delta(0)\big) = \pi(k_2 - 1).$$
Since $\chi$ can only cross $\frac{\pi}{2} + \mathbb{Z}\pi$ upward, $\cos\chi$ has **at most $k_2 - 1$** (in fact exactly $k_2 - 1$) zeros on $[0, T^*)$. Meanwhile $\frac{\phi_1 + \phi_2}{2}$ is strictly increasing with net change $\pi(k_2 + 1)$, so $\sin\frac{\phi_1+\phi_2}{2}$ has **exactly $k_2 + 1$** zeros on $[0, T^*)$. Therefore $S(\theta)$ has finitely many zeros (no singular arcs) and at most $(k_2 + 1) + (k_2 - 1) = 2k_2$ sign changes on $[0, T^*)$. Merging adjacent equal intervals cyclically gives a binary cell of $2m \le 2k_2$ alternating layers (note $m = 0$ gives constant $u$ and $J = 0$, strictly suboptimal for $k_2 = 2$ and trivially $\le \frac{3}{2}\operatorname{arcosh}(B(h))$ for $k_2 = 1$).

**5. Layer lengths and trace relation.** For each constant layer $j$ ($u \equiv \pm 1$, duration $\Delta\theta_j = 2\pi l_j$), the rescaled angle $\psi_1(\phi) = 2\arctan(Z_{\pm}\tan(\phi/2))$ (lifted continuously to $\mathbb{R}$) satisfies $\psi_1'(\theta) = 1$ and $\psi_1(\phi + \pi) = \psi_1(\phi) + \pi$. If $l_j \ge 1$, then $\Delta\psi_1 = 2\pi l_j \ge 2\pi \implies \Delta\phi_1 \ge 2\pi$ on layer $j$ alone, impossible since the remaining layers have positive duration and $\phi_1' > 0$ while total $\Delta\phi_1 = 2\pi$. Hence $0 < l_j < 1$ for every $j$. Finally, by (8), $\mathbf{v}_n(0) = (\cos(-\phi_n(0)/2), \sin(-\phi_n(0)/2))^\top$ is a real eigenvector of the layer product $M_n$ with eigenvalue $(-1)^{k_n} e^{\nu_n}$ where $\nu_n = -\frac{n s}{2}\int_0^{T^*} u^*\sin\phi_n\,d\theta$. Thus $(-1)^{k_n} D_n = \cosh(\nu_n) \ge 1$, so $\nu_n \le \operatorname{arcosh}((-1)^{k_n} D_n)$ and $J^* = \nu_1 + \frac{1}{2}\nu_2 \le \operatorname{arcosh}(-D_1) + \frac{1}{2}\operatorname{arcosh}((-1)^{k_2} D_2)$. $\square$

---

## 6. Analytic Exclusion of $k_2 = 1$ and Exact Bilayer Theorem ($k_2 = 2$)

For any 2-layer cell $(A, B) \in (0, 1)^2$ (arbitrary sum $S = A + B \in (0, 2)$), set $p = \frac{\pi(A+B)}{2}$ and $m = \frac{\pi(A-B)}{2}$. Direct expansion of $\frac{1}{2}\operatorname{tr}(P_n(B, Z_-) P_n(A, Z_+))$ yields
$$D_n = \cos(n\pi S) - 2h\sin(n\pi A)\sin(n\pi B).$$
Using $\sin(\pi A)\sin(\pi B) = \sin^2 p - \sin^2 m = \cos^2 m - \cos^2 p$ and $\cos(2p) = 2\cos^2 p - 1$ (and similarly at $n = 2$), with $x := \cos^2 m \in [0, 1]$ and $y := \cos^2 p \in [0, 1]$, we obtain the exact identities
$$-D_1 = 1 + 2h x - 2c^2 y, \qquad +D_2 = 1 + 8h x(1 - x) - 8c^2 y(1 - y). \tag{13}$$

**Proposition 6.1 (Analytic bilayer bound for $k_2 = 2$).** *For all $h > 0$ and all $(A, B) \in (0, 2)^2$ with $-D_1 \ge 1$ and $+D_2 \ge 1$,*
$$\operatorname{arcosh}(-D_1) + \frac{1}{2}\operatorname{arcosh}(+D_2) \le \frac{3}{2}\operatorname{arcosh}(B(h)).$$

*Proof.* By (13), since $y \in [0, 1]$, $-D_1 \le 1 + 2h x$ and $+D_2 \le 1 + 8h x(1 - x)$. Define $f(x) := \operatorname{arcosh}(1 + 2hx) + \frac{1}{2}\operatorname{arcosh}(1 + 8hx(1-x))$ on $(0, 1)$. Differentiating gives
$$f'(x) = \sqrt{\frac{h}{x}}\left[\frac{1}{\sqrt{1 + hx}} + \frac{1 - 2x}{\sqrt{(1 - x)(1 + 4hx(1 - x))}}\right].$$
For $x \in (0, 1/2]$, both terms are nonnegative so $f'(x) > 0$. For $x \in (1/2, 1)$, $f'(x)$ has the sign of
$$(1 - x)\big(1 + 4hx(1 - x)\big) - (2x - 1)^2(1 + hx) = (1 + h)\, x(3 - 4x).$$
Thus $f$ is strictly increasing on $(0, 3/4)$ and strictly decreasing on $(3/4, 1)$, attaining its unique global maximum $f(3/4) = \frac{3}{2}\operatorname{arcosh}(1 + \frac{3}{2}h) = \frac{3}{2}\operatorname{arcosh}(B(h))$. $\square$

**Proposition 6.2 (Analytic exclusion of $k_2 = 1$).** *For all $h > 0$, the maximum $J^*$ of (7)–(8) at $k_2 = 1$ satisfies $J^* < \frac{3}{2}\operatorname{arcosh}(B(h))$.*

*Proof.* By Theorem 5.1, $k_2 = 1$ reduces to a 2-layer cell $(A, B) \in (0, 1)^2$ with $-D_1 \ge 1$ and $-D_2 \ge 1$. Note first that for all $h > 0$,
$$\cosh\!\big(2\operatorname{arcosh}(1 + 2h)\big) = 8h^2 + 8h + 1 < \frac{27}{2}h^3 + 27h^2 + \frac{27}{2}h + 1 = \cosh\!\big(3\operatorname{arcosh}(B(h))\big),$$
so $\operatorname{arcosh}(1 + 2h) < \frac{3}{2}\operatorname{arcosh}(B(h))$. If $-D_1 = 1$ or $-D_2 = 1$, then since $-D_1 \le 1 + 2h$ and $-D_2 \le -1 + 2c^2 = 1 + 2h$ by (13), we immediately get $\operatorname{arcosh}(-D_1) + \frac{1}{2}\operatorname{arcosh}(-D_2) \le \operatorname{arcosh}(1+2h) < \frac{3}{2}\operatorname{arcosh}(B(h))$. Otherwise $-D_1 > 1$ and $-D_2 > 1$. Writing $w := 1 - y \in (0, 1)$, (13) gives
$$-D_1 \le 1 + 2h - 2c^2(1 - w) = -1 + 2c^2 w, \qquad -D_2 \le -1 + 8c^2 w(1 - w).$$
On the interval of $w \in (0, 1)$ where both right-hand sides exceed $1$ (which is nonempty only for $h > 1/3$), define $g(w) := \operatorname{arcosh}(-1 + 2c^2 w) + \frac{1}{2}\operatorname{arcosh}(-1 + 8c^2 w(1-w))$. Differentiating yields
$$g'(w) = \frac{c}{\sqrt{w}}\left[\frac{1}{\sqrt{c^2 w - 1}} + \frac{1 - 2w}{\sqrt{(1 - w)(4c^2 w(1 - w) - 1)}}\right].$$
For $w \le 1/2$, $g'(w) > 0$; for $w > 1/2$, $g'(w)$ has the sign of
$$(1 - w)\big(4c^2 w(1 - w) - 1\big) - (2w - 1)^2(c^2 w - 1) = (c^2 - 1)\, w(3 - 4w) = h\, w(3 - 4w).$$
Hence $g$ attains its unique maximum at $w = 3/4$:
$$g(3/4) = \frac{3}{2}\operatorname{arcosh}\!\left(-1 + \frac{3}{2}c^2\right) = \frac{3}{2}\operatorname{arcosh}\!\left(\frac{1 + 3h}{2}\right) < \frac{3}{2}\operatorname{arcosh}\!\left(1 + \frac{3}{2}h\right). \quad \square$$

---

## 7. Arbitrary-Length Four-Layer Bound for $k_2 = 2$ (Lemma B)

It remains to prove the $k_2 = 2$, 4-layer case of Theorem 5.1.

**Lemma B (Arbitrary-length 4-layer bound).** *For every $h \in (0, h_4]$ and every $(l_1, l_2, l_3, l_4) \in (0, 1)^4$ whose half-traces satisfy $X := -D_1 \ge 1$ and $Y := +D_2 \ge 1$,*
$$\operatorname{arcosh}(X) + \frac{1}{2}\operatorname{arcosh}(Y) \le \frac{3}{2}\operatorname{arcosh}(B(h)). \tag{14}$$

### Step 7.1: Exact reduction from 4 variables to 3 variables

Put $A = l_1 + l_3 \in (0, 2)$, $B = l_2 + l_4 \in (0, 2)$, $p = \frac{\pi(A+B)}{2}$, $m = \frac{\pi(A-B)}{2}$, $u_A = \cos(\pi A) = \cos(p+m)$, $u_B = \cos(\pi B) = \cos(p-m)$, and
$$a = \sin(\pi l_1)\sin(\pi l_3) \in \left(0, \frac{1 - u_A}{2}\right], \qquad b = \sin(\pi l_2)\sin(\pi l_4) \in \left(0, \frac{1 - u_B}{2}\right], \qquad P = a b > 0.$$
Comparing $M_n = P_n(l_4, Z_-)P_n(l_3, Z_+)P_n(l_2, Z_-)P_n(l_1, Z_+)$ against the merged bilayer $P_n(B, Z_-)P_n(A, Z_+)$, every term with $0$ or $2$ sine factors is unchanged on merging adjacent equal impedances, while the 4-sine term shifts by $\cosh(4\operatorname{arsinh}\sqrt{h}) - 1 = 8 h c^2$. Using $\cos(\pi l_1)\cos(\pi l_3) = u_A + a$ and $\cos(\pi l_2)\cos(\pi l_4) = u_B + b$ in $\sin(2\pi l_j) = 2\sin(\pi l_j)\cos(\pi l_j)$ yields the exact identities (verified symbolically in `verify_all.py`):
$$X = 1 + 2h\cos^2 m - 2c^2\cos^2 p - 8 h c^2 P, \qquad Y = 1 + 2h\sin^2(2m) - 2c^2\sin^2(2p) + 8 h c^2 P\, R, \tag{15}$$
where $R = 16(u_A + a)(u_B + b) = 16(u_A u_B + P + u_A b + u_B a)$.

By the reflection symmetry $(l_1, l_2, l_3, l_4) \mapsto (1-l_1, 1-l_2, 1-l_3, 1-l_4)$, which sends $(A, B) \mapsto (2-A, 2-B)$ and leaves $(u_A, u_B, a, b, X, Y)$ invariant, we may assume $A + B \le 2$, so $\alpha := p - \frac{\pi}{2} \in (-\frac{\pi}{2}, \frac{\pi}{2}]$, $\cos\alpha \ge 0$, $u_A = -\sin(\alpha + m)$, and $u_B = -\sin(\alpha - m)$. Fix $(A, B, P)$ (fixing $X$) and maximize $R$ over $a \in [\frac{2P}{1-u_B}, \frac{1-u_A}{2}]$ with $b = P/a$:
- **Subcase B1 ($\max(u_A, u_B) \ge 0$):** If $u_A \ge 0$, then $a \mapsto u_B a + u_A P/a$ is convex (second derivative $2 u_A P / a^3 \ge 0$), so $R$ is maximized at an endpoint $a = \frac{1-u_A}{2}$ ($l_1 = l_3$) or $b = \frac{1-u_B}{2}$ ($l_2 = l_4$). If $u_B \ge 0$, symmetrically $b \mapsto u_A b + u_B P/b$ is convex and maximized at an endpoint. By the material-swap symmetry $(l_1, l_3, A) \leftrightarrow (l_2, l_4, B)$, we may assume without loss of generality that $b = \frac{1-u_B}{2}$ ($l_2 = l_4 = B/2$), so $P = \frac{1-u_B}{2} a$ and $P R = 4(1 - u_B^2) a(u_A + a)$.
  - **Pointwise bilayer dominance:** Whenever $u_A + a \le 0$, we have $X \le X|_{a=0}$ and $Y \le Y|_{a=0}$ simultaneously, so (14) follows immediately from Proposition 6.1! We may therefore restrict Subcase B1 to $u_A + a > 0$.
- **Subcase B2 ($u_A < 0$ and $u_B < 0$):** Then $A, B \in (1/2, 3/2)$ and $A + B \in (1, 2]$, so $\alpha \in (0, \pi/2]$ and $|m| < \alpha$; by $A \leftrightarrow B$ symmetry we take $m \in [0, \alpha]$. By AM–GM, $|u_A| b + |u_B| a \ge 2\sqrt{|u_A||u_B| P}$, hence
  $$R = 16\big(|u_A||u_B| + P - (|u_A| b + |u_B| a)\big) \le 16\big(\sqrt{u_A u_B} - \sqrt{P}\big)^2, \qquad P \in \left[0, \frac{(1-u_A)(1-u_B)}{4}\right].$$

### Step 7.2: Non-singular rescaling down to $h = 0$

Since $X \ge 1$ requires $2c^2\sin^2\alpha \le 2h\cos^2 m \le 2h$, setting $s = \sqrt{h} \in (0, \sqrt{h_4}]$ and $\tau = s/c = \sqrt{h/(1+h)}$ allows us to write $\sin\alpha = \tau \xi$ with $\xi \in [-1, 1]$ and $\cos\alpha = \sqrt{1 - \tau^2 \xi^2}$. Dividing $X - 1$ and $Y - 1$ by $2h$ cancels $h$ identically:
$$\tilde X := \frac{X - 1}{2h} = \cos^2 m - \xi^2 - 4 c^2 P \ge 0, \qquad \tilde Y := \frac{Y - 1}{2h} = \sin^2(2m) - 4\xi^2(1 - \tau^2 \xi^2) + 4 c^2 P R \ge 0.$$
Define $\psi(z; h) := \frac{\operatorname{arcosh}(1 + 2h z)}{\sqrt{h}} = \frac{2\operatorname{arsinh}(\sqrt{h z})}{\sqrt{h}}$ for $z \ge 0, h \ge 0$ (with smooth limit $\psi(z; 0) = 2\sqrt{z}$). Then (14) is equivalent to
$$\Psi(\xi, m, a; s) := \Big(\psi(\tilde X; h) - \psi(3/4; h)\Big) + \frac{1}{2}\Big(\psi(\tilde Y; h) - \psi(3/4; h)\Big) \le 0. \tag{16}$$
Moreover, $\psi(z; h) - \psi(3/4; h) = \int_{3/4}^z \frac{dt}{\sqrt{t(1+ht)}}$ is strictly increasing in $z$, increasing in $h$ when $z \le 3/4$, and decreasing in $h$ when $z \ge 3/4$, eliminating $h$-dependency error in interval enclosures.

### Step 7.3: Exact zero-slack local certification at $(\xi, m, a) = (0, -\pi/6, 0)$

In Subcase B1 with $u_A + a \ge 0$, the unique equality point of (16) is $(\xi, m, a) = (0, -\pi/6, 0)$ (corresponding to $(A, B, a) = (1/3, 2/3, 0)$; the twin $(0, +\pi/6, 0)$ has $u_A = -1/2$, so $u_A + a \le 0$ on $a \le 1/2$ and is already covered by pointwise bilayer dominance!). At $(\xi, m, a) = (0, -\pi/6, 0)$, symbolic differentiation (verified in `verify_all.py`) yields $\nabla \Psi = 0$ and exact rank-2 Hessian
$$H = \begin{pmatrix} -\dfrac{8\sqrt{3}}{\sqrt{3h+4}} & 0 & -\dfrac{24\sqrt{h(1+h)}}{\sqrt{3h+4}} \\ 0 & -\dfrac{24\sqrt{3}(1+h)}{(3h+4)^{3/2}} & \dfrac{24(1+h)(3h+2)}{(3h+4)^{3/2}} \\ -\dfrac{24\sqrt{h(1+h)}}{\sqrt{3h+4}} & \dfrac{24(1+h)(3h+2)}{(3h+4)^{3/2}} & -\dfrac{16\sqrt{3}(1+h)(9h^2+12h+2)}{(3h+4)^{3/2}} \end{pmatrix},$$
whose exact kernel vector is $(v_\xi, v_m, 1) = \left(-\sqrt{3h(1+h)},\; \frac{3h+2}{\sqrt{3}},\; 1\right)$. Passing to kernel-adapted coordinates
$$\xi = v_\xi(h)\, a + \tilde\xi, \qquad m = -\frac{\pi}{6} + v_m(h)\, a + \tilde m, \qquad a \ge 0,$$
we have $\Psi(0,0,0) = \Psi_a(0,0,0) = \Psi_{aa}(0,0,0) = \Psi_{\tilde\xi}(0,0,0) = \Psi_{\tilde\xi a}(0,0,0) = \Psi_{\tilde m}(0,0,0) = \Psi_{\tilde m a}(0,0,0) = 0$. Therefore, on any box $B_{\mathrm{loc}} = [-r_\xi, r_\xi] \times [-r_m, r_m] \times [0, r_a]$, Taylor's theorem gives:
- $\Psi(0, 0, a) = \frac{a^3}{6}\Psi_{aaa}(0, 0, \theta_1 a) \le -\frac{c_3}{6} a^3$ if $\Psi_{aaa}(0, 0, a) \le -c_3 < 0$ on $[0, r_a]$;
- $|\Psi_{\tilde\xi}(0, 0, a)| \le \frac{C_\xi}{2} a^2$ and $|\Psi_{\tilde m}(0, 0, a)| \le \frac{C_m}{2} a^2$, where $C_\xi = \max_{[0,r_a]} |\Psi_{\tilde\xi aa}(0,0,a)|$ and $C_m = \max_{[0,r_a]} |\Psi_{\tilde m aa}(0,0,a)|$;
- $\frac{1}{2}(\tilde\xi, \tilde m) H_{\tilde\xi,\tilde m}(\theta_2\tilde\xi, \theta_2\tilde m, a)(\tilde\xi, \tilde m)^\top \le -\frac{\lambda_\xi}{2}\tilde\xi^2 - \frac{\lambda_m}{2}\tilde m^2$ whenever $-H_{\tilde\xi\tilde\xi} - |H_{\tilde\xi\tilde m}| \ge \lambda_\xi > 0$ and $-H_{\tilde m\tilde m} - |H_{\tilde\xi\tilde m}| \ge \lambda_m > 0$ on $B_{\mathrm{loc}}$.

Completing the square yields, for every $(\tilde\xi, \tilde m, a) \in B_{\mathrm{loc}}$,
$$\Psi(\tilde\xi, \tilde m, a) \le -\frac{c_3}{6} a^3 + \frac{C_\xi}{2} a^2 |\tilde\xi| + \frac{C_m}{2} a^2 |\tilde m| - \frac{\lambda_\xi}{2}\tilde\xi^2 - \frac{\lambda_m}{2}\tilde m^2 \le a^3\left(-\frac{c_3}{6} + \left(\frac{C_\xi^2}{8\lambda_\xi} + \frac{C_m^2}{8\lambda_m}\right) a\right) \le 0$$
whenever $r_a \le \frac{c_3/6}{C_\xi^2/(8\lambda_\xi) + C_m^2/(8\lambda_m)}$.

### Step 7.4: Rigorous interval certification of Lemma B

In `verify_all.py`, we split $s = \sqrt{h} \in [0, s_{\max}]$ (with $s_{\max} = \sqrt{14431/10000} > \sqrt{h_4}$) into two bands $[0, 0.75]$ (with $(r_\xi, r_m, r_a) = (0.05, 0.05, 0.07)$) and $[0.75, s_{\max}]$ (with $(r_\xi, r_m, r_a) = (0.04, 0.04, 0.03)$):
1. **Local Box 1** is certified on both bands using exact outward-rounded jet arithmetic (3rd-order jets along $(0,0,a)$ and 2nd-order jets on $B_{\mathrm{loc}}$), yielding safety factors $> 2.5\times$ on Band 0 ($c_3 \ge 7.24$, $r_a^{\mathrm{cert}} \ge 0.182 \ge 0.07$) and $> 6.3\times$ on Band 1 ($c_3 \ge 67.86$, $r_a^{\mathrm{cert}} \ge 0.192 \ge 0.03$).
2. **Global Complement of Subcase B1** (all $(\xi, m, a, s) \in [-1, 1] \times [-\pi, \pi] \times [0, 1] \times [0, s_{\max}]$ outside Local Box 1 with $u_A + a > 0$, $a \le (1-u_A)/2$, $A, B \in [0, 2]$, $\tilde X \ge 0$, $\tilde Y \ge 0$) is certified strictly negative ($\Psi < 0$) by outward-rounded centered-form interval branch-and-bound on both bands.
3. **Subcase B2** ($u_A < 0, u_B < 0$) is certified strictly negative ($\Psi < 0$) over the entire domain $[0, 1] \times [0, \pi/2] \times [0, 1] \times [0, s_{\max}]$ by outward-rounded interval branch-and-bound.

This completes the proof of Lemma B. $\square$

---

## 8. Proof of the Main Theorem

Combining the results above:
1. By Section 1, the 4-equal-layer cell satisfies $W > B(h)$ for all $h > h_4$, so $h_{\mathrm{crit}} \le h_4$.
2. Suppose for contradiction that some finite cell (or measurable control $u \in L^\infty([0,2\pi],[-1,1])$) achieves $W = \min(|D_1|, |D_2|) > B(h)$ at some $h \in (0, h_4]$.
3. By Corollary 2.2 and Proposition 3.1, $D_1 < -B(h) < -1$, $|D_2| > B(h) > 1$, $k_1 = 1$, $\mu_1 + \frac{1}{2}\mu_2 > \frac{3}{2}\operatorname{arcosh}(B(h))$, and either $k_2 = 2$ (forced when $h \le 1/3$) or $k_2 \in \mathbb{Z}_{\ge 1}$ (when $h \in (1/3, h_4]$).
4. If $k_2 \ge 3$ (so $h \in (1/3, h_4]$), Lemma A yields $\mu_1 + \frac{1}{2}\mu_2 < \frac{3}{2}\operatorname{arcosh}(B(h))$, a contradiction.
5. If $k_2 = 1$, Proposition 6.2 yields $\mu_1 + \frac{1}{2}\mu_2 < \frac{3}{2}\operatorname{arcosh}(B(h))$, a contradiction.
6. If $k_2 = 2$, Theorem 5.1 reduces the free-time maximum to a binary cell of at most $4$ layers in $(0, 1)^4$ with $-D_1 \ge 1$ and $+D_2 \ge 1$; Proposition 6.1 (for 2 layers) and Lemma B (for 4 layers) yield $\mu_1 + \frac{1}{2}\mu_2 \le \frac{3}{2}\operatorname{arcosh}(B(h))$, a contradiction.

Hence no finite cell (and no relaxed measurable control) achieves $W > B(h)$ for any $h \in (0, h_4]$. Therefore
$$h_{\mathrm{crit}} = h_4 = \frac{3 + \sqrt{73}}{8}. \qquad \blacksquare$$

*Remark.* Numerical HJB experiments on $\mathbb{T}^2$ indicate that the universal one-turn inequality $\mu_1 + \frac{1}{2}\mu_2 \le \frac{3}{2}\operatorname{arcosh}(B(h))$ for $k_1 = 1$ continues to hold for all $h > 0$ (even beyond $h_4$, where the 4-equal-layer cell wins in the $k_1 = 2$, $D_1 > 0$ branch).

---

## References

1. X. Zhang and Z. Cui, *Attenuating two acoustic harmonics*, repository `DelicateNorman/two-tone-acoustic-threshold` at commit `3ef91402491d567b550652c80b64dee1206b3cb1` (2026).
2. H. B. Al Ba'ba'a and M. Nouh, *The role of frequency and impedance contrasts in bandgap closing and formation patterns of axially-vibrating phononic crystals*, arXiv:2308.00616v3 (2023).
3. F. H. Clarke, *Functional Analysis, Calculus of Variations and Optimal Control*, Graduate Texts in Mathematics 264, Springer (2013), Ch. 22.
