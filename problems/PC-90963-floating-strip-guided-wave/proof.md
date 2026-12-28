# Global Persistence of the Antisymmetric Guided Wave Along a Widening Floating Elastic Strip (PC-90963)

Lemma 4.1 now minimizes the plate form on the finite interval at fixed displacement with free endpoint slopes. The two coth terms give the original strict detuning bound without discarding a centre term. The global theorem and constants in Sections 6–7 are unchanged.

**Verdict: NO.** For every bending stiffness $p > 0$, Poisson ratio $0 < \nu \le 1/2$, positive detuning $0 < \eta < 1$, and half-widths $0 < a_1 < a_2$, if an antisymmetric (odd) guided mode exists at half-width $a_1$, then an odd guided mode also exists at half-width $a_2$. Widening a floating elastic strip at fixed alongshore wavenumber and material parameters can **never** switch off an already existing odd guided wave.

Moreover, for every $(p, \nu, \eta) \in (0, \infty) \times (0, 1/2] \times (0, 1)$, the set of half-widths $a > 0$ admitting an odd guided mode is either **empty** or an **open half-line $(a_*(p, \nu, \eta), \infty)$** with $a_* > 6.36$, and existence at any half-width requires the sharp universal detuning bound
$$\sqrt{\eta} < \sqrt{(1 - \nu)^2 + \nu^2} - (1 - \nu) \le \frac{\sqrt{2} - 1}{2}, \qquad \eta < \frac{3 - 2\sqrt{2}}{4} \approx 0.0428932.$$

---

## 1. Problem Statement and Main Results

Let $a > 0$, $I = (-a, a)$, $p > 0$, $0 < \nu \le 1/2$, and $0 < \eta < 1$. Consider real functions $w \in L^2(\mathbb{R})$ with $w|_I \in H^2(I)$ (allowing jumps across the edges $x = \pm a$). Let $H$ denote the whole-line Fourier multiplier $(1 + k^2)^{-1/2}$, and define the quadratic forms
$$P_\nu(w) = \int_I \left[(w'' - \nu w)^2 + 2(1 - \nu)(w')^2 + (1 - \nu^2) w^2\right] dx,$$
$$E(w) = \|w\|_{L^2(\mathbb{R})}^2 + p P_\nu(w), \qquad M(w) = \langle w, H w\rangle_{L^2(\mathbb{R})} + p(1 - \eta) \|w\|_{L^2(I)}^2,$$
with associated symmetric bilinear forms $E(w, v)$ and $M(w, v)$. An **odd guided mode** at half-width $a$ is a nonzero odd function $w$ ($w(-x) = -w(x)$) satisfying
$$E(w, v) = \lambda M(w, v) \quad \text{for every admissible } v, \qquad \text{for some } 0 < \lambda < 1.$$
Equality at the open-water radiation threshold ($\lambda = 1$) does not count.

**Theorem 1 (Global Persistence and Single-Onset Ray).**
*For all $p > 0$, $0 < \nu \le 1/2$, and $0 < \eta < 1$, let $\Omega(p, \nu, \eta) \subset (0, \infty)$ be the set of half-widths $a > 0$ at which an odd guided mode exists. Then:*
1. *(Persistence)* If $a_1 \in \Omega(p, \nu, \eta)$ and $a_2 > a_1$, then $a_2 \in \Omega(p, \nu, \eta)$.
2. *(Single-onset structure)* $\Omega(p, \nu, \eta)$ is either empty or an open ray $(a_*, \infty)$ with
   $$a_* \ge \frac{1.59}{\nu^2} \ge 6.36.$$

**Theorem 2 (Sharp Universal Detuning Bound).**
*If $\Omega(p, \nu, \eta) \ne \emptyset$ for some $p > 0$ and $0 < \nu \le 1/2$, then*
$$\eta + 2(1 - \nu)\sqrt{\eta} < \nu^2,$$
*equivalently*
$$\sqrt{\eta} < \sqrt{(1 - \nu)^2 + \nu^2} - (1 - \nu) \le 2(\sqrt{2} - 1)\,\nu^2 \le \frac{\sqrt{2} - 1}{2},$$
*and therefore*
$$\eta < 4(3 - 2\sqrt{2})\,\nu^4 \le \frac{3 - 2\sqrt{2}}{4} < 0.042894.$$
*This bound is sharp in the stiff-plate, wide-strip limit $p \to \infty, a \to \infty$.*

### Overview of the Proof Mechanism

Why did the matched ($\eta = 0$) dilation method of Zhang and Cui fail at positive detuning $\eta > 0$? In the slope-reduced score $S(a; p, \nu, \eta) = \nu \tilde{S}(a; \gamma, \eta)$ ($\gamma = 1/p$), differentiating the dilated functional $B_a/s$ multiplies the width derivative $\tilde{S}'(a)$ by $a$ and balances an $O(1)$ boundary-layer bending term against an $O(1)$ bulk detuning term $-2\eta \int_0^a w^2\,dx$ that cancel down to exponentially small order $O(e^{-2 r_1 a})$ as $a \to \infty$.

Our proof eliminates this global cancellation completely via **Noether's spatial Hamiltonian conservation law** for the convergent family of rational lower approximations $Y_{m,-} \le Y$ (even $m \ge 2$):

1. **Convergent rational reduction (§3):** $Y_{m,-} \le Y \le (1 + \frac{1}{m}) Y_{m,-}$ gives $S_{m,-}(a) \le S(a) \le (1 + \frac{1}{m}) S_{m,-}(a)$. Hence proving $S_{m,-}'(a_0) > 0$ at every crossing $S_{m,-}(a_0) = 1$ (for every even $m \ge 2$) implies persistence for every $S_{m,-}$ and therefore for the exact nonlocal score $S(a)$.
2. **Exact Noether center formula (§5):** In scaled coordinates $\mathbf{y} = (g, \tilde{u}, \tilde{v}, \tilde{z}_1, \dots, \tilde{z}_k)^T$ and signature matrix $J = \operatorname{diag}(1, -1, \dots, -1)$, the autonomous auxiliary ODE system $\mathbf{y}'' = A\mathbf{y} - t\mathbf{e}_1$ is $J$-symmetric ($JA = (JA)^T$). Shifting by the constant particular solution $\mathbf{w}(x) = \mathbf{y}(x) - t\mathbf{y}_*$ eliminates the linear forcing identically and yields the exact width derivative at criticality $S_{m,-}(a_0) = 1$:
   $$\frac{2(eg)(Jg)}{\tilde{S}_{m,-}(a_0)^2}\,\tilde{S}_{m,-}'(a_0) = \mathcal{H} := -\mathbf{w}(0)^T (J A)\mathbf{w}(0).$$
3. **Exact $J$-orthogonal slow/fast splitting (§6):** Because $\eta < 4(3-2\sqrt{2})\nu^4 < 0.043$ (Theorem 2, proved by minimizing at fixed endpoint displacement), the dispersion equation $f(\mu) = (2 - \mu) + \frac{\gamma}{Y_{m,-}(-\mu)} - \frac{\eta}{\mu} = 0$ has a slow real root $\mu_1 = r_1^2 \in (0, \frac{\eta}{2-\eta+\gamma/2}) \subset (0, 0.022)$ ($r_1 < 0.1484$). Projecting $\mathbf{w}(x) = \alpha(x)\mathbf{v}_1 + \mathbf{w}_{\text{fast}}(x)$ $J$-orthogonally onto the single slow eigenvector $\mathbf{v}_1$ splits $\mathcal{H}$ with **zero cross term**:
   $$\mathcal{H} = H_{\text{slow}} + H_{\text{fast}}, \qquad H_{\text{slow}} = \mu_1 f'(\mu_1)\,\frac{\alpha(a)^2}{\cosh^2(r_1 a)} > 0.$$
4. **Dimension-free sum-of-squares coercivity & maximum-principle decay (§6–§7):** An exact sum-of-squares identity shows $\mathbf{w}^T \operatorname{Sym}(A)\mathbf{w} \ge 2g^2 + \tilde{u}^2 + \|\tilde{z}\|^2$ for every even $m \ge 2$. On the $J$-orthogonal complement $\mathbf{v}_1^T J \mathbf{w}_f = 0$, Cauchy–Schwarz bounds $\tilde{v}_f^2 \le \frac{1}{150}\mathbf{w}_f^T \operatorname{Sym}(A)\mathbf{w}_f$, giving $\mathbf{w}_f^T \operatorname{Sym}(A)\mathbf{w}_f \ge \sigma^2 \|\mathbf{w}_f\|_2^2$ with $\sigma = 0.996$ uniformly in $m, \gamma, \eta$. The regularized Euclidean norm $r_\varepsilon(x) = \sqrt{\|\mathbf{w}_{\text{fast}}(x)\|_2^2 + \varepsilon^2}$ then yields $\|\mathbf{w}_{\text{fast}}(0)\|_2 \le \|\mathbf{w}_{\text{fast}}(a)\|_2 / \cosh(\sigma a)$ without any diagonalization or eigenvalue count on the fast subspace. Because $a > \max(6.36, 0.592\gamma\mathbf{1}_{\gamma>15})$ and $2(\sigma - r_1) > 1.695$, the fast contribution satisfies $-H_{\text{fast}} / H_{\text{slow}} \le 0.111 < 1$ globally across all parameters.

This also explains the sub-threshold dip certified by Zhang and Cui at $p = 1/10, \eta = 1/25, \nu = 1/2$ ($S(1/2) > 0.405 > 0.357 > S(1)$): at small half-width $a = 1/2$, $\cosh(\sigma a)$ is only $O(1)$ and $H_{\text{fast}} < -H_{\text{slow}}$ produces $\mathcal{H} < 0$. Above onset ($S = 1$), the strip is forced to be wide enough ($a > 6.36$) and detuning small enough ($\eta < 0.043$) that $H_{\text{slow}}$ overwhelms $H_{\text{fast}}$ by orders of magnitude.

---

## 2. Self-Contained Reduction to the Scalar Threshold Score $S(a)$

For completeness we verify the variational threshold reduction (following Zhang and Cui, §§3–5).

### 2.1 Threshold Quadratic Form and Mode Existence

Write $A_{\rm fluid}(w) := \langle w, (1 - H) w\rangle_{L^2(\mathbb{R})} \ge 0$ and $Q(w) := E(w) - M(w)$. Expanding the integrand of $P_\nu(w)$ gives
$$(w'' - \nu w)^2 + 2(1 - \nu)(w')^2 + (1 - \nu^2) w^2 = (w'')^2 + 2(w')^2 + w^2 - 2\nu\bigl(w' w\bigr)'.$$
Integrating over $I = (-a, a)$ and subtracting $M(w) = \langle w, H w\rangle + p(1 - \eta)\int_I w^2\,dx$ yields
$$Q(w) = A_{\rm fluid}(w) + p\left\{\int_{-a}^a \left[(w'')^2 + 2(w')^2 + \eta w^2\right] dx - 2\nu \Bigl[w' w\Bigr]_{-a}^a\right\}. \tag{2.1}$$
For odd $w$, $w'(-x) = w'(x)$ and $w(-x) = -w(x)$, so $[w' w]_{-a}^a = 2 w'(a) w(a)$ and
$$Q(w) = A_{\rm fluid}(w) + 2p\left\{\int_0^a \left[(w'')^2 + 2(w')^2 + \eta w^2\right] dx - 2\nu w'(a) w(a)\right\}. \tag{2.2}$$

**Proposition 2.1.** *An odd guided mode exists at half-width $a$ if and only if there exists an odd admissible $w$ with $Q(w) < 0$.*

*Proof.* ($\Rightarrow$) If $w \ne 0$ is odd and $E(w, v) = \lambda M(w, v)$ with $0 < \lambda < 1$, then $M(w) = \int_{\mathbb{R}} (1+k^2)^{-1/2}|\hat w(k)|^2\,dk + p(1-\eta)\|w\|_{L^2(I)}^2 > 0$, so $Q(w) = E(w) - M(w) = (\lambda - 1) M(w) < 0$.

($\Leftarrow$) Let $\mathcal{V}_{\rm odd} = \{w \in L^2(\mathbb{R}) : w \text{ odd},\, w|_I \in H^2(I)\}$ with norm $\|w\|_{\mathcal{V}}^2 = \|w\|_{L^2(\mathbb{R})}^2 + \|w\|_{H^2(I)}^2$. Since $0 < \nu \le 1/2$, we have $(w'')^2 \le 2(w'' - \nu w)^2 + 2\nu^2 w^2 \le 2(w'' - \nu w)^2 + \frac{1}{2} w^2$, $2(1-\nu) \ge 1$, and $1 - \nu^2 \ge \frac{3}{4}$, so $E(w)$ is equivalent to $\|w\|_{\mathcal{V}}^2$. Also $0 < M(w) \le (1 + p)\|w\|_{L^2(\mathbb{R})}^2 \le (1 + p) E(w)$. Thus $\lambda_* := \inf_{w \in \mathcal{V}_{\rm odd}\setminus\{0\}} E(w)/M(w)$ satisfies $(1+p)^{-1} \le \lambda_* < 1$. Take $w_n \in \mathcal{V}_{\rm odd}$ with $M(w_n) = 1$ and $E(w_n) \to \lambda_*$. Then $(w_n)$ is bounded in $\mathcal{V}_{\rm odd}$; passing to a subsequence, $w_n \rightharpoonup w_*$ weakly in $\mathcal{V}_{\rm odd}$ and, by Rellich–Kondrachov on $I$, $w_n|_I \to w_*|_I$ strongly in $C^1(\bar I)$, so $w_n'(a) w_n(a) \to w_*'(a) w_*(a)$. Writing
$$E(w_n) - \lambda_* M(w_n) = \left[A_{\rm fluid}(w_n) + p\int_I \left((w_n'')^2 + 2(w_n')^2 + \eta w_n^2\right)dx + (1 - \lambda_*) M(w_n)\right] - 4p\nu w_n'(a) w_n(a),$$
the bracketed expression is a continuous nonnegative quadratic form on $\mathcal{V}_{\rm odd}$, hence weakly lower semicontinuous. Taking $\liminf$ gives $E(w_*) - \lambda_* M(w_*) \le 0$. Moreover $w_* \ne 0$: if $w_* = 0$, then $w_n'(a) w_n(a) \to 0$ while the bracketed expression is at least $(1 - \lambda_*) M(w_n) = 1 - \lambda_* > 0$, contradicting $E(w_n) - \lambda_* M(w_n) \to 0$. Thus $w_*$ attains the infimum $\lambda_* \in (0, 1)$ on $\mathcal{V}_{\rm odd}$, giving $E(w_*, v) = \lambda_* M(w_*, v)$ for all odd $v$; by reflection invariance of $E$ and $M$, both sides vanish for every even $v$, so $w_*$ is an odd guided mode. $\square$

### 2.2 Open-Water Elimination and the Score Functional $S(a)$

For an odd $w \in \mathcal{V}_{\rm odd}$, write $g := w'|_{(0, a)} \in H^1(0, a)$, so $w(x) = \int_0^x g(s)\,ds$ on $[0, a]$, $w(a) = Jg := \int_0^a g(s)\,ds$, and $w'(a) = eg := g(a)$. Let $V_0 := \{u \in H^1(0, a) : u(a) = 0\}$, and let $D = -\partial_x^2$ on $V_0$ with quadratic form $\langle u, D u\rangle = \int_0^a (u')^2\,dx$ (Neumann at $0$, Dirichlet at $a$). For $g \in L^2(0, a)$, the solution $v = D^{-1} g \in V_0$ solves $-v'' = g$, $v'(0) = 0$, $v(a) = 0$, so $v'(x) = -\int_0^x g(s)\,ds = -w(x)$ and $\langle g, D^{-1} g\rangle = \int_0^a (v')^2\,dx = \int_0^a w^2\,dx$.

For $u \in V_0$, let $u_0 \in H^1(\mathbb{R})$ be its even extension to $(-a, a)$ extended by zero for $|x| > a$. With the unitary Fourier transform $\widehat{f}(k) = (2\pi)^{-1/2}\int_{\mathbb{R}} f(x) e^{-ikx}\,dx$, define the self-adjoint positive operator $Y$ on $V_0$ by its quadratic form
$$\langle u, Y u\rangle := \frac{1}{2} \int_{\mathbb{R}} \left(1 + k^2 + \sqrt{1 + k^2}\right) |\widehat{u_0}(k)|^2\,dk. \tag{2.3}$$
Since $1 \le \sqrt{1+k^2} \le 1 + \frac{1}{2}k^2$ and $\frac{1}{2}\int_{\mathbb{R}} (2 + k^2)|\widehat{u_0}(k)|^2\,dk = \int_0^a (2u^2 + (u')^2)\,dx$, we have the form-order inequalities
$$2 + D \le Y \le 2 + \frac{3}{2} D \qquad \text{on } V_0. \tag{2.4}$$

**Proposition 2.2.** *For any odd $w_I \in H^2(I)$ with slope $g = w_I'|_{(0, a)} \in H^1(0, a)$,*
$$\inf_{\substack{w \in \mathcal{V}_{\rm odd} \\ w|_I = w_I}} A_{\rm fluid}(w) = 2 \langle g, Y^{-1} g\rangle.$$

*Proof.* Extend $w_I$ by zero outside $I$ to $w_1 \in \mathcal{V}_{\rm odd}$. Let $b(k) := 1 - (1 + k^2)^{-1/2} \in [0, 1)$, let $K := L^2_{\rm odd}(\mathbb{R}, b(k)\,dk)$, and let $W \subset K$ be the closure of $\{\widehat{\psi} : \psi \in L^2_{\rm odd}(\mathbb{R}\setminus I)\}$. The desired infimum is $\operatorname{dist}_K(\widehat{w_1}, W)^2 = \sup_{h \in W^\perp}(2\operatorname{Re}\langle \widehat{w_1}, h\rangle_K - \|h\|_K^2)$. A function $h \in K$ lies in $W^\perp$ iff $\varphi := b h \in L^2_{\rm odd}(\mathbb{R})$ satisfies $\langle \mathcal{F}^{-1}\varphi, \psi\rangle_{L^2(\mathbb{R})} = 0$ for all $\psi \in L^2_{\rm odd}(\mathbb{R}\setminus I)$, i.e. $f := \mathcal{F}^{-1}\varphi \in L^2_{\rm odd}(\mathbb{R})$ is supported in $[-a, a]$. Setting $u_0(x) := -\int_{-a}^x f(s)\,ds$ on $[-a, a]$ and $u_0(x) = 0$ outside $[-a, a]$ gives a bijection between such $f$ and even $u_0 \in H^1(\mathbb{R})$ supported in $[-a, a]$ (equivalently $u = u_0|_{(0, a)} \in V_0$), via $f = -u_0'$. In Fourier space, $b(k) h(k) = \widehat{f}(k) = -ik \widehat{u_0}(k)$, so $h(k) = -ik\widehat{u_0}(k)/b(k)$. Since
$$\frac{k^2}{b(k)} = \frac{k^2\sqrt{1+k^2}}{\sqrt{1+k^2} - 1} = 1 + k^2 + \sqrt{1+k^2},$$
we obtain $\|h\|_K^2 = \int_{\mathbb{R}} \frac{k^2}{b(k)}|\widehat{u_0}(k)|^2\,dk = 2\langle u, Y u\rangle$ (finite for every $u \in V_0$ by (2.4)) and, integrating by parts using $u_0(\pm a) = 0$,
$$\langle \widehat{w_1}, h\rangle_K = \int_{-a}^a w_I(x) f(x)\,dx = -\int_{-a}^a w_I(x) u_0'(x)\,dx = \int_{-a}^a w_I'(x) u_0(x)\,dx = 2\langle g, u\rangle_{L^2(0,a)}.$$
Taking the supremum over $u \in V_0$ gives $\sup_{u \in V_0}(4\langle g, u\rangle - 2\langle u, Y u\rangle) = 2\langle g, Y^{-1} g\rangle$. $\square$

With $\gamma := 1/p > 0$, define the coercive quadratic form on $H^1(0, a)$:
$$B(g) := \int_0^a \bigl((g')^2 + 2g^2\bigr)\,dx + \gamma \langle g, Y^{-1} g\rangle + \eta \langle g, D^{-1} g\rangle. \tag{2.5}$$
By (2.2) and Proposition 2.2, $\inf_{w|_I = w_I} Q(w)/(2p) = B(g) - 2\nu(eg)(Jg)$. Let $g_1, g_2 \in H^1(0, a)$ solve $B(g_1, \phi) = J\phi$ and $B(g_2, \phi) = e\phi$ for all $\phi \in H^1(0, a)$, and define the symmetric positive-definite $2 \times 2$ Gram matrix
$$C_{11} = Jg_1, \qquad C_{12} = eg_1 = Jg_2, \qquad C_{22} = eg_2.$$
The maximum of $2\nu(eg)(Jg) / B(g)$ over $g \in H^1(0, a)\setminus\{0\}$ is the largest eigenvalue of $2\nu \begin{pmatrix} 0 & 1/2 \\ 1/2 & 0 \end{pmatrix} C$ (attained on $\operatorname{span}\{g_1, g_2\}$), namely
$$S(a) = S(a; p, \nu, \eta) := \nu\,\tilde{S}(a; \gamma, \eta), \qquad \tilde{S}(a; \gamma, \eta) := C_{12} + \sqrt{C_{11} C_{22}}. \tag{2.6}$$
Consequently:
$$\text{An odd guided mode exists at half-width } a \iff S(a) > 1 \iff \tilde{S}(a; \gamma, \eta) > \frac{1}{\nu}. \tag{2.7}$$

---

## 3. Convergent Rational Lower Approximations $Y_{m,-}$

For any even integer $m \ge 2$, let $k := m/2$, and for $j = 1, \dots, k$ define
$$\theta_j := \frac{(2j - 1)\pi}{2m} \in \left(0, \frac{\pi}{2}\right), \qquad L_j := \csc\theta_j > 1, \qquad c_j := \frac{2\cot^2\theta_j}{m} > 0. \tag{3.1}$$
For $X = \sqrt{1 + k^2} \ge 1$ and $z = \operatorname{arccoth} X \in (0, \infty]$ (so $e^{2z} = \frac{X+1}{X-1}$), define
$$R_-(X) := X\tanh(mz) = X\,\frac{(X + 1)^m - (X - 1)^m}{(X + 1)^m + (X - 1)^m}, \qquad Y_{m,-}(k) := 1 + k^2 + R_-(\sqrt{1 + k^2}). \tag{3.2}$$

**Lemma 3.1 (Partial Fractions, Uniform Relative Gap, and Score Convergence).**
*For every even $m \ge 2$ and all $k \in \mathbb{R}$:*
1. *(Partial fractions)*
   $$Y_{m,-}(k) = 2 + k^2 + \sum_{j=1}^k c_j \frac{k^2}{k^2 + L_j^2}. \tag{3.3}$$
2. *(Uniform two-sided bound)*
   $$2 + k^2 \le Y_{m,-}(k) \le Y(k) \le \left(1 + \frac{1}{m}\right) Y_{m,-}(k), \qquad Y_{m,-}(k) \le 2 + \frac{3}{2} k^2. \tag{3.4}$$
3. *(Score convergence)* Defining $B_{m,-}(g)$ and $S_{m,-}(a) = \nu \tilde{S}_{m,-}(a)$ by replacing $Y$ with $Y_{m,-}$ in (2.5)–(2.6), we have for every $a > 0$:
   $$S_{m,-}(a) \le S(a) \le \left(1 + \frac{1}{m}\right) S_{m,-}(a). \tag{3.5}$$

*Proof.*
(1) Since $m$ is even, $X((X+1)^m - (X-1)^m)$ and $(X+1)^m + (X-1)^m$ are even polynomials in $X$ of degree $m$, so $R_-(X)$ is a rational function of $k^2 = X^2 - 1$ tending to $m$ as $k^2 \to \infty$ with $R_-(1) = 1$. Its simple poles occur where $(X+1)/(X-1) = e^{i(2j-1)\pi/m} = e^{2i\theta_j}$, i.e. $X = -i\cot\theta_j$, giving $k^2 = X^2 - 1 = -\csc^2\theta_j = -L_j^2$ ($j = 1, \dots, k$). Since $d(k^2)/dX = 2X$ and $(X+1)^m = -(X-1)^m$ at a pole, the residue of $R_-$ in $k^2$ at $-L_j^2$ is
$$2X\,\frac{2X(X+1)^m}{m((X+1)^{m-1} + (X-1)^{m-1})} = \frac{2X^2(X^2 - 1)}{-m} = -\frac{2\cot^2\theta_j}{m}\csc^2\theta_j = -c_j L_j^2.$$
Hence $R_-(X) = 1 + \sum_{j=1}^k c_j \frac{k^2}{k^2 + L_j^2}$ (matching value $1$ at $k^2 = 0$, all residues, and growth at infinity, as $1 + \sum_{j=1}^k c_j = m$). Adding $1 + k^2$ gives (3.3).

(2) Clearly $0 \le \tanh(mz) \le 1$, so $R_-(X) \le X$ and $Y_{m,-}(k) \le Y(k) \le 2 + \frac{3}{2} k^2$. Also $Y_{m,-}(k) \ge 2 + k^2$ by (3.3). For $X > 1$, $e^{2z} = 1 + \frac{2}{X-1} > 1 + \frac{2}{X}$, so Bernoulli's inequality gives $e^{2mz} > 1 + \frac{2m}{X}$. Thus
$$0 \le Y(k) - Y_{m,-}(k) = X\bigl(1 - \tanh(mz)\bigr) = \frac{2X}{e^{2mz} + 1} < \frac{2X}{2 + 2m/X} = \frac{X^2}{X + m} < \frac{X^2}{m} < \frac{Y_{m,-}(k)}{m},$$
proving $Y(k) \le (1 + 1/m) Y_{m,-}(k)$ (with equality at $X = 1$).

(3) Form-order monotonicity of operator inverses gives $(1 + 1/m)^{-1} Y_{m,-}^{-1} \le Y^{-1} \le Y_{m,-}^{-1}$, hence $(1 + 1/m)^{-1} B_{m,-}(g) \le B(g) \le B_{m,-}(g)$ for all $g \in H^1(0, a)$. Taking suprema of $2\nu(eg)(Jg)/B(g)$ yields (3.5). $\square$

**Lemma 3.2 (Exact Kernel Sum Identities).**
*For every even $m \ge 2$ ($k = m/2$):*
$$\sum_{j=1}^k \frac{c_j}{L_j^2} = \frac{1}{2}, \qquad \sum_{j=1}^k \frac{c_j}{L_j^p} \le \frac{1}{2} \quad (\forall\, p \ge 2), \qquad \sum_{j=1}^k \frac{c_j}{L_j^2 - 1} = 1. \tag{3.6}$$

*Proof.* For $1 \le j \le k$, $\theta_{k+1-j} = \frac{(m + 1 - 2j)\pi}{2m} = \frac{\pi}{2} - \theta_j$, so $\cos^2\theta_{k+1-j} = \sin^2\theta_j$. Since $c_j / L_j^2 = \frac{2}{m}\cos^2\theta_j$,
$$2\sum_{j=1}^k \frac{c_j}{L_j^2} = \frac{2}{m}\sum_{j=1}^k \bigl(\cos^2\theta_j + \cos^2\theta_{k+1-j}\bigr) = \frac{2}{m}\sum_{j=1}^k 1 = \frac{2k}{m} = 1,$$
proving $\sum_{j=1}^k c_j / L_j^2 = \frac{1}{2}$. Because $L_j = \csc\theta_j > 1$, $\sum_{j=1}^k c_j / L_j^p \le \sum_{j=1}^k c_j / L_j^2 = \frac{1}{2}$ for all $p \ge 2$. Finally, $L_j^2 - 1 = \cot^2\theta_j$, so $\sum_{j=1}^k \frac{c_j}{L_j^2 - 1} = \sum_{j=1}^k \frac{2}{m} = 1$. $\square$

**Lemma 3.3 (Reduction to Critical Slope Sign of $S_{m,-}$).**
*Fix $p > 0$, $0 < \nu \le 1/2$, $0 < \eta < 1$. Suppose that for every even $m \ge 2$, the function $S_{m,-} \in C^1(0, \infty)$ satisfies $S_{m,-}'(a_0) > 0$ at every $a_0 > 0$ where $S_{m,-}(a_0) = 1$. Then Theorem 1 holds.*

*Proof.* First, for any fixed even $m \ge 2$, if $S_{m,-}(a_1) > 1$ and $S_{m,-}(a_2) \le 1$ for some $a_2 > a_1$, let $a_0 := \min\{a \in [a_1, a_2] : S_{m,-}(a) \le 1\} \in (a_1, a_2]$. By continuity $S_{m,-}(a_0) = 1$ and $S_{m,-}(a) > 1$ on $[a_1, a_0)$, whence $S_{m,-}'(a_0) = \lim_{a \uparrow a_0} \frac{S_{m,-}(a_0) - S_{m,-}(a)}{a_0 - a} \le 0$, contradiction. Thus $S_{m,-}(a_1) > 1 \implies S_{m,-}(a_2) > 1$ for all $a_2 > a_1$.

Now let $a_1 \in \Omega(p, \nu, \eta)$, so $S(a_1) > 1$, and let $a_2 > a_1$. By (3.5), $S_{m,-}(a_1) \ge \frac{m}{m+1} S(a_1) > 1$ for a sufficiently large even integer $m$. By the preceding paragraph $S_{m,-}(a_2) > 1$, so by (3.5) again $S(a_2) \ge S_{m,-}(a_2) > 1$, i.e. $a_2 \in \Omega(p, \nu, \eta)$. Finally, (3.5) and the local boundedness $S_{m,-}(a) \le S_0(a)$ imply $S_{m,-} \to S$ uniformly on compact subsets of $(0, \infty)$, so $S$ is continuous and $\Omega = \{a > 0 : S(a) > 1\}$ is open and upward-closed, hence either empty or an open ray $(a_*, \infty)$. $\square$

---

## 4. Universal A Priori Bounds at Criticality

Throughout §§4–7, fix an even $m \ge 2$, $\gamma = 1/p > 0$, $0 < \nu \le 1/2$, $0 < \eta < 1$, and a critical half-width $a > 0$ such that
$$S_{m,-}(a) = 1 \quad \Longleftrightarrow \quad \tilde{S}_{m,-}(a) = C_{12} + \sqrt{C_{11} C_{22}} = \frac{1}{\nu} \ge 2.$$
(The bounds of Lemma 4.1 and Lemma 4.2 hold identically for $S(a) \ge 1$ as well, proving Theorem 2 simultaneously.)

### 4.1 Proof of Theorem 2 (Sharp Universal Detuning Bound)

**Lemma 4.1.** *If $S(a) \ge 1$ or $S_{m,-}(a) \ge 1$ for some $a > 0, \gamma > 0, 0 < \nu \le 1/2, 0 < \eta < 1$, then*
$$\eta + 2(1 - \nu)\sqrt{\eta} < \nu^2, \tag{4.1}$$
*and consequently*
$$\sqrt{\eta} < 2(\sqrt{2} - 1)\,\nu^2 < 0.8285\,\nu^2 \le 0.2072, \qquad \eta < 4(3 - 2\sqrt{2})\,\nu^4 < 0.6863\,\nu^4 < 0.0429. \tag{4.2}$$

*Proof.* The endpoint derivative at the centre is free. In particular, the old square completion gives a term $-s w'(0)^2$ in the lower bound. Here is a finite-interval minimization that retains this freedom.

For $w(x)=\int_0^x g(t)\,dt$ fix only $W=w(a)$ in addition to $w(0)=0$. Put
$$
 Q[w]=\int_0^a \left((w'')^2+2(w')^2+\eta w^2\right)dx -2\nu W w'(a).
$$
Let $\alpha^2=1-\sqrt{1-\eta}$, $\beta^2=1+\sqrt{1-\eta}$ with $0<\alpha<\beta$, $D=\beta^2-\alpha^2$ and $q=\alpha\beta=\sqrt\eta$. Use the function
$$
 u(x)=\frac{W}{D}\left[(\beta^2-\nu)\frac{\sinh(\alpha x)}{\sinh(\alpha a)}
  +(\nu-\alpha^2)\frac{\sinh(\beta x)}{\sinh(\beta a)}\right].
$$
It solves $u''''-2u''+\eta u=0$ with $u(0)=u''(0)=0$, $u(a)=W$ and $u''(a)=\nu W$. For $v=w-u$, both endpoint values vanish, and the integrated mixed term is $2[u''v']_0^a-2\nu Wv'(a)=0$. Thus
$$
 Q[w]=Q[u]+\int_0^a\left((v'')^2+2(v')^2+\eta v^2\right)dx.
$$
A second integration by parts gives $Q[u]=W[(2-\nu)u'(a)-u'''(a)]$. In particular
$$
 Q[u]=\frac{W^2}{D}\left[\alpha(\beta^2-\nu)^2\coth(\alpha a)
 -\beta(\alpha^2-\nu)^2\coth(\beta a)\right].
$$
The difference of the two coefficients factors as
$$
 \alpha(\beta^2-\nu)^2-\beta(\alpha^2-\nu)^2
 =(\beta-\alpha)\left[q^2+2(1-\nu)q-\nu^2\right],
$$
using $\alpha^2+\beta^2=2$. If the right side is nonnegative, the bracket in the formula for $Q[u]$ is strictly positive since $\coth(\alpha a)>\coth(\beta a)$ and $\beta^2>\nu$. This handles $W\ne0$. For $W=0$ the bulk term alone is strictly positive for every nonzero function. In both cases
$$
 B_{m,-}(g)-2\nu(eg)(Jg)\ \ge\ B(g)-2\nu(eg)(Jg)\ \ge\ Q[w]>0
$$
for every nonzero g. The endpoint quotient attains its positive maximum on the span of the two Riesz representatives for each form. Thus both scores are strictly below one, a contradiction. This proves (4.1).

Solving this quadratic inequality for $\sqrt{\eta} > 0$ gives
$$\sqrt{\eta} < \sqrt{(1 - \nu)^2 + \nu^2} - (1 - \nu) = \frac{\nu^2}{\sqrt{1 - 2\nu + 2\nu^2} + 1 - \nu}.$$
On $(0, 1/2]$, the denominator $\psi(\nu) := \sqrt{1 - 2\nu + 2\nu^2} + 1 - \nu$ has $\psi'(\nu) = \frac{2\nu - 1}{\sqrt{1 - 2\nu + 2\nu^2}} - 1 < 0$, so $\psi(\nu) \ge \psi(1/2) = \frac{1 + \sqrt{2}}{2}$, giving $1/\psi(\nu) \le 2(\sqrt{2} - 1) < 0.8285$. Squaring yields $\eta < 4(3 - 2\sqrt{2})\nu^4 < 0.6863\,\nu^4 < 0.0429$.

*Sharpness of the universal threshold.* If $q^2+2(1-\nu)q-\nu^2<0$, both coth factors tend to one as $a\to\infty$. The bracket is then negative at some finite width. Take $W=1$ and the corresponding u there. Its fluid contribution $\gamma\langle u',Y^{-1}u'\rangle$ tends to zero as $\gamma\downarrow0$ at that fixed width. Hence $S(a)>1$ for some finite p. This proves sharpness over the family without needing an infinite-strip endpoint convention. $\square$

### 4.2 Elementary Gram Matrix and Half-Width Bounds

**Lemma 4.2.** *At criticality $S_{m,-}(a) = 1$ (with $0 < \nu \le 1/2$ and $0 < \eta < 1$), the Gram matrix entries of $B_{m,-}$ satisfy:*
1. *(Lower bound on $C_{22}$)*
   $$C_{22} > \frac{2}{3\,(2 + \gamma + \eta)^{1/4}}. \tag{4.3}$$
2. *(Upper bounds on $C_{11}$)*
   $$C_{11} \le \min\left(\frac{a}{2},\; \frac{1}{\sqrt{2\eta}},\; \frac{2a}{\gamma} + \frac{\sqrt{3}}{2\sqrt{\gamma}}\right). \tag{4.4}$$
3. *(Upper bound on $C_{22}$ and lower bounds on $a$)*
   $$a > \frac{1.59}{\nu^2} \ge 6.36, \qquad C_{22} \le \frac{\coth(\sqrt{2}\,a)}{\sqrt{2}} < 0.708, \tag{4.5}$$
   *and whenever $\gamma > 15$,*
   $$a > \frac{0.148\,\gamma}{\nu^2} \ge 0.592\,\gamma. \tag{4.6}$$

*Proof.*
(1) Test $C_{22} = \sup_{g \ne 0} g(a)^2 / B_{m,-}(g)$ with $g(x) = e^{-\beta(a - x)}$, where $\beta := (2 + \gamma + \eta)^{1/4} > 2^{1/4}$. Then $g(a) = 1$,
$$\int_0^a \bigl((g')^2 + 2g^2\bigr)\,dx = (\beta^2 + 2)\frac{1 - e^{-2\beta a}}{2\beta} < \frac{\beta^2 + 2}{2\beta},$$
and $w(x) = \int_0^x g(s)\,ds = \frac{1}{\beta}(e^{-\beta(a-x)} - e^{-\beta a}) \in [0, \frac{1}{\beta} e^{-\beta(a-x)}]$ satisfies $\langle g, D^{-1} g\rangle = \int_0^a w^2\,dx < \frac{1}{2\beta^3}$. By (3.4), $Y_{m,-} \ge 2 + D > D$, so $\langle g, Y_{m,-}^{-1} g\rangle \le \langle g, D^{-1} g\rangle < \frac{1}{2\beta^3}$. Hence
$$B_{m,-}(g) < \frac{\beta^2 + 2}{2\beta} + \frac{\gamma + \eta}{2\beta^3} = \frac{\beta}{2} + \frac{1}{\beta} + \frac{\beta^4 - 2}{2\beta^3} = \beta + \frac{1}{\beta} - \frac{1}{\beta^3} < \frac{3}{2}\beta,$$
where the last inequality is equivalent to $\beta^4 - 2\beta^2 + 2 = (\beta^2 - 1)^2 + 1 > 0$. This gives (4.3).

(2) For any $g \in H^1(0, a)$ with $w(x) = \int_0^x g(s)\,ds$:
- $B_{m,-}(g) \ge 2\|g\|_2^2$ and $(Jg)^2 \le a\|g\|_2^2$ give $C_{11} \le a/2$.
- $w(a)^2 = \int_0^a (w^2)'\,dx = 2\int_0^a w g\,dx \le 2\|w\|_2 \|g\|_2 \le \frac{1}{\sqrt{2\eta}}(2\|g\|_2^2 + \eta\|w\|_2^2) \le \frac{1}{\sqrt{2\eta}} B_{m,-}(g)$ gives $C_{11} \le (2\eta)^{-1/2}$.
- By (3.4), $Y_{m,-} \le Y_+ := 2 + \frac{3}{2} D$, so $B_{m,-}(g) \ge 2\|g\|_2^2 + \gamma\langle g, Y_+^{-1} g\rangle$. For $\kappa > 0$, set $\psi(x) := 1 - e^{-\kappa(a-x)} \in V_0$. Then $\langle \psi, Y_+ \psi\rangle = \int_0^a (\frac{3}{2}(\psi')^2 + 2\psi^2)\,dx < \frac{3}{4}\kappa + 2a$ (as $0 \le \psi \le 1$). Writing $Jg = \int_0^a g\psi + \int_0^a g e^{-\kappa(a-x)}$ and applying Cauchy–Schwarz to each term,
  $$\left(\int_0^a g\psi\right)^2 \le \left(2a + \frac{3\kappa}{4}\right)\langle g, Y_+^{-1} g\rangle, \qquad \left(\int_0^a g e^{-\kappa(a-x)}\right)^2 < \frac{1}{2\kappa}\|g\|_2^2 = \frac{1}{4\kappa}\bigl(2\|g\|_2^2\bigr).$$
  Using $(X + Y)^2 \le (c_1 + c_2)(X^2/c_1 + Y^2/c_2)$ with $c_1 = (2a + \frac{3}{4}\kappa)/\gamma$ and $c_2 = \frac{1}{4\kappa}$,
  $$(Jg)^2 \le \left(\frac{2a + \frac{3}{4}\kappa}{\gamma} + \frac{1}{4\kappa}\right)\left(\gamma\langle g, Y_+^{-1} g\rangle + 2\|g\|_2^2\right) \le \left(\frac{2a}{\gamma} + \frac{3\kappa}{4\gamma} + \frac{1}{4\kappa}\right) B_{m,-}(g).$$
  Choosing $\kappa = \sqrt{\gamma/3}$ gives $C_{11} \le \frac{2a}{\gamma} + \frac{\sqrt{3}}{2\sqrt{\gamma}}$, proving (4.4).

(3) Comparing $B_{m,-} \ge B_0(g) = \int_0^a ((g')^2 + 2g^2)\,dx$ (whose exact Gram entries are $a/2$, $1/2$, $\coth(\sqrt{2}a)/\sqrt{2}$) yields
$$\frac{1}{\nu} = \tilde{S}_{m,-}(a) \le \frac{1}{2} + \sqrt{\frac{a\coth(\sqrt{2}a)}{2\sqrt{2}}}.$$
Since $x\coth x$ increases on $(0, \infty)$ and $\frac{1}{2} + \sqrt{\frac{6\coth(6\sqrt{2})}{2\sqrt{2}}} < 1.96 < 2 \le \frac{1}{\nu}$, we must have $a > 6$. Hence $C_{22} \le \frac{\coth(\sqrt{2}a)}{\sqrt{2}} < \frac{\coth(6\sqrt{2})}{\sqrt{2}} < 0.708$. Furthermore, for $0 < \nu \le 1/2$, $\frac{1}{\nu} - \frac{1}{2} \ge \frac{3}{4\nu}$, so
$$a \ge \frac{2\sqrt{2}}{\coth(6\sqrt{2})}\left(\frac{1}{\nu} - \frac{1}{2}\right)^2 > \frac{2\sqrt{2}}{\coth(6\sqrt{2})}\cdot\frac{9}{16\nu^2} > \frac{1.5908}{\nu^2} > \frac{1.59}{\nu^2} \ge 6.36,$$
proving (4.5). Finally, by Cauchy–Schwarz $C_{12} \le \sqrt{C_{11} C_{22}}$, so $\frac{1}{\nu} = C_{12} + \sqrt{C_{11} C_{22}} \le 2\sqrt{C_{11} C_{22}}$, i.e. $C_{11} C_{22} \ge \frac{1}{4\nu^2}$. For $\gamma > 15$, substituting (4.4) and $C_{22} < 0.708$ gives
$$\frac{2a}{\gamma} + \frac{\sqrt{3}}{2\sqrt{\gamma}} \ge \frac{1}{4(0.708)\nu^2} > \frac{0.3531}{\nu^2}.$$
Since $\gamma > 15$ and $1/\nu^2 \ge 4$, $\frac{\sqrt{3}}{2\sqrt{\gamma}} < \frac{\sqrt{3}}{2\sqrt{15}} < 0.2237 < \frac{0.0560}{\nu^2}$, so $\frac{2a}{\gamma} > \frac{0.2971}{\nu^2}$, yielding $a > \frac{0.1485\,\gamma}{\nu^2} > \frac{0.148\,\gamma}{\nu^2} \ge 0.592\,\gamma$, proving (4.6). $\square$

---

## 5. Exact ODE System, Real-Analyticity, and Noether Width-Derivative Identity

### 5.1 Auxiliary Local System and Real-Analyticity of $S_{m,-}(a)$

Fix even $m \ge 2$ ($k = m/2$), $\gamma > 0$, $0 < \eta < 1$, and $a > 0$. For forcing $s J + \tau e$ ($s, \tau \in \mathbb{R}$), let $g \in H^1(0, a)$ be the unique solution of $B_{m,-}(g, \phi) = s J\phi + \tau e\phi$ for all $\phi \in H^1(0, a)$. Define $u := Y_{m,-}^{-1} g \in V_0$, $v := D^{-1} g \in V_0$, and for $j = 1, \dots, k$ define $z_j \in H^2(\mathbb{R})$ by $(-\partial_x^2 + L_j^2) z_j = u_0$ on $\mathbb{R}$, i.e.,
$$z_j(x) = \int_{-a}^a \frac{e^{-L_j|x - y|}}{2 L_j}\,u_0(y)\,dy. \tag{5.1}$$
Because $u_0$ is even and supported on $[-a, a]$, each $z_j$ is even ($z_j'(0) = 0$) and satisfies $z_j(x) = z_j(a) e^{-L_j(x - a)}$ for $x \ge a$, hence $z_j'(a) + L_j z_j(a) = 0$. Using $\frac{k^2}{k^2 + L_j^2} = 1 - \frac{L_j^2}{k^2 + L_j^2}$ and Parseval's identity, for every $\psi \in V_0$:
$$\langle u, Y_{m,-} \psi\rangle = \int_0^a \left[u'\psi' + \left(2 + \sum_{j=1}^k c_j\right) u\psi - \sum_{j=1}^k c_j L_j^2 z_j \psi\right] dx, \tag{5.2}$$
and integrating $-z_j'' + L_j^2 z_j = u_0$ against $z_j$ on $(0, \infty)$ gives
$$\int_0^a u z_j\,dx = \int_0^a \bigl((z_j')^2 + L_j^2 z_j^2\bigr)\,dx + L_j z_j(a)^2. \tag{5.3}$$
Consequently, the Euler–Lagrange equations for $(g, u, v, z_1, \dots, z_k)$ form the $n$-component ($n = 3 + k$) constant-coefficient second-order ODE system on $[0, a]$:
$$\begin{aligned}
g'' &= 2g + \gamma u + \eta v - s, & v'' &= -g, \\
u'' &= \Bigl(2 + \sum_{j=1}^k c_j\Bigr) u - g - \sum_{j=1}^k c_j L_j^2 z_j, & z_j'' &= L_j^2 z_j - u \quad (j = 1, \dots, k),
\end{aligned} \tag{5.4}$$
with homogeneous Neumann conditions at the center $x = 0$,
$$g'(0) = u'(0) = v'(0) = z_j'(0) = 0, \tag{5.5}$$
and edge boundary conditions at $x = a$,
$$g'(a) = \tau, \qquad u(a) = 0, \qquad v(a) = 0, \qquad z_j'(a) + L_j z_j(a) = 0. \tag{5.6}$$
Bootstrapping (5.4) shows $(g, u, v, z_1, \dots, z_k) \in C^\infty([0, a])$.

**Lemma 5.1 (Real-Analyticity Without Distinct-Root Assumptions).**
*For fixed even $m \ge 2$, $\gamma > 0$, $0 < \eta < 1$, the Gram entries $C_{11}(a), C_{12}(a), C_{22}(a)$ and score $S_{m,-}(a)$ are real-analytic on $(0, \infty)$.*

*Proof.* Write (5.4) as $y'' = M y - s e_1$. The first-order fundamental matrix $\exp\left(a\begin{pmatrix} 0 & I \\ M & 0 \end{pmatrix}\right)$ is an entire function of $a \in \mathbb{R}$, without any assumption on the Jordan structure of $M$. Evaluating the $n$ linear edge boundary conditions (5.6) on the $n$-parameter family of even solutions satisfying (5.5) yields an $n \times n$ linear system $K(a) y(0) = \text{rhs}(a)$ whose matrix $K(a)$ is entire in $a$. Moreover, $K(a)$ is invertible for every $a > 0$: if $y = (g, u, v, z_1, \dots, z_k)$ solves the homogeneous system ($s = \tau = 0$) with (5.5)–(5.6), then multiplying the four equations of (5.4) by $g, \gamma u, \eta v, \gamma c_j L_j^2 z_j$, integrating over $(0, a)$, and integrating by parts using (5.5)–(5.6) and (5.2)–(5.3) gives $B_{m,-}(g) = 0$, forcing $g \equiv 0$, hence $v \equiv 0$, $u \equiv 0$, and $z_j \equiv 0$. By Cramer's rule, $y(x; a)$ for both basis forcings $(s, \tau) \in \{(1, 0), (0, 1)\}$ is real-analytic in $(x, a)$. Since $C_{11}(a), C_{22}(a) > 0$, $S_{m,-}(a) = \nu(C_{12}(a) + \sqrt{C_{11}(a) C_{22}(a)})$ is real-analytic on $(0, \infty)$. $\square$

### 5.2 Scaled $J$-Symmetric Form and Exact Noether Width-Derivative Identity

Introduce the scaled state vector $\mathbf{y} = (g, \tilde{u}, \tilde{v}, \tilde{z}_1, \dots, \tilde{z}_k)^T \in \mathbb{R}^n$ with
$$\tilde{u} := \sqrt{\gamma}\,u, \qquad \tilde{v} := \sqrt{\eta}\,v, \qquad \tilde{z}_j := L_j\sqrt{\gamma c_j}\,z_j \quad (j = 1, \dots, k). \tag{5.7}$$
Then (5.4) reads $\mathbf{y}'' = A\mathbf{y} - s\mathbf{e}_1$, where $\mathbf{e}_1 = (1, 0, \dots, 0)^T$ and
$$A = \begin{pmatrix} 2 & \sqrt{\gamma} & \sqrt{\eta} & 0 \\ -\sqrt{\gamma} & 2 + \sum_{j=1}^k c_j & 0 & -b^T \\ -\sqrt{\eta} & 0 & 0 & 0 \\ 0 & -b & 0 & \Lambda^2 \end{pmatrix}, \qquad b_j := L_j\sqrt{c_j}, \quad \Lambda := \operatorname{diag}(L_1, \dots, L_k). \tag{5.8}$$
With the signature matrix $J := \operatorname{diag}(+1, -1, -1, \dots, -1) \in \mathbb{R}^{n \times n}$, direct inspection gives
$$J A = \begin{pmatrix} 2 & \sqrt{\gamma} & \sqrt{\eta} & 0 \\ \sqrt{\gamma} & -(2 + \sum_{j=1}^k c_j) & 0 & b^T \\ \sqrt{\eta} & 0 & 0 & 0 \\ 0 & b & 0 & -\Lambda^2 \end{pmatrix} = (J A)^T. \tag{5.9}$$
Notice that $\mathbf{y}_* := (0, 0, \eta^{-1/2}, 0, \dots, 0)^T$ satisfies $A\mathbf{y}_* = \mathbf{e}_1$, $J A \mathbf{y}_* = J \mathbf{e}_1 = \mathbf{e}_1$, and $\mathbf{e}_1^T \mathbf{y}_* = 0$.

Now fix a critical width $a_0 > 0$ where $S_{m,-}(a_0) = 1$ (so $\nu = 1/\tilde{S}_{m,-}(a_0)$). For $a$ in a neighborhood of $a_0$, define
$$t(a) := \sqrt{\frac{C_{22}(a)}{C_{11}(a)}} > 0, \qquad g_a := t(a)\,g_{1,a} + g_{2,a}, \tag{5.10}$$
solving (5.4)–(5.6) with $s = t(a)$ and $\tau = 1$. Then at every $a$ near $a_0$:
$$J_a g_a = t(a) C_{11}(a) + C_{12}(a) = \tilde{S}_{m,-}(a), \qquad e_a g_a = t(a) C_{12}(a) + C_{22}(a) = t(a)\,\tilde{S}_{m,-}(a),$$
$$B_a(g_a) = t(a) J_a g_a + e_a g_a = 2 t(a)\,\tilde{S}_{m,-}(a) = \frac{2(e_a g_a)(J_a g_a)}{\tilde{S}_{m,-}(a)}.$$
At $a = a_0$, write $t := t(a_0)$, $g := g_{a_0}$, $\mathbf{y}(x) := \mathbf{y}_{a_0}(x)$, and define the shifted homogeneous state
$$\mathbf{w}(x) := \mathbf{y}(x) - t\,\mathbf{y}_* = \bigl(g(x),\; \tilde{u}(x),\; \tilde{v}(x) - t/\sqrt{\eta},\; \tilde{z}_1(x), \dots, \tilde{z}_k(x)\bigr)^T. \tag{5.11}$$
Clearly $\mathbf{w}'' = A\mathbf{w}$ on $[0, a_0]$ and $\mathbf{w}'(0) = \mathbf{0}$.

**Proposition 5.2 (Exact Noether Width-Derivative Identity).**
*At any critical width $a_0 > 0$ with $S_{m,-}(a_0) = 1$,*
$$\frac{2(eg)(Jg)}{\tilde{S}_{m,-}(a_0)^2}\,\tilde{S}_{m,-}'(a_0) = \mathcal{H} := -\mathbf{w}(0)^T (J A)\mathbf{w}(0). \tag{5.12}$$

*Proof.* Set $\nu_0 := 1/\tilde{S}_{m,-}(a_0)$ and consider the real-analytic scalar function
$$\Phi(a) := B_a(g_a) - 2\nu_0 (e_a g_a)(J_a g_a) = 2(e_a g_a)(J_a g_a)\left(\frac{1}{\tilde{S}_{m,-}(a)} - \frac{1}{\tilde{S}_{m,-}(a_0)}\right).$$
Differentiating at $a = a_0$ gives
$$\Phi'(a_0) = -\frac{2(eg)(Jg)}{\tilde{S}_{m,-}(a_0)^2}\,\tilde{S}_{m,-}'(a_0). \tag{5.13}$$
On the other hand, using $B_a(g_a) = \int_0^a ((g_a')^2 + 2g_a^2)\,dx + \gamma(2\langle g_a, u_a\rangle - \langle u_a, Y_{m,-} u_a\rangle) + \eta(2\langle g_a, v_a\rangle - \int_0^a (v_a')^2\,dx)$ together with (5.2)–(5.3), change variables to the edge-fixed coordinate $\xi = a - x \in [0, a]$ and write $\hat{y}_a(\xi) := y_a(a - \xi)$ (so $\partial_\xi = -\partial_x$, edge at $\xi = 0$, center at $\xi = a$). Then
$$\Phi(a) = \int_0^a \mathcal{D}\bigl(\hat{y}_a(\xi), \hat{y}_a'(\xi)\bigr)\,d\xi - 2\nu_0 \hat{g}_a(0)\int_0^a \hat{g}_a(\xi)\,d\xi - \gamma\sum_{j=1}^k c_j L_j^3 \hat{z}_{j,a}(0)^2,$$
where the Lagrangian density is
$$\mathcal{D}(\hat{y}, \hat{y}') = \bigl[(\hat{g}')^2 + 2\hat{g}^2\bigr] + \eta\bigl[2\hat{g}\hat{v} - (\hat{v}')^2\bigr] + \gamma\Bigl[2\hat{g}\hat{u} - (\hat{u}')^2 - \bigl(2 + \textstyle\sum c_j\bigr)\hat{u}^2\Bigr] + \gamma\sum_{j=1}^k c_j L_j^2\bigl[2\hat{u}\hat{z}_j - (\hat{z}_j')^2 - L_j^2 \hat{z}_j^2\bigr].$$
Note that at $\xi = 0$ (fixed edge), $\hat{u}_a(0) \equiv 0$, $\hat{v}_a(0) \equiv 0$, $\hat{z}_{j,a}'(0) \equiv L_j \hat{z}_{j,a}(0)$, and at $a = a_0$, $\hat{g}'(0) = -g'(a_0) = -1$, $\nu_0 \int_0^{a_0} \hat{g} = \nu_0 Jg = 1$, and $\nu_0 \hat{g}(0) = \nu_0 eg = t$. At $\xi = a_0$ (center $x = 0$), $\hat{y}'(a_0) = 0$.

Differentiating $\Phi(a)$ at $a = a_0$ via Leibniz's rule (writing $\dot{f}(\xi) := \partial_a \hat{f}_a(\xi)|_{a=a_0}$) and integrating each derivative term by parts on $[0, a_0]$:
- All bulk integrals against $\dot{g}, \dot{u}, \dot{v}, \dot{z}_j$ vanish identically by the ODEs (5.4) (the term $-2\nu_0 \hat{g}(0)\int_0^{a_0}\dot{g} = -2t\int_0^{a_0}\dot{g}$ cancels the forcing $+2t\int_0^{a_0}\dot{g}$ from $-\hat{g}'' + 2\hat{g} + \gamma\hat{u} + \eta\hat{v} = t$).
- All boundary terms at $\xi = a_0$ from integration by parts vanish because $\hat{g}'(a_0) = \hat{u}'(a_0) = \hat{v}'(a_0) = \hat{z}_j'(a_0) = 0$.
- All boundary terms at $\xi = 0$ cancel identically: $\dot{u}(0) = \dot{v}(0) = 0$; $-2\hat{g}'(0)\dot{g}(0) - 2\nu_0(\int_0^{a_0}\hat{g})\dot{g}(0) = (2 - 2)\dot{g}(0) = 0$; and $+2\gamma c_j L_j^2 \hat{z}_j'(0)\dot{z}_j(0) - 2\gamma c_j L_j^3 \hat{z}_j(0)\dot{z}_j(0) = 0$.

Only the upper-limit Leibniz boundary term at $\xi = a_0$ ($x = 0$) survives:
$$\Phi'(a_0) = \mathcal{D}\bigl(\hat{y}_{a_0}(a_0), 0\bigr) - 2 t \hat{g}_{a_0}(a_0) = \mathbf{y}(0)^T (J A)\mathbf{y}(0) - 2 t\,\mathbf{e}_1^T \mathbf{y}(0).$$
Finally, substituting $\mathbf{y}(0) = \mathbf{w}(0) + t\mathbf{y}_*$ and using $J A\mathbf{y}_* = \mathbf{e}_1$ and $\mathbf{y}_*^T \mathbf{e}_1 = 0$,
$$\mathbf{y}(0)^T (J A)\mathbf{y}(0) - 2t\,\mathbf{e}_1^T\mathbf{y}(0) = \mathbf{w}(0)^T(JA)\mathbf{w}(0) + 2t\,\mathbf{w}(0)^T\mathbf{e}_1 - 2t\,\mathbf{e}_1^T\mathbf{w}(0) = \mathbf{w}(0)^T(JA)\mathbf{w}(0).$$
Comparing with (5.13) yields (5.12). $\square$

*(Remark: The spatial Hamiltonian $\mathcal{H}(x) = \mathbf{w}'(x)^T J \mathbf{w}'(x) - \mathbf{w}(x)^T(JA)\mathbf{w}(x)$ is constant on $[0, a_0]$ because $\frac{d}{dx}\mathcal{H}(x) = 2\mathbf{w}'^T J(\mathbf{w}'' - A\mathbf{w}) = 0$. Evaluating at $x = 0$ gives (5.12); evaluating at $x = a_0$ gives $\mathcal{H} = 1 - \eta(Jg)^2 - \gamma u'(a_0)^2 - 2(1-\nu)g(a_0)^2$, showing why $a_0 \mathcal{H}$ suffers $O(1)$ cancellation while $\mathcal{H}(0)$ does not.)*

---

## 6. Exact $J$-Orthogonal Slow/Fast Splitting and Dimension-Free Decay

Define the dispersion function of $A$ on $(0, 1)$ by
$$f(\mu) := (2 - \mu) + \frac{\gamma}{Y_{m,-}(-\mu)} - \frac{\eta}{\mu}, \qquad Y_{m,-}(-\mu) := 2 - \mu - \sum_{j=1}^k \frac{c_j \mu}{L_j^2 - \mu}. \tag{6.1}$$

**Lemma 6.1 (Slow Real Eigenmode $\mu_1$ and Uniform Bounds).**
*At criticality $S_{m,-}(a) = 1$, there exists a real root $\mu_1 = r_1^2$ of $f(\mu) = 0$ satisfying*
$$0 < \mu_1 < \frac{\eta}{2 - \eta + \gamma/2} < 0.022, \qquad 0 < r_1 = \sqrt{\mu_1} < 0.1484. \tag{6.2}$$
*Moreover,*
$$1.966 < Y_{m,-}(-\mu_1) < 2, \qquad 1 < -Y_{m,-}'(-\mu_1) < 1.523, \tag{6.3}$$
*and the explicit vector $\mathbf{v}_1 = (1, v_{1,\tilde{u}}, v_{1,\tilde{v}}, v_{1,\tilde{z}_1}, \dots, v_{1,\tilde{z}_k})^T \in \mathbb{R}^n$ with*
$$v_{1,\tilde{u}} := \frac{\sqrt{\gamma}}{Y_{m,-}(-\mu_1)}, \qquad v_{1,\tilde{v}} := -\frac{\sqrt{\eta}}{\mu_1}, \qquad v_{1,\tilde{z}_j} := \frac{L_j\sqrt{c_j}}{L_j^2 - \mu_1}\,v_{1,\tilde{u}} \tag{6.4}$$
*satisfies $A\mathbf{v}_1 = \mu_1 \mathbf{v}_1$, $\mathbf{v}_1^T J \mathbf{v}_1 = -f'(\mu_1) < 0$, and*
$$1.956 + 0.5\,\gamma < \mu_1 f'(\mu_1) < 2 + 0.52\,\gamma, \qquad v_{1,\tilde{u}}^2 + \|\mathbf{v}_{1,\tilde{z}}\|_2^2 < 0.395\,\gamma. \tag{6.5}$$

*Proof.* On $(0, 1)$, $Y_{m,-}(-\mu)$ is smooth and strictly decreasing from $Y_{m,-}(0) = 2$ to $Y_{m,-}(-1) = 1 - \sum_{j=1}^k \frac{c_j}{L_j^2 - 1} = 0$ (by Lemma 3.2). By Lemma 4.1, $\eta < 0.043$, so $\mu_+ := \frac{\eta}{2 - \eta + \gamma/2} < \frac{0.043}{1.957} < 0.022 < 1$. Clearly $\lim_{\mu \to 0^+} f(\mu) = -\infty$, while since $Y_{m,-}(-\mu_+) < 2$ and $\mu_+ < \eta$,
$$f(\mu_+) > (2 - \mu_+) + \frac{\gamma}{2} - \left(2 - \eta + \frac{\gamma}{2}\right) = \eta - \mu_+ > 0.$$
By the Intermediate Value Theorem there exists $\mu_1 \in (0, \mu_+)$, proving (6.2) (since $\sqrt{0.043/1.957} < 0.1483 < 0.1484$).

By Lemma 3.2 and $L_j > 1 > \mu_1$, for $\mu_1 \in (0, 0.022)$:
$$Y_{m,-}(-\mu_1) \ge 2 - \mu_1 - \frac{\mu_1}{1 - \mu_1}\sum_{j=1}^k \frac{c_j}{L_j^2} > 2 - 0.022 - \frac{0.022}{2(0.978)} > 1.966,$$
$$-Y_{m,-}'(-\mu_1) = 1 + \sum_{j=1}^k \frac{c_j L_j^2}{(L_j^2 - \mu_1)^2} \le 1 + \frac{1}{(1 - \mu_1)^2}\sum_{j=1}^k \frac{c_j}{L_j^2} < 1 + \frac{1}{2(0.978)^2} < 1.523,$$
proving (6.3). Direct multiplication verifies $A\mathbf{v}_1 = \mu_1 \mathbf{v}_1$: row 2 gives $-\sqrt{\eta} = \mu_1 v_{1,\tilde{v}}$; rows $2+j$ give $-L_j\sqrt{c_j} v_{1,\tilde{u}} + L_j^2 v_{1,\tilde{z}_j} = \mu_1 v_{1,\tilde{z}_j}$; row 1 gives $-\sqrt{\gamma} + (2 + \sum c_j - \sum \frac{c_j L_j^2}{L_j^2 - \mu_1}) v_{1,\tilde{u}} = -\sqrt{\gamma} + (Y_{m,-}(-\mu_1) + \mu_1) v_{1,\tilde{u}} = \mu_1 v_{1,\tilde{u}}$; and row 0 gives $2 + \frac{\gamma}{Y_{m,-}(-\mu_1)} - \frac{\eta}{\mu_1} = \mu_1$ by $f(\mu_1) = 0$.

Computing the $J$-norm of $\mathbf{v}_1$:
$$v_{1,\tilde{u}}^2 + \sum_{j=1}^k v_{1,\tilde{z}_j}^2 = \frac{\gamma}{Y_{m,-}(-\mu_1)^2}\left(1 + \sum_{j=1}^k \frac{c_j L_j^2}{(L_j^2 - \mu_1)^2}\right) = \frac{\gamma(-Y_{m,-}'(-\mu_1))}{Y_{m,-}(-\mu_1)^2} < \frac{1.523}{1.966^2}\,\gamma < 0.395\,\gamma,$$
and therefore
$$-\mathbf{v}_1^T J \mathbf{v}_1 = -1 + \frac{\eta}{\mu_1^2} + \frac{\gamma(-Y_{m,-}'(-\mu_1))}{Y_{m,-}(-\mu_1)^2} = f'(\mu_1).$$
Substituting $\frac{\eta}{\mu_1} = 2 - \mu_1 + \frac{\gamma}{Y_{m,-}(-\mu_1)}$ yields
$$\mu_1 f'(\mu_1) = \left(2 - 2\mu_1 + \frac{\gamma}{Y_{m,-}(-\mu_1)}\right) + \mu_1 \frac{\gamma(-Y_{m,-}'(-\mu_1))}{Y_{m,-}(-\mu_1)^2}.$$
By (6.2)–(6.3), the lower bound is $> 2 - 0.044 + \gamma/2 = 1.956 + 0.5\gamma$ (in particular $f'(\mu_1) > 0$), and the upper bound is $< 2 + (\frac{1}{1.966} + \frac{0.022 \cdot 1.523}{1.966^2})\gamma < 2 + 0.52\gamma$, proving (6.5). $\square$

**Lemma 6.2 (Exact $J$-Orthogonal Splitting of $\mathcal{H}$).**
*Define $\alpha(x) := \frac{\mathbf{v}_1^T J \mathbf{w}(x)}{\mathbf{v}_1^T J \mathbf{v}_1} = -\frac{\mathbf{v}_1^T J \mathbf{w}(x)}{f'(\mu_1)}$ and $\mathbf{w}_{\rm fast}(x) := \mathbf{w}(x) - \alpha(x)\mathbf{v}_1$ on $[0, a]$. Then:*
1. $\alpha(x) = \frac{\alpha(a)}{\cosh(r_1 a)}\cosh(r_1 x)$ *for all $x \in [0, a]$.*
2. $\mathbf{w}_{\rm fast}'' = A\mathbf{w}_{\rm fast}$, $\mathbf{w}_{\rm fast}'(0) = \mathbf{0}$, *and* $\mathbf{v}_1^T J \mathbf{w}_{\rm fast}(x) \equiv 0$ *for all $x \in [0, a]$.*
3. *The Hamiltonian splits orthogonally with zero cross term:*
   $$\mathcal{H} = H_{\rm slow} + H_{\rm fast}, \qquad H_{\rm slow} := \mu_1 f'(\mu_1)\,\frac{\alpha(a)^2}{\cosh^2(r_1 a)}, \qquad H_{\rm fast} := -\mathbf{w}_{\rm fast}(0)^T (J A)\mathbf{w}_{\rm fast}(0). \tag{6.6}$$

*Proof.* Using symmetry of $JA$ and $A\mathbf{v}_1 = \mu_1 \mathbf{v}_1$,
$$\alpha''(x) = \frac{\mathbf{v}_1^T J \mathbf{w}''(x)}{\mathbf{v}_1^T J \mathbf{v}_1} = \frac{\mathbf{v}_1^T (JA)\mathbf{w}(x)}{\mathbf{v}_1^T J \mathbf{v}_1} = \frac{(A\mathbf{v}_1)^T J \mathbf{w}(x)}{\mathbf{v}_1^T J \mathbf{v}_1} = \mu_1 \alpha(x),$$
and $\alpha'(0) = 0$ since $\mathbf{w}'(0) = \mathbf{0}$, giving (1). Then $\mathbf{w}_{\rm fast}'' = A\mathbf{w} - \mu_1\alpha\mathbf{v}_1 = A(\mathbf{w} - \alpha\mathbf{v}_1) = A\mathbf{w}_{\rm fast}$, $\mathbf{w}_{\rm fast}'(0) = \mathbf{0}$, and $\mathbf{v}_1^T J \mathbf{w}_{\rm fast} = \mathbf{v}_1^T J \mathbf{w} - \alpha \mathbf{v}_1^T J \mathbf{v}_1 \equiv 0$, giving (2). Finally, $\mathbf{v}_1^T (JA)\mathbf{w}_{\rm fast}(0) = \mu_1 \mathbf{v}_1^T J \mathbf{w}_{\rm fast}(0) = 0$ and $-\mathbf{v}_1^T(JA)\mathbf{v}_1 = -\mu_1 \mathbf{v}_1^T J \mathbf{v}_1 = \mu_1 f'(\mu_1)$, giving (6.6). $\square$

**Lemma 6.3 (Sum-of-Squares Coercivity and Maximum-Principle Decay of $\mathbf{w}_{\rm fast}$).**
*For every vector $\mathbf{w}_f = (g_f, \tilde{u}_f, \tilde{v}_f, \tilde{z}_{f,1}, \dots, \tilde{z}_{f,k})^T \in \mathbb{R}^n$ satisfying $\mathbf{v}_1^T J \mathbf{w}_f = 0$:*
1. *(Exact sum-of-squares)*
   $$\mathbf{w}_f^T \operatorname{Sym}(A)\mathbf{w}_f = 2 g_f^2 + \tilde{u}_f^2 + \|\tilde{z}_f\|_2^2 + \sum_{j=1}^k (L_j^2 - 1)\left(\tilde{z}_{f,j} - \frac{L_j\sqrt{c_j}}{L_j^2 - 1}\,\tilde{u}_f\right)^2 \ge 2 g_f^2 + \tilde{u}_f^2 + \|\tilde{z}_f\|_2^2. \tag{6.7}$$
2. *(Coercivity on $\mathbf{v}_1^\perp$)*
   $$\tilde{v}_f^2 \le \frac{1}{150}\bigl(2 g_f^2 + \tilde{u}_f^2 + \|\tilde{z}_f\|_2^2\bigr) \le \frac{1}{150}\,\mathbf{w}_f^T \operatorname{Sym}(A)\mathbf{w}_f, \qquad \mathbf{w}_f^T \operatorname{Sym}(A)\mathbf{w}_f \ge \sigma^2 \|\mathbf{w}_f\|_2^2 \tag{6.8}$$
   *with $\sigma := 0.996 < \sqrt{150/151}$.*
3. *(Exponential center attenuation)*
   $$\|\mathbf{w}_{\rm fast}(0)\|_2 \le \frac{\|\mathbf{w}_{\rm fast}(a)\|_2}{\cosh(\sigma a)}. \tag{6.9}$$

*Proof.*
(1) From (5.8), $\operatorname{Sym}(A) = \frac{1}{2}(A + A^T)$ has blocks $2$ on $g_f$, $0$ on $\tilde{v}_f$, and $\begin{pmatrix} 2 + \sum c_j & -b^T \\ -b & \Lambda^2 \end{pmatrix}$ on $(\tilde{u}_f, \tilde{z}_f)$. Subtracting $2g_f^2 + \tilde{u}_f^2 + \|\tilde{z}_f\|_2^2$ leaves
$$\Bigl(1 + \sum_{j=1}^k c_j\Bigr)\tilde{u}_f^2 - 2\tilde{u}_f\sum_{j=1}^k L_j\sqrt{c_j}\,\tilde{z}_{f,j} + \sum_{j=1}^k (L_j^2 - 1)\tilde{z}_{f,j}^2.$$
Completing the square in each $\tilde{z}_{f,j}$ (noting $L_j^2 - 1 > 0$) gives a remaining coefficient on $\tilde{u}_f^2$ equal to $1 + \sum_{j=1}^k c_j\left(1 - \frac{L_j^2}{L_j^2 - 1}\right) = 1 - \sum_{j=1}^k \frac{c_j}{L_j^2 - 1} = 0$ by Lemma 3.2, proving (6.7).

(2) Expanding $\mathbf{v}_1^T J \mathbf{w}_f = 0$ using (6.4) gives
$$\frac{\sqrt{\eta}}{\mu_1}\,\tilde{v}_f = -g_f + v_{1,\tilde{u}}\,\tilde{u}_f + \sum_{j=1}^k v_{1,\tilde{z}_j}\,\tilde{z}_{f,j}.$$
By Cauchy–Schwarz and (6.5),
$$\tilde{v}_f^2 \le \frac{\mu_1^2}{\eta}\left(\frac{1}{2} + v_{1,\tilde{u}}^2 + \|\mathbf{v}_{1,\tilde{z}}\|_2^2\right)\bigl(2 g_f^2 + \tilde{u}_f^2 + \|\tilde{z}_f\|_2^2\bigr) < \frac{\mu_1^2}{\eta}\bigl(0.5 + 0.395\,\gamma\bigr)\bigl(2 g_f^2 + \tilde{u}_f^2 + \|\tilde{z}_f\|_2^2\bigr).$$
By (6.2) and $\eta < 0.043$, $\frac{\mu_1^2}{\eta} < \frac{\eta}{(1.957 + 0.5\gamma)^2}$. Writing $x := 1.957 + 0.5\gamma \ge 1.957$, we have $0.5 + 0.395\gamma = 0.79 x - 1.04603$, and for all $x > 0$,
$$\frac{0.79 x - 1.04603}{x^2} \le \frac{0.79^2}{4(1.04603)} < 0.1492.$$
Hence $\frac{\mu_1^2}{\eta}(0.5 + 0.395\gamma) < 0.043 \times 0.1492 < 0.00642 < \frac{1}{150}$, giving the first inequality of (6.8). Consequently $\|\mathbf{w}_f\|_2^2 = (g_f^2 + \tilde{u}_f^2 + \|\tilde{z}_f\|_2^2) + \tilde{v}_f^2 \le (1 + \frac{1}{150})\mathbf{w}_f^T \operatorname{Sym}(A)\mathbf{w}_f$, so $\mathbf{w}_f^T \operatorname{Sym}(A)\mathbf{w}_f \ge \frac{150}{151}\|\mathbf{w}_f\|_2^2 > 0.996^2 \|\mathbf{w}_f\|_2^2$, proving (6.8).

(3) For any $\varepsilon > 0$, set $r_\varepsilon(x) := \sqrt{\|\mathbf{w}_{\rm fast}(x)\|_2^2 + \varepsilon^2} \in C^\infty([0, a])$. Then $r_\varepsilon'(0) = 0$ (since $\mathbf{w}_{\rm fast}'(0) = \mathbf{0}$), and using $\mathbf{w}_{\rm fast}'' = A\mathbf{w}_{\rm fast}$, Cauchy–Schwarz $\|\mathbf{w}_{\rm fast}'\|_2^2 r_\varepsilon^2 \ge \|\mathbf{w}_{\rm fast}'\|_2^2 \|\mathbf{w}_{\rm fast}\|_2^2 \ge (\mathbf{w}_{\rm fast}\cdot\mathbf{w}_{\rm fast}')^2$, and (6.8):
$$r_\varepsilon''(x) = \frac{(\|\mathbf{w}_{\rm fast}'\|_2^2 + \mathbf{w}_{\rm fast}^T \operatorname{Sym}(A)\mathbf{w}_{\rm fast}) r_\varepsilon^2 - (\mathbf{w}_{\rm fast}\cdot\mathbf{w}_{\rm fast}')^2}{r_\varepsilon^3} \ge \frac{\sigma^2(r_\varepsilon^2 - \varepsilon^2)}{r_\varepsilon} = \sigma^2 r_\varepsilon - \frac{\sigma^2\varepsilon^2}{r_\varepsilon} \ge \sigma^2(r_\varepsilon - \varepsilon).$$
Define $h_\varepsilon(x) := r_\varepsilon(x) - \varepsilon - \frac{r_\varepsilon(a) - \varepsilon}{\cosh(\sigma a)}\cosh(\sigma x)$. Then $h_\varepsilon'' - \sigma^2 h_\varepsilon \ge 0$ on $[0, a]$, $h_\varepsilon'(0) = 0$, and $h_\varepsilon(a) = 0$. A strictly positive maximum of $h_\varepsilon$ on $[0, a]$ cannot occur at $a$ (where $h_\varepsilon = 0$), nor in $(0, a)$ (where $h_\varepsilon'' \ge \sigma^2 h_\varepsilon > 0$), nor at $0$ (where $h_\varepsilon'(0) = 0$ and $h_\varepsilon''(0) \ge \sigma^2 h_\varepsilon(0) > 0$). Thus $h_\varepsilon \le 0$ on $[0, a]$. Evaluating at $x = 0$ and letting $\varepsilon \downarrow 0$ gives (6.9). $\square$

---

## 7. Quantitative Closure: $H_{\rm slow} + H_{\rm fast} > 0$ Everywhere

### 7.1 Uniform Edge Bounds on $z_j(a)$, $H_{\rm slow}$, and $H_{\rm fast}$

**Lemma 7.1 (Uniform Bounds on the Auxiliary Edge Traces $z_j(a)$).**
*At criticality $S_{m,-}(a) = 1$,*
$$\sum_{j=1}^k \tilde{z}_j(a)^2 \le \frac{\pi t}{16\nu}, \qquad \left|\frac{\gamma}{Y_{m,-}(-\mu_1)}\sum_{j=1}^k \frac{c_j L_j^2}{L_j^2 - \mu_1}\,z_j(a)\right| < 0.164\sqrt{\frac{\gamma t}{\nu}}. \tag{7.1}$$

*Proof.* Since $u(a) = 0$ and $u_0$ is even on $[-a, a]$, for every $x \in [-a, a]$ we have $|u_0(x)| = |u(|x|)| = |\int_{|x|}^a u'(s)\,ds| \le \sqrt{a - |x|}\,\|u'\|_{L^2(0,a)} \le \sqrt{a - x}\,\|u'\|_{L^2(0,a)}$ (as $a - |x| \le a - x$). Substituting into (5.1) with $y = a - x \in [0, 2a]$,
$$|z_j(a)| \le \frac{\|u'\|_{L^2(0,a)}}{2 L_j}\int_0^\infty e^{-L_j y}\sqrt{y}\,dy = \frac{\sqrt{\pi}}{4 L_j^{5/2}}\,\|u'\|_{L^2(0,a)}.$$
Since $Y_{m,-}(k) \ge k^2$ by (3.4), $\|u'\|_{L^2(0,a)}^2 \le \langle u, Y_{m,-} u\rangle = \langle g, Y_{m,-}^{-1} g\rangle$, so $\gamma\|u'\|_{L^2(0,a)}^2 \le B_{m,-}(g) = \frac{2t}{\nu}$. By Lemma 3.2, $\sum_{j=1}^k c_j/L_j^3 \le \frac{1}{2}$ and $\sum_{j=1}^k c_j/L_j^{5/2} \le \frac{1}{2}$. Therefore
$$\sum_{j=1}^k \tilde{z}_j(a)^2 = \gamma\sum_{j=1}^k c_j L_j^2 z_j(a)^2 \le \frac{\pi}{16}\left(\sum_{j=1}^k \frac{c_j}{L_j^3}\right)\gamma\|u'\|_{L^2(0,a)}^2 \le \frac{\pi}{32}\cdot\frac{2t}{\nu} = \frac{\pi t}{16\nu},$$
and, using $L_j^2 - \mu_1 > (1 - 0.022) L_j^2$ and $Y_{m,-}(-\mu_1) > 1.966$,
$$\left|\frac{\gamma}{Y_{m,-}(-\mu_1)}\sum_{j=1}^k \frac{c_j L_j^2}{L_j^2 - \mu_1}\,z_j(a)\right| \le \frac{\sqrt{\pi}}{4(0.978)(1.966)}\left(\sum_{j=1}^k \frac{c_j}{L_j^{5/2}}\right)\sqrt{\gamma}\sqrt{\frac{2t}{\nu}} = \frac{\sqrt{2\pi}}{8(0.978)(1.966)}\sqrt{\frac{\gamma t}{\nu}} < 0.164\sqrt{\frac{\gamma t}{\nu}},$$
proving (7.1). $\square$

**Lemma 7.2 (Lower Bound on $H_{\rm slow}$ and Upper Bound on $|\alpha(a)|$).**
*At criticality $S_{m,-}(a) = 1$,*
$$0.93\,\frac{t}{\mu_1} < f'(\mu_1)\,\alpha(a) < 1.07\,\frac{t}{\mu_1}, \tag{7.2}$$
*and consequently*
$$H_{\rm slow} > \frac{0.86\,t^2}{(2 + 0.52\,\gamma)\cosh^2(r_1 a)}, \qquad \bigl(2 + 0.79\,\gamma\bigr)\alpha(a)^2 < t^2. \tag{7.3}$$

*Proof.* At $x = a$, we have $w_g(a) = g(a) = t/\nu$, $w_{\tilde{u}}(a) = 0$, $w_{\tilde{v}}(a) = -t/\sqrt{\eta}$, and $w_{\tilde{z}_j}(a) = L_j\sqrt{\gamma c_j}\,z_j(a)$. Evaluating $f'(\mu_1)\alpha(a) = -\mathbf{v}_1^T J \mathbf{w}(a)$ via (6.4) gives
$$f'(\mu_1)\,\alpha(a) = \frac{t}{\mu_1} - g(a) + \frac{\gamma}{Y_{m,-}(-\mu_1)}\sum_{j=1}^k \frac{c_j L_j^2}{L_j^2 - \mu_1}\,z_j(a). \tag{7.4}$$
We bound the two perturbation terms relative to $t/\mu_1$:
1. By (4.2) and (6.2), with $\nu \le 1/2$:
   $$\frac{g(a)}{t/\mu_1} = \frac{\mu_1}{\nu} < \frac{\eta}{\nu(1.957 + 0.5\gamma)} < \frac{0.6863\,\nu^3}{1.957} \le \frac{0.6863}{8(1.957)} < 0.044.$$
2. By (4.3)–(4.4), $t = \sqrt{C_{22}/C_{11}} > \sqrt{\frac{2}{3(2.043 + \gamma)^{1/4}}\cdot\sqrt{2\eta}} = c_0\,\eta^{1/4}(2.043 + \gamma)^{-1/8}$, where $c_0 = \sqrt{2\sqrt{2}/3} > 0.9709$. Together with (7.1) and (6.2),
   $$\frac{0.164\sqrt{\gamma t/\nu}}{t/\mu_1} = \frac{0.164\sqrt{\gamma}\,\mu_1}{\sqrt{\nu t}} < \frac{0.164}{\sqrt{c_0}}\cdot\frac{\gamma^{1/2}(2.043 + \gamma)^{1/16}}{1.957 + 0.5\gamma}\cdot\frac{\eta^{7/8}}{\sqrt{\nu}}.$$
   Setting $y := 1.957 + 0.5\gamma \ge 1.957$, we have $\gamma < 2y$ and $2.043 + \gamma < 2y$, so $\gamma^{1/2}(2.043 + \gamma)^{1/16}/y < 2^{9/16} y^{-7/16} \le 2^{9/16}(1.957)^{-7/16} < 1.101$. By (4.2), $\eta^{7/8}/\sqrt{\nu} < 0.6863^{7/8}\nu^3 \le 0.6863^{7/8}/8 < 0.090$. Multiplying yields
   $$\frac{0.164\sqrt{\gamma t/\nu}}{t/\mu_1} < \frac{0.164}{\sqrt{0.9709}}\times 1.101 \times 0.090 < 0.017.$$

Since $1 - 0.044 - 0.017 = 0.939 > 0.93$ and $1 + 0.044 + 0.017 < 1.07$, (7.4) implies (7.2). From (6.6), (6.5), and (7.2),
$$H_{\rm slow}\cosh^2(r_1 a) = \frac{\mu_1(f'(\mu_1)\alpha(a))^2}{\mu_1 f'(\mu_1)} > \frac{0.93^2\,t^2}{2 + 0.52\gamma} > \frac{0.86\,t^2}{2 + 0.52\gamma}.$$
Likewise, $|\alpha(a)| = \frac{\mu_1 f'(\mu_1)\alpha(a)}{\mu_1 f'(\mu_1)} < \frac{1.07\,t}{1.956 + 0.5\gamma}$. Since $2 + 0.79\gamma < 1.58(1.956 + 0.5\gamma)$,
$$(2 + 0.79\gamma)\alpha(a)^2 < \frac{1.58\cdot 1.07^2}{1.956}\,t^2 < 0.93\,t^2 < t^2,$$
proving (7.3). $\square$

**Lemma 7.3 (Lower Bound on $H_{\rm fast}$).**
*At criticality $S_{m,-}(a) = 1$,*
$$H_{\rm fast} \ge -\bigl(2.42 + 0.5\,\gamma\bigr)\,\frac{\|\mathbf{w}_{\rm fast}(a)\|_2^2}{\cosh^2(\sigma a)}, \qquad \|\mathbf{w}_{\rm fast}(a)\|_2^2 \le \frac{76}{75}\,t^2\left(\frac{2}{\nu^2} + \frac{\pi}{8\nu t} + 1\right). \tag{7.5}$$

*Proof.* For any vector $\mathbf{w} = (g, \tilde{u}, \tilde{v}, \tilde{z})^T \in \mathbb{R}^n$, expanding $-\mathbf{w}^T(JA)\mathbf{w}$ from (5.9) and completing the square first in $\tilde{z}$ (using $b^T \Lambda^{-2} b = \sum_{j=1}^k c_j$) and then in $\tilde{u}$ gives the exact identity
$$\mathbf{w}^T(-JA)\mathbf{w} = -\Bigl(2 + \frac{\gamma}{2}\Bigr)g^2 - 2\sqrt{\eta}\,g\tilde{v} + 2\left(\tilde{u} - \frac{\sqrt{\gamma}}{2} g\right)^2 + \|\Lambda\tilde{z} - \Lambda^{-1} b\tilde{u}\|_2^2.$$
Dropping the two nonnegative squares and applying $|g| \le \|\mathbf{w}\|_2$, $|\tilde{v}| \le \|\mathbf{w}\|_2$, and $2\sqrt{\eta} < 0.415 < 0.42$ (from (4.2)) gives
$$H_{\rm fast} = \mathbf{w}_{\rm fast}(0)^T(-JA)\mathbf{w}_{\rm fast}(0) \ge -(2.42 + 0.5\gamma)\|\mathbf{w}_{\rm fast}(0)\|_2^2.$$
Applying (6.9) yields the first inequality of (7.5).

For the edge norm $\|\mathbf{w}_{\rm fast}(a)\|_2^2$, since $\mathbf{v}_1^T J \mathbf{w}_{\rm fast}(a) = 0$, (6.8) gives $\tilde{v}_f(a)^2 \le \frac{1}{150}(2 g_f(a)^2 + \tilde{u}_f(a)^2 + \|\tilde{z}_f(a)\|_2^2) \le \frac{2}{150}(g_f(a)^2 + \tilde{u}_f(a)^2 + \|\tilde{z}_f(a)\|_2^2)$, so $\|\mathbf{w}_{\rm fast}(a)\|_2^2 \le \frac{76}{75}(g_f(a)^2 + \tilde{u}_f(a)^2 + \|\tilde{z}_f(a)\|_2^2)$. Using $\mathbf{w}_{\rm fast}(a) = \mathbf{w}(a) - \alpha(a)\mathbf{v}_1$, $w_{\tilde{u}}(a) = 0$, and $(x - y)^2 \le 2x^2 + 2y^2$:
$$\begin{aligned}
g_f(a)^2 + \tilde{u}_f(a)^2 + \|\tilde{z}_f(a)\|_2^2
&\le 2 g(a)^2 + 2\|\tilde{z}(a)\|_2^2 + \bigl(2 + v_{1,\tilde{u}}^2 + 2\|\mathbf{v}_{1,\tilde{z}}\|_2^2\bigr)\alpha(a)^2 \\
&\le 2\frac{t^2}{\nu^2} + \frac{\pi t}{8\nu} + (2 + 0.79\gamma)\alpha(a)^2 \le t^2\left(\frac{2}{\nu^2} + \frac{\pi}{8\nu t} + 1\right),
\end{aligned}$$
by (6.5), (7.1), and (7.3). Multiplying by $76/75$ gives (7.5). $\square$

### 7.2 Proof of Theorem 1

Combining (7.3) and (7.5) with $\frac{\cosh(r_1 a)}{\cosh(\sigma a)} = \frac{e^{r_1 a}(1 + e^{-2r_1 a})}{e^{\sigma a}(1 + e^{-2\sigma a})} < 2 e^{-(\sigma - r_1)a}$ and $2(\sigma - r_1) > 2(0.996 - 0.1484) = 1.6952 > 1.695$, we obtain
$$\frac{-H_{\rm fast}}{H_{\rm slow}} < \mathcal{R} := \frac{76/75}{0.86}\,(2.42 + 0.5\gamma)(2 + 0.52\gamma)\left(\frac{2}{\nu^2} + \frac{\pi}{8\nu t} + 1\right)\cdot 4 e^{-1.695\,a}. \tag{7.6}$$
We verify $\mathcal{R} < 1$ in two elementary cases covering all $\gamma > 0$ and $0 < \nu \le 1/2$.

**Case 1: $0 < \gamma \le 15$.**
Here $(2.42 + 0.5\gamma)(2 + 0.52\gamma) \le (9.92)(9.80) < 98$. By (4.3)–(4.4) and $\eta < 0.043$,
$$\frac{1}{t} = \sqrt{\frac{C_{11}}{C_{22}}} < \sqrt{\frac{a}{2}\cdot\frac{3}{2}(17.043)^{1/4}} < 1.24\sqrt{a}.$$
By (4.5), $a > \frac{1.59}{\nu^2} \ge 6.36$, so $\frac{1}{\nu} < \sqrt{a/1.59}$, $\frac{2}{\nu^2} + 1 \le \frac{2.25}{\nu^2} < \frac{2.25}{1.59} a$, and $\frac{\pi}{8\nu t} < \frac{\pi(1.24)}{8\sqrt{1.59}} a$. Summing,
$$\frac{2}{\nu^2} + \frac{\pi}{8\nu t} + 1 < \left(\frac{2.25}{1.59} + \frac{1.24\pi}{8\sqrt{1.59}}\right) a < 1.81\,a.$$
Since $a e^{-1.695 a}$ is strictly decreasing on $[1, \infty)$ and $a > 6.36$,
$$\mathcal{R} < \frac{76/75}{0.86}\cdot 98 \cdot 1.81 \cdot 4 \cdot 6.36\,e^{-1.695 \times 6.36} < 0.111 < 1.$$

**Case 2: $\gamma > 15$.**
Here $(2.42 + 0.5\gamma)(2 + 0.52\gamma) < (\frac{2.42}{15} + 0.5)(\frac{2}{15} + 0.52)\gamma^2 < 0.433\,\gamma^2$. By (4.6), $a > \frac{0.148\,\gamma}{\nu^2} \ge 0.592\,\gamma$. From (4.4), since $\frac{2a}{\gamma} > 1.184$ and $\frac{\sqrt{3}}{2\sqrt{\gamma}} < \frac{\sqrt{3}}{2\sqrt{15}} < 0.224 < 0.2\cdot\frac{2a}{\gamma}$, we have $C_{11} < 2.4\,a/\gamma$. From (4.3), $C_{22} > \frac{2}{3((2.043/15 + 1)\gamma)^{1/4}} > 0.645\,\gamma^{-1/4}$. Hence
$$\frac{1}{t} = \sqrt{\frac{C_{11}}{C_{22}}} < \sqrt{\frac{2.4}{0.645}}\,\gamma^{-3/8}\sqrt{a} < \sqrt{\frac{2.4}{0.645}}\,15^{-3/8}\sqrt{a} < 0.70\sqrt{a}.$$
Since $\frac{1}{\nu^2} < \frac{a}{0.148\,\gamma} < \frac{a}{2.22}$,
$$\frac{2}{\nu^2} + \frac{\pi}{8\nu t} + 1 \le \frac{2.25}{\nu^2} + \frac{0.70\pi}{8\nu}\sqrt{a} < \left(\frac{2.25}{2.22} + \frac{0.70\pi}{8\sqrt{2.22}}\right) a < 1.21\,a.$$
Substituting into (7.6) and using monotonicity of $a e^{-1.695 a}$ for $a > 0.592\gamma > 8.88$,
$$\mathcal{R} < \frac{76/75}{0.86}\cdot 0.433 \cdot 1.21 \cdot 4 \cdot 0.592\,\gamma^3 e^{-1.695 \times 0.592\,\gamma} < 1.464\,\gamma^3 e^{-1.003\,\gamma}.$$
Since $\gamma^3 e^{-1.003\gamma}$ is strictly decreasing on $[3, \infty)$ and $\gamma > 15$,
$$\mathcal{R} < 1.464 \times 15^3 \times e^{-1.003 \times 15} < 0.0015 < 1.$$

In both cases $\mathcal{R} < 1$, hence $\mathcal{H} = H_{\rm slow} + H_{\rm fast} > 0$, so by Proposition 5.2, $\tilde{S}_{m,-}'(a_0) > 0$ at every criticality $S_{m,-}(a_0) = 1$ for every even $m \ge 2$. By Lemma 3.3, Theorem 1 follows. $\square$

---

## 8. Computational Cross-Checks and Verification

Although the proof of Theorems 1 and 2 is completely self-contained and analytic (requiring no computer assistance), every symbolic identity, numerical constant, and intermediate inequality is independently verified by [`verify_all.py`](verify_all.py):

1. **Symbolic verification (SymPy):** verifies the plate integration-by-parts identity (2.1), the fixed-endpoint minimization of Lemma 4.1, the Fourier multiplier identity $k^2 / b(k) = 1 + k^2 + \sqrt{1+k^2}$, the partial-fraction expansion (3.3) for $m = 2, 4, 6, 8$, the exact kernel sum identities (3.6) for even $m \le 64$, the sum-of-squares coercivity identity (6.7), the $J$-symmetry of $JA$, the shift cancellation (5.12), the exact eigenvector relation $A\mathbf{v}_1 = \mu_1\mathbf{v}_1$ with $\mathbf{v}_1^T J\mathbf{v}_1 = -f'(\mu_1)$, and the square completion of $-JA$ in Lemma 7.3.
2. **Certified interval arithmetic (`mpmath.iv`, 80 decimal digits):** certifies every single numerical inequality in Lemmas 4.1–4.2, 6.1, 6.3, 7.1–7.3 and both closure cases ($\mathcal{R} < 0.111 < 1$ for $\gamma \le 15$ and $\mathcal{R} < 0.0015 < 1$ for $\gamma > 15$) with zero floating-point rounding risk.
3. **280-digit ODE verification (`mpmath`):** checks Proposition 5.2 (matching the Noether center formula $-\mathbf{w}(0)^T(JA)\mathbf{w}(0)$ against 100-digit central differences of $\tilde{S}_{m,-}(a)$ to $< 10^{-50}$ relative error), verifies every intermediate bound across $m \in \{2, 4, 8\}$ and $\gamma \in \{10^{-2}, 1, 10, 100\}$ including extreme width $a = 565$ (confirming $\|\mathbf{w}_{\rm fast}(0)\|_2 \approx 7.7 \times 10^{-253} \le \|\mathbf{w}_{\rm fast}(a)\|_2 / \cosh(0.996 a) \approx 3.5 \times 10^{-245}$ with zero roundoff), and confirms the sub-threshold negative-$\mathcal{H}$ mechanism at the proposers' benchmark $(p, \eta, \nu, a) = (1/10, 1/25, 1/2, 1/2)$.
4. **Direct nonlocal discretization cross-check:** independently verifies the two-sided rational score sandwich $S_{m,-}(a) \le S_{\rm direct}(a) \le (1 + 1/m) S_{m,-}(a)$ via a direct displacement/DST-IV open-water discretization (without rational poles or slope reduction) across both the proposers' positive-detuning benchmarks and wide parameter sweeps.

---

## References

1. X. Zhang and Z. Cui, *Can widening a floating strip turn off an odd edge wave?*, Physics Commons PC-90963 / GitHub issue #8626 and pinned repository materials (`DelicateNorman/ice-strip`, commit `2195ca46b6c7ba6ada233d38b46ed7774d8d4cfe`), 2026.
2. R. Porter, *Trapping of waves by thin floating ice floes*, Quart. J. Mech. Appl. Math. (2018), DOI: `10.1093/qjmam/hby014` (accepted manuscript, equations (1)–(7), §2.1, §4).
3. L. D. Zeng, A. A. Korobkin, B. Y. Ni, and Y. Z. Xue, *Flexural-gravity waves in ice channel with a lead*, J. Fluid Mech. 921 (2021), DOI: `10.1017/jfm.2021.335`.
