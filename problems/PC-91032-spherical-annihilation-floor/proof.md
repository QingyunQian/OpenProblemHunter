# Complete Resolution of PC-91032: A Waterbag Minimizes the Spherical Dark Matter Annihilation Signal in Every Aperture

**Verdict: YES.** For every admissible spherical self-consistent equilibrium halo and every circular aperture radius $0 < b < 1$,
$$
J_b(\rho) \ge J_b(\rho_*),
$$
with equality if and only if $\rho = \rho_*$ almost everywhere on $[0, 1]$.

In fact, we prove a strictly stronger **Ball Annihilation Floor** theorem: for every admissible halo $\rho$ and every ball radius $0 < s \le 1$,
$$
B_s(\rho) := 4\pi \int_0^s r^2 \rho(r)^2 \, dr \;\ge\; B_s(\rho_*),
$$
with equality if and only if $\rho = \rho_*$ almost everywhere on $[0, 1]$. Integrating against the nonnegative derivative $-w_b'(s)$ of the nonincreasing aperture weight $w_b(r)$ immediately resolves PC-91032 for every $0 < b < 1$ (and also implies the $b \to 0^+$ central line-of-sight floor $\int_0^1 \rho(r)^2 \, dr \ge \int_0^1 \rho_*(r)^2 \, dr$).

---

## 1. Setup and Statement of Main Results

We adopt the units and normalization of the problem statement ($G = M_{\text{tot}} = R_{\text{halo}} = 1$, $dV = 4\pi r^2 \, dr$). An admissible halo consists of a radial potential $\psi \in C^2[0, 1]$ and a bounded nonnegative Borel distribution function $f(E, j)$ vanishing for $E \le 0$, nondecreasing in relative binding energy $E = \psi(r) - |\mathbf{v}|^2 / 2$ at fixed $j = |\mathbf{x} \times \mathbf{v}|^2 = r^2 v_t^2$, and nonincreasing in $j$ at fixed $E$, satisfying self-consistency:
$$
\rho(r) = \int_{\mathbb{R}^3} f(E, j) \, d^3v, \qquad
M(r) = 4\pi \int_0^r u^2 \rho(u) \, du, \qquad
\psi(r) = \int_r^1 \frac{M(u)}{u^2} \, du, \qquad M(1) = 1.
$$
Because $f \in L^\infty$ and $0 \le \psi(r) \le \psi(0)$, the density satisfies $0 \le \rho(r) \le \frac{4\pi}{3} \|f\|_\infty (2 \psi(r))^{3/2} = O((1 - r)^{3/2})$ near $r = 1$. In particular, $\rho \in L^\infty[0, 1]$, $M \in C^1[0, 1]$ with $M(r) = O(r^3)$ and $M'(r) = 4\pi r^2 \rho(r) = O(r^2)$ as $r \to 0^+$.

The reference waterbag ($n = 3/2$ polytrope) is defined from the regular Lane–Emden solution
$$
U''(t) + \frac{2}{t} U'(t) = -U(t)^{3/2}, \qquad U(0) = 1, \quad U'(0) = 0,
$$
up to its first zero $R \in [3.6537537362189, 3.6537537362194]$, via
$$
A = -\frac{1}{R U'(R)}, \qquad D = \frac{R^2 A}{4\pi}, \qquad p(r) = A U(R r), \qquad \rho_*(r) = D U(R r)^{3/2}, \qquad M_*(r) = -A R r^2 U'(R r).
$$

**Theorem 1 (Ball Annihilation Floor).** *For every admissible halo $\rho$ and every $s \in (0, 1]$,*
$$
B_s(\rho) := 4\pi \int_0^s r^2 \rho(r)^2 \, dr \;\ge\; B_s(\rho_*).
$$
*More precisely, writing $\phi(r) := M(r) / M_*(r)$ on $(0, 1]$, there exist explicit strictly positive constants (verified below with $\alpha = 0.685$ and $\Lambda_{\max} < 0.92$) such that for every $s \in (0, 1)$:*
$$
B_s(\rho) - B_s(\rho_*) \;\ge\; \frac{1 - 0.92}{4\pi} \int_0^s \frac{M_*(r)^2}{r^2} (\phi'(r))^2 \, dr + \frac{1}{2} \int_s^1 \big(-H_s'(r)\big) M_*(r) \left(\int_r^1 \frac{M_*(u)}{u^2} (\phi(u) - \phi(r))^2 \, du\right) dr \;\ge\; 0,
$$
*and for $s = 1$ the same inequality holds with factor $1$ in front of the first integral and with $-H_1'(r) > 0$ on $(0, 1)$. Consequently, $B_s(\rho) = B_s(\rho_*)$ for any single $s \in (0, 1]$ holds if and only if $\rho = \rho_*$ almost everywhere on $[0, 1]$.*

**Corollary 2 (Affirmative Resolution of PC-91032).** *For every admissible halo $\rho$ and every aperture radius $0 < b < 1$,*
$$
J_b(\rho) := 4\pi \int_0^1 r^2 w_b(r) \rho(r)^2 \, dr \;\ge\; J_b(\rho_*), \qquad w_b(r) = \begin{cases} 1, & r \le b, \\ 1 - \sqrt{1 - b^2/r^2}, & r > b, \end{cases}
$$
*with equality if and only if $\rho = \rho_*$ almost everywhere on $[0, 1]$. Furthermore, letting $b \to 0^+$ (or applying layer-cake integration to $1/r^2 = 1 + \int_0^1 \frac{2}{s^3} \mathbf{1}_{r \le s} \, ds$) yields the central line-of-sight floor*
$$
\int_0^1 \rho(r)^2 \, dr \;\ge\; \int_0^1 \rho_*(r)^2 \, dr.
$$

*Proof of Corollary 2 from Theorem 1.* On $[0, 1]$, $w_b$ is continuous, nonnegative, constant ($= 1$) on $[0, b]$, and smooth with $w_b'(s) = -\frac{b^2}{s^3 \sqrt{1 - b^2 / s^2}} < 0$ on $(b, 1]$. Hence for every $r \in [0, 1]$,
$$
w_b(r) = w_b(1) + \int_b^1 \big(-w_b'(s)\big) \mathbf{1}_{r \le s} \, ds.
$$
Multiplying by $4\pi r^2 \rho(r)^2 \ge 0$ (and $4\pi r^2 \rho_*(r)^2 \ge 0$) and applying Tonelli's theorem gives
$$
J_b(\rho) - J_b(\rho_*) = w_b(1) \big[ B_1(\rho) - B_1(\rho_*) \big] + \int_b^1 \frac{b^2}{s^3 \sqrt{1 - b^2/s^2}} \big[ B_s(\rho) - B_s(\rho_*) \big] ds \;\ge\; 0.
$$
Since $w_b(1) = 1 - \sqrt{1 - b^2} > 0$ and each term is nonnegative by Theorem 1, equality forces $B_1(\rho) = B_1(\rho_*)$, hence $\rho = \rho_*$ a.e. on $[0, 1]$. For the central line-of-sight limit, applying the exact same identity to $\frac{1}{r^2} = 1 + \int_0^1 \frac{2}{s^3} \mathbf{1}_{r \le s} \, ds$ gives
$$
4\pi \int_0^1 \rho(r)^2 \, dr - 4\pi \int_0^1 \rho_*(r)^2 \, dr = \big[B_1(\rho) - B_1(\rho_*)\big] + \int_0^1 \frac{2}{s^3} \big[B_s(\rho) - B_s(\rho_*)\big] ds \;\ge\; 0. \qquad \square
$$

---

## 2. Weighted Virial Inequality for Lipschitz Piecewise-$C^1$ Weights

Following Zhang and Cui (2026), Section 3, for any bounded smooth weight $g$ on $(0, 1)$ with $r g'$ bounded, let
$$
H(r) := \frac{6}{5} g(r) + \frac{2}{5} r g'(r).
$$
Stationarity of the collisionless flow along $g(r) \mathbf{x} \cdot \mathbf{v}$ yields the spherical virial identity
$$
\int_0^1 g(r) \frac{M(r)}{r} \, dM(r) = \int_0^1 \big[ g(r) \langle |\mathbf{v}|^2 \rangle + r g'(r) \langle v_r^2 \rangle \big] dM(r),
$$
with vanishing boundary contributions at $r = 0$ (since $M(\varepsilon) = O(\varepsilon^3)$) and $r = 1$ (since $\rho(r) = O((1-r)^{3/2})$ and $|\mathbf{v}|^2 \le 2\psi(r) = O(1-r)$). The monotonicity hypotheses on $f(E, j)$ imply the three local velocity bounds $S := \langle |\mathbf{v}|^2 \rangle \le \frac{6}{5}\psi$, $P := \langle v_r^2 \rangle \ge \frac{1}{3} S$, and $S + P \le \frac{8}{5}\psi$, whence whenever $H(r) \ge 0$ and $g(r) - r g'(r) \ge 0$ hold everywhere on $(0, 1)$,
$$
g S + r g' P \;\le\; H \psi \qquad \Longrightarrow \qquad \mathcal{A}_g(M) := \int_0^1 \left[ H(r) \psi(r) - g(r) \frac{M(r)}{r} \right] dM(r) \;\ge\; 0,
$$
with equality for the waterbag $M_*$.

**Lemma 2.1 (Extension to piecewise-$C^1$ weights and homogeneous form).** *Let $s \in (0, 1)$ and let $g \in C[0, 1]$ be $C^1$ on $(0, s) \cup (s, 1)$ with finite one-sided derivatives $g'(s^-), g'(s^+)$, bounded $g, r g'$ on $(0, 1)$, and*
$$
H(r) > 0, \qquad g(r) - r g'(r) > 0 \qquad \forall r \in (0, 1) \setminus \{s\},
$$
*with both one-sided limits at $s$ strictly positive. Then for every admissible halo $M$ (satisfying $M(0) = 0, M(1) = 1$),*
$$
Q_g(M) := \int_0^1 \left[ H(r) \psi(r) M'(r) - \frac{1}{2} \big(g(r) - r g'(r)\big) \frac{M(r)^2}{r^2} \right] dr \;\ge\; \frac{1}{2} g(1),
$$
*with equality at $M = M_*$.*

*Proof.* For small $\delta > 0$, define a $C^1$ smoothing $g_\delta$ agreeing with $g$ outside $(s - \delta, s + \delta)$ by replacing $g'$ on $[s - \delta, s + \delta]$ with a smooth monotone transition between $g'(s - \delta)$ and $g'(s + \delta)$ adjusted by an $O(\delta)$ bump so that $g_\delta$ matches $g$ at $s \pm \delta$. On $[s - \delta, s + \delta]$, $g_\delta(r) = g(s) + O(\delta)$ and $g_\delta'(r)$ stays within $O(\delta)$ of the closed interval between $g'(s^-)$ and $g'(s^+)$. Because $H = \frac{6}{5} g + \frac{2}{5} r g'$ and $g - r g'$ are affine in $g'$ and strictly positive at both $s^-$ and $s^+$, for all sufficiently small $\delta > 0$ we have $H_\delta > 0$ and $g_\delta - r g_\delta' > 0$ everywhere on $(0, 1)$. Thus $\mathcal{A}_{g_\delta}(M) \ge 0$. Since $dM = 4\pi r^2 \rho(r) dr$ is absolutely continuous with respect to Lebesgue measure and $H_\delta \to H$, $g_\delta \to g$ boundedly pointwise on $[0, 1] \setminus \{s\}$, dominated convergence yields $\mathcal{A}_g(M) \ge 0$.

Finally, because $g$ is continuous at $s$ and $(g(r)/r)' = -(g(r) - r g'(r))/r^2$ on $(0, s) \cup (s, 1)$, integration by parts on $(0, s)$ and $(s, 1)$ (with zero boundary jump at $s$ and $M(0) = O(r^3)$, $M(1) = 1$) gives
$$
\int_0^1 \frac{g(r)}{r} M(r) M'(r) \, dr = \frac{1}{2} g(1) M(1)^2 + \frac{1}{2} \int_0^1 \big(g(r) - r g'(r)\big) \frac{M(r)^2}{r^2} \, dr.
$$
Substituting into $\mathcal{A}_g(M) = \int_0^1 [H \psi M' - (g/r) M M'] dr \ge 0$ gives $Q_g(M) \ge \frac{1}{2} g(1)$, with equality at $M_*$ because $\mathcal{A}_g(M_*) = 0$. $\square$

---

## 3. Exact Two-Function Representation of the Ball Adjoint Weight $g_s$

Fix $s \in (0, 1)$ and set $\tau = R s \in (0, R)$. Let $\mathcal{G}$ denote the symmetric Newtonian potential operator $(\mathcal{G}\eta)(r) = \int_r^1 u^{-2} \left(\int_0^u 4\pi x^2 \eta(x) \, dx\right) du$, and set $W(r) := \frac{3 \rho_*(r)}{2 p(r)} = \frac{3 R^2}{8\pi} \sqrt{U(R r)}$. We seek $Q_s$ solving the adjoint equation for the ball functional $B_s$:
$$
Q_s - \mathcal{G}(W Q_s) = 2 \mathbf{1}_{r \le s} \rho_* - 2 B_s(\rho_*). \tag{1}
$$

Let $L[h] := h'' + \frac{2}{t} h' + \frac{3}{2} \sqrt{U(t)} \, h$ be the linearized radial Lane–Emden operator on $(0, R)$. Two fundamental solutions of $L[h] = 0$ are:
1. $h_0(t) := 4 U(t) + t U'(t)$ (from scaling invariance of Lane–Emden), regular at $t = 0$ with $h_0(0) = 4$, $h_0'(0) = 0$, $h_0(R) = -1/A$, and $h_0'(t) = 3 U'(t) - t U(t)^{3/2}$.
2. $h_1(t)$, the unique solution of $L[h_1] = 0$ satisfying $h_1(R) = 0$, $h_1'(R) = -1$. Note that the regularized variable $\tilde{h}_1(t) := t h_1(t)$ solves the nonsingular linear ODE
$$
\tilde{h}_1''(t) = -\frac{3}{2} \sqrt{U(t)} \, \tilde{h}_1(t), \qquad \tilde{h}_1(R) = 0, \quad \tilde{h}_1'(R) = -R,
$$
which is analytic at $t = 0$. By Abel's identity, $\frac{d}{dt}\big[t^2 (h_0 h_1' - h_0' h_1)\big] = 0$; evaluating at $t = R$ gives the exact Wronskian
$$
t^2 \big(h_0(t) h_1'(t) - h_0'(t) h_1(t)\big) = \frac{R^2}{A} \qquad \forall t \in (0, R],
$$
which in particular implies $\tilde{h}_1(0) = -\frac{R^2}{4 A}$ (matching our interval check).

Let $V_1(t)$ be the unique regular solution of the full-sphere auxiliary ODE
$$
L[V_1] = -3 U(t)^2, \qquad V_1(0) = V_1'(0) = 0.
$$
Because the source $-3 \mathbf{1}_{t \le \tau} U(t)^2$ vanishes identically for $t > \tau$, the unique $C^1[0, R]$ solution $V_s$ of $L[V_s] = -3 \mathbf{1}_{t \le \tau} U^2$ with $V_s(0) = V_s'(0) = 0$ is given explicitly by
$$
V_s(t) = \begin{cases} V_1(t), & 0 \le t \le \tau, \\ \alpha(\tau) h_0(t) + \beta(\tau) h_1(t), & \tau \le t \le R, \end{cases}
$$
where $C^1$-matching at $t = \tau$ via Cramer's rule and the exact Wronskian gives
$$
\beta(\tau) = \frac{A}{R^2} \tau^2 \big(h_0(\tau) V_1'(\tau) - h_0'(\tau) V_1(\tau)\big) = -\frac{3 A}{R^2} \int_0^\tau x^2 U(x)^2 h_0(x) \, dx,
$$
$$
\alpha(\tau) = \frac{A}{R^2} \tau^2 \big(V_1(\tau) h_1'(\tau) - V_1'(\tau) h_1(\tau)\big).
$$
(For $\beta(\tau)$, note that $\frac{d}{dt}[t^2 (h_0 V_1' - h_0' V_1)] = t^2(h_0 L[V_1] - V_1 L[h_0]) = -3 t^2 U^2 h_0$ and vanishes at $t = 0$.)

Define
$$
a_{\text{out}}(\tau) := \frac{2 A}{D} B_s(\rho_*) = \frac{2 A^2}{R} \int_0^\tau x^2 U(x)^3 \, dx > 0, \qquad c_s := a_{\text{out}}(\tau) - \alpha(\tau),
$$
and set
$$
Q_s(r) := \begin{cases} D \big(2 U(t)^{3/2} + V_1(t) + c_s h_0(t)\big), & 0 \le r \le s, \\ D \big(a_{\text{out}}(\tau) h_0(t) + \beta(\tau) h_1(t)\big), & s < r \le 1, \end{cases} \qquad (t = R r).
$$

**Lemma 3.1 (Adjoint identity, zero-mean cancellation, and exact derivative $dc_s/d\tau$).**
1. *$Q_s$ satisfies (1) on $[0, 1]$, and $\int_0^1 r^2 p(r)^{3/2} Q_s(r) \, dr = 0$.*
2. *The virial weight*
$$
g_s(r) := \frac{5}{2 r^3 p(r)^{5/2}} \int_0^r u^2 p(u)^{3/2} Q_s(u) \, du = -\frac{5}{2 r^3 p(r)^{5/2}} \int_r^1 u^2 p(u)^{3/2} Q_s(u) \, du
$$
*is continuous on $[0, 1]$ (including at $r = s$), smooth on $(0, s) \cup (s, 1)$, bounded with bounded $r g_s'$, satisfies $H_s p + g_s r p' = Q_s$ on $(0, 1) \setminus \{s\}$, and obeys the boundary value $g_s(1) = -Q_s(1) = 2 B_s(\rho_*)$ and the jump identity*
$$
H_s(s^-) - H_s(s^+) = \frac{2 \rho_*(s)}{p(s)} = \frac{2 D}{A} \sqrt{U(R s)} > 0.
$$
3. *For every $\tau \in (0, R)$, writing $c_1 := A(2 J_1(\rho_*)/D + V_1(R))$ for the full-sphere constant and $d(\tau) := c_{\tau/R} - c_1$,*
$$
\frac{d c_{\tau/R}}{d\tau} = -\frac{A}{R^2} \tau^2 U(\tau)^2 \big(3 h_1(\tau) - 2 A R U(\tau)\big), \qquad d(\tau) = \frac{A}{R^2} \int_\tau^R x^2 U(x)^2 \big(3 h_1(x) - 2 A R U(x)\big) \, dx. \tag{2}
$$

*Proof.*
1. Put $\Phi_s(r) := Q_s(r) - 2 \mathbf{1}_{r \le s} \rho_*(r) = D (V_s(R r) + c_s h_0(R r))$. Because $V_s \in C^1[0, R]$ with $V_s'(0) = 0$ and $h_1(R) = 0$, we have $\Phi_s \in C^1[0, 1]$, $\Phi_s'(0) = 0$, $\Phi_s(1) = D (\alpha(\tau) + c_s) h_0(R) = D a_{\text{out}}(\tau) (-1/A) = -2 B_s(\rho_*)$, and $\Phi_s'' + \frac{2}{r} \Phi_s' = -4\pi W Q_s$ on $(0, s) \cup (s, 1)$. Integrating $r^2 \Phi_s'$ with zero flux jump at $r = s$ gives $\Phi_s = \mathcal{G}(W Q_s) - 2 B_s(\rho_*)$, which is (1). Pairing (1) with $\rho_*$ in $dV$ and using symmetry of $\mathcal{G}$ with $\mathcal{G} \rho_* = p$ and $p W = \frac{3}{2} \rho_*$ yields
$$
0 = \int_0^1 \rho_* \big(2 \mathbf{1}_{r \le s} \rho_* - 2 B_s(\rho_*)\big) dV = \int_0^1 (\rho_* - p W) Q_s \, dV = -\frac{1}{2} \int_0^1 \rho_* Q_s \, dV.
$$
Since $\rho_* = (D/A^{3/2}) p^{3/2}$, $\int_0^1 r^2 p^{3/2} Q_s \, dr = 0$.
2. Zero-mean cancellation makes the forward and backward integrals defining $g_s$ agree everywhere, so $g_s$ is continuous across $r = s$. Differentiation gives $\frac{6}{5} g_s p + \frac{2}{5} r g_s' p + g_s r p' = Q_s$, i.e. $H_s p + g_s r p' = Q_s$. Since $g_s$ is continuous at $s$ and $Q_s(s^-) - Q_s(s^+) = 2 \rho_*(s)$, $H_s(s^-) - H_s(s^+) = 2\rho_*(s)/p(s)$. Near $r = 1$, $Q_s$ is smooth on $(s, 1]$ with $Q_s(1) = -2 B_s(\rho_*)$; changing variables $v = p(u)/p(r)$ in the backward integral yields $g_s(1) = -Q_s(1) = 2 B_s(\rho_*)$ and finite $H_s(1)$ as in Zhang and Cui Section 8.
3. Differentiating $\alpha(\tau)$ gives $\alpha'(\tau) = \frac{A}{R^2} \tau^2 (V_1 L[h_1] - h_1 L[V_1]) = \frac{3 A}{R^2} \tau^2 U(\tau)^2 h_1(\tau)$, while $a_{\text{out}}'(\tau) = \frac{2 A^2}{R} \tau^2 U(\tau)^3$. Subtracting gives $c_{\tau/R}' = a_{\text{out}}'(\tau) - \alpha'(\tau) = -\frac{A}{R^2} \tau^2 U(\tau)^2 (3 h_1(\tau) - 2 A R U(\tau))$. At $\tau = R$, $h_1(R) = 0$ and $h_1'(R) = -1$ give $\alpha(R) = -A V_1(R)$, so $c_1^{\text{lim}} = \frac{2 A J_1}{D} + A V_1(R) = c_1$; integrating from $\tau$ to $R$ gives (2). Note also that as $\tau \to 0^+$, $V_1 = O(\tau^2)$, $V_1' = O(\tau)$, $h_1 = O(\tau^{-1})$, $h_1' = O(\tau^{-2})$ imply $\alpha(0^+) = 0$ and $a_{\text{out}}(0^+) = 0$, hence $c_{0^+} = 0$ and $d(0^+) = -c_1$. $\square$

### Crucial Separability into Fixed 1D Functions

The entire two-variable family $\{g_s, H_s\}_{s \in (0, 1)}$ separates into **two fixed $s$-independent 1D basis functions** on each side of $r = s$:

- **Outer region $r \in [s, 1]$:** Writing $\kappa(s) := -\beta(R s) / a_{\text{out}}(R s) = \frac{1}{2 A R} \frac{W_{\text{int}}(R s)}{I_1(R s)}$ where $I_1(t) = \int_0^t x^2 U^3 dx$ and $W_{\text{int}}(t) = 3 \int_0^t x^2 U^2 h_0 dx$, we have
$$
\frac{H_s(r)}{a_{\text{out}}(R s)} = H_{\text{out}, 0}(r) + \kappa(s) H_{\text{out}, 1}(r), \qquad
\frac{(g_s - r g_s')(r)}{a_{\text{out}}(R s)} = DG_{\text{out}, 0}(r) + \kappa(s) DG_{\text{out}, 1}(r),
$$
$$
\frac{H_s'(r)}{a_{\text{out}}(R s)} = H_{\text{out}, 0}'(r) + \kappa(s) H_{\text{out}, 1}'(r),
$$
corresponding to $Q_{\text{out}, 0} = D h_0$ and $Q_{\text{out}, 1} = -D h_1$. Since all three expressions are **affine in $\kappa$**, certifying them at the two scalar endpoints $\kappa_- = 0.914$ and $\kappa_+ = 1.221$ across $r \in (0, 1]$ certifies them for **every** $s \in (0, 1)$ and **every** $r \in [s, 1]$ simultaneously.

- **Inner region $r \in [0, s]$:** Writing $c_s = c_1 + d(R s)$, we have
$$
H_s(r) = H_1(r) + d(R s) H_{\text{hom}}(r), \qquad (g_s - r g_s')(r) = DG_1(r) + d(R s) DG_{\text{hom}}(r), \qquad H_s'(r) = H_1'(r) + d(R s) H_{\text{hom}}'(r),
$$
where $(g_1, H_1, DG_1)$ is the full-sphere ($s = 1$) weight and $(g_{\text{hom}}, H_{\text{hom}}, DG_{\text{hom}})$ corresponds to $Q_{\text{hom}} = D h_0$ integrated forward from $0$ via $g_{\text{hom}}(t) = \frac{5 D}{2 A} \frac{M_2(t)}{t^3 U(t)^{5/2}}$, $M_2(t) = \int_0^t x^2 U^{3/2} h_0 \, dx$. Again all expressions are **affine in $d(R s)$**, so checking them at the 1D envelope endpoints $d_{\min}(r) \le d(R s) \le d_{\max}(r)$ ($s \in [r, 1]$) certifies the entire triangle $0 \le r \le s < 1$.

Furthermore, differentiating $H p + g r p' = Q$ and substituting $r g' = \frac{5}{2} H - 3 g$ and $p' + r p'' = -p' - 4\pi r \rho_*$ yields the exact analytic derivative formula (valid on $(0, s) \cup (s, 1)$ for every basis function):
$$
A U(t) \, H'(r) = Q'(r) + R A t U(t)^{3/2} g + \left(4 g - \frac{7}{2} H\right) A R U'(t). \tag{3}
$$

---

## 4. Exact Ground-State Identity and 1D Variational Reduction

**Theorem 4.1 (Exact Ground-State Identity).** *Let $s \in (0, 1]$ and let $g_s, H_s$ be as in Section 3. For every admissible halo $M$ (with $\rho \in L^\infty[0, 1]$, $M(0) = 0$, $M(1) = 1$), define $\phi(r) := M(r) / M_*(r)$ on $(0, 1]$. Then $\phi \in L^\infty(0, 1] \cap C^1(0, 1]$ with $\phi(1) = 1$, $\frac{M_*(r)^2}{r^2} (\phi'(r))^2 \in L^1[0, 1]$, and*
$$
\begin{aligned}
B_s(\rho) - Q_{g_s}(M) &= \frac{1}{4\pi} \int_0^s \frac{M_*(r)^2}{r^2} (\phi'(r))^2 \, dr \\
&\quad + \frac{1}{2} \big(H_s(s^-) - H_s(s^+)\big) M_*(s) \int_s^1 \frac{M_*(u)}{u^2} \big(\phi(u) - \phi(s)\big)^2 \, du \\
&\quad + \frac{1}{2} \int_0^1 \big(-H_s'(r)\big) M_*(r) \left(\int_r^1 \frac{M_*(u)}{u^2} \big(\phi(u) - \phi(r)\big)^2 \, du\right) dr,
\end{aligned} \tag{4}
$$
*(where for $s = 1$ the middle jump term vanishes).*

*Proof.* Set $\delta M(r) := M_*(r) \phi(r)^2 = M(r)^2 / M_*(r)$ for $r \in (0, 1]$ and $\delta M(0) := 0$. Because $\rho \in L^\infty$, $M(r) = O(r^3)$ and $M_*(r) = \frac{4\pi}{3} D r^3 (1 + O(r^2))$ imply $\phi \in L^\infty(0, 1]$, $\delta M \in C^1[0, 1]$ with $\delta M(0) = 0$, and $\delta \rho(r) := \frac{\delta M'(r)}{4\pi r^2} = 2 \phi(r) \rho(r) - \phi(r)^2 \rho_*(r) \in L^\infty[0, 1]$.

Let $B_s(M_1, M_2) := \frac{1}{4\pi} \int_0^s \frac{M_1'(r) M_2'(r)}{r^2} dr$ and $Q_{g_s}(M_1, M_2) := \frac{1}{2} \int_0^1 [ H_s (\psi_{M_1} M_2' + \psi_{M_2} M_1') - (g_s - r g_s') \frac{M_1 M_2}{r^2} ] dr$ be the symmetric bilinear forms of $B_s$ and $Q_{g_s}$.

**Step 1 (Unconstrained Euler–Lagrange identity at $M_*$).** We claim $Q_{g_s}(M_*, \delta M) = B_s(M_*, \delta M)$ for every $\delta M \in C^1[0, 1]$ with $\delta M(0) = 0$ and $\delta \rho = \delta M'/(4\pi r^2) \in L^\infty[0, 1]$ (not requiring $\delta M(1) = 0$). Indeed, integrating $-\int_0^1 (g_s - r g_s') \frac{M_* \delta M}{r^2} dr = \int_0^1 (g_s / r)' M_* \delta M \, dr$ by parts (continuous $g_s$ at $s$, $M_* \delta M / r = O(r^5)$ at $0$, $M_*(1) = 1$, $g_s(1) = 2 B_s(\rho_*)$) yields
$$
2 Q_{g_s}(M_*, \delta M) = 2 B_s(\rho_*) \delta M(1) + \int_0^1 \big(H_s p + g_s r p'\big) \delta M' \, dr + \int_0^1 \big(H_s \delta\psi + g_s r (\delta\psi)'\big) \rho_* \, dV,
$$
where $\delta\psi = \mathcal{G}(\delta\rho)$ satisfies $(\delta\psi)' = -\delta M / r^2$. The middle integral equals $\int_0^1 Q_s \, \delta\rho \, dV$. Integrating $\int_0^1 4\pi r^3 g_s \rho_* (\delta\psi)' dr$ by parts (continuous $g_s$ at $s$, $r^3 \rho_* = O(r^3)$ at $0$, $\rho_*(1) = \delta\psi(1) = 0$) and using $3 g_s + r g_s' = \frac{5}{2} H_s$, $\rho_*' = W p'$, and $W p = \frac{3}{2} \rho_*$ transforms the third integral into
$$
\int_0^1 \left(H_s \rho_* - \frac{5}{2} H_s \rho_* - r g_s W p'\right) \delta\psi \, dV = -\int_0^1 W Q_s \, \delta\psi \, dV = -\int_0^1 \mathcal{G}(W Q_s) \, \delta\rho \, dV.
$$
By the adjoint equation (1),
$$
2 Q_{g_s}(M_*, \delta M) = 2 B_s(\rho_*) \delta M(1) + \int_0^1 \big(2 \mathbf{1}_{r \le s} \rho_* - 2 B_s(\rho_*)\big) \delta\rho \, dV = 2 \int_0^s \rho_* \, \delta\rho \, dV = 2 B_s(M_*, \delta M).
$$

**Step 2 (Pointwise factoring).** Subtracting $0 = B_s(M_*, M_* \phi^2) - Q_{g_s}(M_*, M_* \phi^2)$ from $B_s(M_* \phi) - Q_{g_s}(M_* \phi)$ gives:
- For the $B_s$ part: pointwise algebra $(M_*' \phi + M_* \phi')^2 - M_*' (M_*' \phi^2 + 2 M_* \phi \phi') = M_*^2 (\phi')^2$ yields $\frac{1}{4\pi} \int_0^s \frac{M_*(r)^2}{r^2} (\phi'(r))^2 \, dr$.
- For the $Q_{g_s}$ part: integrating $\int_0^1 H_s \psi_{M_1} M_2' \, dr$ by parts separately on $(0, s)$ and $(s, 1)$ (using $M_2(0) = 0$, $\psi_{M_1}(1) = 0$, and $\psi_{M_1}' = -M_1/r^2$) yields
$$
Q_{g_s}(M_1, M_2) = \int_0^1 \left(H_s - \frac{1}{2}(g_s - r g_s')\right) \frac{M_1 M_2}{r^2} dr
+ \frac{1}{2} \big(H_s(s^-) - H_s(s^+)\big) \big(\psi_{M_1}(s) M_2(s) + \psi_{M_2}(s) M_1(s)\big)
- \frac{1}{2} \int_0^1 H_s'(r) \big(\psi_{M_1}(r) M_2(r) + \psi_{M_2}(r) M_1(r)\big) dr.
$$
(For $s \in (0, 1)$, $H_s' \in L^\infty((0, s) \cup (s, 1))$; for $s = 1$, $H_1'(r) = O((1 - r)^{-1/2}) \in L^1[0, 1]$.) Evaluating $Q_{g_s}(M_* \phi, M_* \phi) - Q_{g_s}(M_*, M_* \phi^2)$, the local $\frac{M_1 M_2}{r^2}$ terms cancel identically, while substituting $\psi_M(r) = \int_r^1 \frac{M(u)}{u^2} du$ and applying Fubini's theorem (justified because $H_s' \in L^1[0, 1]$, $\phi \in L^\infty$, and $M_*(u)/u^2 = O(u)$) produces in every $(r, u)$ pair the algebraic factor
$$
\phi(r)\phi(u) - \frac{1}{2}\big(\phi(r)^2 + \phi(u)^2\big) = -\frac{1}{2}\big(\phi(u) - \phi(r)\big)^2.
$$
Combining both parts gives (4). $\square$

### Reduction of Theorem 1 to Six 1D Inequalities

Assume the following six 1D inequalities hold on $(0, R)$ (all certified with strict margins in Section 5 using `verify_all.py` with $\kappa_- = 0.914$, $\kappa_+ = 1.221$, $\alpha = 0.685$, and $\Lambda_{\text{cap}} = 0.92$):

1. **(Cert 1 — Outer ratio range):** $\kappa(s) \in [\kappa_-, \kappa_+]$ for all $s \in (0, 1]$.
2. **(Cert 2 — Outer admissibility & monotonicity):** For both $\kappa \in \{\kappa_-, \kappa_+\}$ and all $r \in (0, 1]$, $H_{\text{out},\kappa}(r) > 0$, $DG_{\text{out},\kappa}(r) > 0$, and $H_{\text{out},\kappa}'(r) < 0$.
3. **(Cert 3 — Inner basis signs):** For all $r \in (0, 1)$, $H_1'(r) < 0$, $H_{\text{hom}}(r) > 0$, and $H_{\text{hom}}'(r) > 0$.
4. **(Cert 4 — Inner admissibility):** For all $0 \le r \le s < 1$, $H_s(r) > 0$ and $(g_s - r g_s')(r) > 0$ (certified via the 1D envelope $d_{\min}(r) \le d(R s) \le d_{\max}(r)$ for $s \in [r, 1]$).
5. **(Cert 5 — Jump-absorption ratio):** Defining $B_0(x) := \int_0^x H_{\text{hom}}'(r) M_*(r) \, dr = H_{\text{hom}}(x) M_*(x) - \int_0^x H_{\text{hom}}(r) M_*'(r) \, dr$, for all $s \in (0, 1)$,
$$
\tilde{C}_1(s) := \frac{d(R s)_+ \, B_0(s)}{\big(H_s(s^-) - H_s(s^+)\big) M_*(s)} < \alpha = 0.685.
$$
6. **(Cert 6 — 1D Cauchy–Schwarz bound):** Defining $Y_F(x) := \int_0^x \frac{B_0(r)}{r^2} dr$ and $P_{-2}(x) := \int_x^1 \frac{p(u)}{u^2} du$, for all $x \in (0, 1)$,
$$
\Lambda_{\text{magic}}(x) := \frac{2\pi \, d_{\max}(x)}{1 - \alpha} \frac{x^4}{M_*(x)^2} \Big[ P_{-2}(x) B_0(x) + p(x) Y_F(x) \Big] < \Lambda_{\text{cap}} = 0.92 < 1,
$$
where $d_{\max}(x) := \sup_{s \in [x, 1]} d(R s)_+$.

**Proof of Theorem 1 from Certs 1–6.**
- **Case $s = 1$:** By Cert 3, $-H_1'(r) > 0$ everywhere on $(0, 1)$, and $H_1 > 0, DG_1 > 0$ on $(0, 1)$ by Cert 4 (at $s \to 1^-$). Hence Lemma 2.1 gives $Q_{g_1}(M) \ge B_1(\rho_*)$, and Theorem 4.1 gives
$$
B_1(\rho) - B_1(\rho_*) \ge B_1(\rho) - Q_{g_1}(M) = \frac{1}{4\pi} \int_0^1 \frac{M_*(r)^2}{r^2} (\phi'(r))^2 \, dr + \frac{1}{2} \int_0^1 (-H_1'(r)) M_*(r) \int_r^1 \frac{M_*(u)}{u^2} (\phi(u) - \phi(r))^2 \, du \, dr \ge 0.
$$
Equality forces $\phi' \equiv 0$ on $(0, 1)$, hence $\phi \equiv \phi(1) = 1$ and $\rho = \rho_*$ a.e.

- **Case $0 < s < 1$:** By Certs 1, 2, 4, $g_s$ satisfies all hypotheses of Lemma 2.1, so $B_s(\rho) - B_s(\rho_*) \ge B_s(\rho) - Q_{g_s}(M)$. Moreover, by Certs 1–2, $-H_s'(r) > 0$ on $(s, 1)$, so the outer double integral in (4) is nonnegative. On $(0, s)$, Cert 3 implies
$$
H_s'(r) = H_1'(r) + d(R s) H_{\text{hom}}'(r) \le d(R s)_+ H_{\text{hom}}'(r).
$$
Hence the only potentially negative contribution in (4) is bounded in magnitude by
$$
\mathcal{N}_s(\phi) := \frac{1}{2} d(R s)_+ \int_0^s H_{\text{hom}}'(r) M_*(r) \left[ \int_r^s \frac{M_*(u)}{u^2} (\phi(u) - \phi(r))^2 \, du + \int_s^1 \frac{M_*(u)}{u^2} (\phi(u) - \phi(r))^2 \, du \right] dr.
$$
For $r \in (0, s)$ and $u \in (s, 1)$, Young's inequality with $\alpha = 0.685$ gives
$$
(\phi(u) - \phi(r))^2 \le \frac{1}{\alpha} (\phi(u) - \phi(s))^2 + \frac{1}{1 - \alpha} (\phi(s) - \phi(r))^2.
$$
Integrating the first term over $r \in [0, s]$ produces $\frac{1}{2\alpha} d(R s)_+ B_0(s) \int_s^1 \frac{M_*(u)}{u^2} (\phi(u) - \phi(s))^2 \, du$, which by Cert 5 ($\tilde{C}_1(s) < \alpha$) is strictly absorbed by the positive jump term $\frac{1}{2}(H_s(s^-) - H_s(s^+)) M_*(s) \int_s^1 \frac{M_*(u)}{u^2} (\phi(u) - \phi(s))^2 \, du$ in (4). Integrating the second term over $u \in [s, 1]$ uses $\int_s^1 \frac{M_*(u)}{u^2} du = p(s)$, leaving purely inner differences on $(0, s]$:
$$
\mathcal{N}_s^{\text{rem}}(\phi) := \frac{1}{2} d(R s)_+ \int_0^s H_{\text{hom}}'(r) M_*(r) \left[ \int_r^s \frac{M_*(u)}{u^2} (\phi(u) - \phi(r))^2 \, du + \frac{p(s)}{1 - \alpha} (\phi(s) - \phi(r))^2 \right] dr.
$$
For every $0 < r < u \le s$, weighted Cauchy–Schwarz with weight $x^2$ gives
$$
(\phi(u) - \phi(r))^2 = \left(\int_r^u \phi'(x) \, dx\right)^2 \le \left(\int_r^u \frac{dx}{x^2}\right) \left(\int_r^u x^2 (\phi'(x))^2 \, dx\right) = \left(\frac{1}{r} - \frac{1}{u}\right) \int_r^u x^2 (\phi'(x))^2 \, dx.
$$
Substituting this into $\mathcal{N}_s^{\text{rem}}(\phi)$ and applying Tonelli's theorem (all factors are nonnegative by Cert 3) gives
$$
\mathcal{N}_s^{\text{rem}}(\phi) \le \int_0^s \Lambda(s, x) \, \frac{1}{4\pi} \frac{M_*(x)^2}{x^2} (\phi'(x))^2 \, dx,
$$
where, after splitting $\frac{1}{r} - \frac{1}{u} = \left(\frac{1}{r} - \frac{1}{x}\right) + \left(\frac{1}{x} - \frac{1}{u}\right)$ (and identically for $u = s$),
$$
\Lambda(s, x) = 2\pi \, d(R s)_+ \frac{x^4}{M_*(x)^2} \left\{ \left[\int_x^s \frac{M_*(u)}{u^2} du + \frac{p(s)}{1-\alpha}\right] \int_0^x \left(\frac{1}{r} - \frac{1}{x}\right) H_{\text{hom}}'(r) M_*(r) \, dr + \left[\int_x^s \frac{M_*(u)}{u^2}\left(\frac{1}{x} - \frac{1}{u}\right) du + \frac{p(s)}{1-\alpha}\left(\frac{1}{x} - \frac{1}{s}\right)\right] B_0(x) \right\}.
$$
Now simplify both terms analytically:
1. By integration by parts (since $B_0(r) = O(r^5)$ near $r = 0$), $\int_0^x (\frac{1}{r} - \frac{1}{x}) B_0'(r) \, dr = \int_0^x \frac{B_0(r)}{r^2} dr = Y_F(x)$, while $\int_x^s \frac{M_*(u)}{u^2} du + \frac{p(s)}{1-\alpha} = p(x) + \frac{\alpha}{1-\alpha} p(s) \le \frac{p(x)}{1-\alpha}$ because $p$ is decreasing.
2. Using $\frac{M_*(u)}{u^2} = -p'(u)$, integration by parts gives
$$
\int_x^s (-p'(u)) \left(\frac{1}{x} - \frac{1}{u}\right) du = -p(s)\left(\frac{1}{x} - \frac{1}{s}\right) + \int_x^s \frac{p(u)}{u^2} du.
$$
Adding $\frac{p(s)}{1-\alpha}(\frac{1}{x} - \frac{1}{s})$ yields $\int_x^s \frac{p(u)}{u^2} du + \frac{\alpha}{1-\alpha} p(s) \int_x^s \frac{du}{u^2} \le \frac{1}{1-\alpha} \int_x^s \frac{p(u)}{u^2} du \le \frac{1}{1-\alpha} P_{-2}(x)$ (again because $p(u) \ge p(s)$ on $[x, s]$).

Since $d(R s)_+ \le d_{\max}(x)$ for all $s \in [x, 1]$, we obtain $\Lambda(s, x) \le \Lambda_{\text{magic}}(x) < 0.92$ by Cert 6! Combining all terms in (4) yields the stated coercive inequality of Theorem 1:
$$
B_s(\rho) - B_s(\rho_*) \;\ge\; \frac{1 - 0.92}{4\pi} \int_0^s \frac{M_*(r)^2}{r^2} (\phi'(r))^2 \, dr + \frac{1}{2} \int_s^1 \big(-H_s'(r)\big) M_*(r) \left(\int_r^1 \frac{M_*(u)}{u^2} (\phi(u) - \phi(r))^2 \, du\right) dr \;\ge\; 0.
$$
Finally, if $B_s(\rho) = B_s(\rho_*)$, the first integral forces $\phi' \equiv 0$ on $(0, s)$ (so $\phi$ is constant on $(0, s]$), and the second integral (with $-H_s'(r) > 0$ on $(s, 1)$) forces $\phi$ to be constant on $[s, 1]$ (in fact the strictly positive leftover $(1 - \tilde{C}_1(s)/\alpha)$ on the jump term also pins $\phi(u) = \phi(s)$ on $[s, 1]$). Since $\phi$ is continuous at $s$ and $\phi(1) = 1$, we obtain $\phi \equiv 1$ on $(0, 1]$, so $M \equiv M_*$ and $\rho = \rho_*$ a.e. on $[0, 1]$. $\square$

---

## 5. Rigorous Interval-Arithmetic Certification (`verify_all.py`)

All six 1D certificates (Certs 1–6) are verified simultaneously across the entire closed interval $[0, R]$ in `verify_all.py` using `mpmath.iv` interval arithmetic at 26 decimal digits (`iv.dps = 26`), split into three overlapping/adjacent regions covering $[0, R]$ with zero gaps:
- **Center** $[0, T_0]$ with $T_0 = 1/16 = 0.0625$,
- **Interior** $[T_0, T_{\text{surf}}]$ with $T_{\text{surf}} = 3.645$ (156 Taylor-jet cells of order $N = 22$),
- **Surface strip** $[T_{\text{surf}}, R]$ (width $R - T_{\text{surf}} \approx 0.008754$).

### 5.1 Central Analytic Series and Explicit Cauchy Tails on $[0, 1/16]$
On the complex disk $|t| \le 1/2$, the integral operator $y(t) = t^2 \int_0^1 s(1-s) F(s t) \, ds$ for $y'' + \frac{2}{t} y' = F$ maps $\{|U - 1| \le 1/2, |V_1| \le 1\}$ contractively into itself (Zhang and Cui Section 7), yielding analytic solutions with $|U| \in [1/2, 3/2]$, $|V_1| \le 1$, $|U'|, |V_1'| \le 3/2$, $|h_0| \le 6.75$, $|U^{3/2} h_0| \le 12.5$, $|3 U^2 h_0| \le 46$, $|M_2/t^3| \le 4.2$, $|M_0/t^3| \le 2.9$, $|g_{\text{hom}}| \le 65$, $|H_{\text{hom}}| \le 113$, $|g_1| \le 46$, and $|H_1| \le 80$ on $|t| \le 1/2$. On the smaller disk $|t| \le 3/8$, Cauchy's derivative bound gives $|H_{\text{hom}}'| \le 904$, $|B_0| \le 28$, and $|Y_F| \le 280$. Consequently, truncating the exact even/odd series at degree 32 on $|t| \le 1/16$ has Cauchy tail strictly bounded by:
- $60 \cdot (1/8)^{33} / (7/8) < 1.1 \times 10^{-28} < 10^{-24}$ for $U, U', V_1, V_1', I_1, M_0, M_2, W_{\text{int}}$ and regularized quotients $M_0/t^3, M_2/t^3, U'/t$;
- $113 \cdot 256 \cdot 40 \cdot (1/8)^{34} < 2.4 \times 10^{-25} < 10^{-10}$ for $H_1, g_1, H_{\text{hom}}, g_{\text{hom}}, H_1'/t, H_{\text{hom}}'/t$;
- $300 \cdot (1/6)^{33} / (5/6) < 8.4 \times 10^{-24} < 10^{-12}$ for $B_0, I_B, Y_F$.

### 5.2 Forward & Backward Interval ODE Marching and Root Enclosure
1. **Forward march:** Starting from the degree-32 central enclosure at $T_0 = 1/16$, `verify_all.py` marches $(U, U', V_1, V_1', I_1, M_0, M_2, W_{\text{int}})$ via validated Picard boxes and order-22 Taylor jets across 311 cells to $t_{\text{stop}} = 3.65375373621$, then encloses the first zero $R$ and all normalization constants via the terminal mean-value box:
   - $R \in [3.6537537362189, 3.6537537362194]$,
   - $A \in [1.3462341678864, 1.3462341678878]$,
   - $D \in [1.4301753545581, 1.4301753545599]$,
   - $J_1(\rho_*) \in [0.59459312135365, 0.59459312135547]$ (strictly inside Zhang and Cui's $[0.5945931213, 0.5945931214]$),
   - $c_1 \in [0.013119753355307, 0.013119753361451]$,
   - $M_2(R) \in [4.0320698803362, 4.0320698803367]$ (agreeing with the exact Pohozaev identity $2 R / A^2 \in [4.0320698803321, 4.0320698803408]$).
2. **Backward march:** On $[T_{\text{bwd}}, R]$ ($T_{\text{bwd}} = 3.6536$, width $\approx 1.54 \times 10^{-4}$), validated Picard iteration encloses the nonsingular variable $\tilde{h}_1(t) = t h_1(t)$ together with $(K_0, K_1, d, P_{-2})$ using exact $(R - t)^\gamma$ integral powers. Order-22 backward Taylor jets then march across the exact same cell grid down to $T_0$, and an 8-substep regular Picard march reaches $t = 0$. The resulting enclosures verify both analytic identities at $t = 0$: $\tilde{h}_1(0) \in [-2.479187, -2.479054] \ni -R^2/(4 A)$ and $K_0(0) \in [4.032011, 4.032133] \ni M_2(R)$.
3. **Forward $B_0, Y_F$ quadratures:** Using the already-computed forward jets of $(U, U', M_2)$, order-22 Taylor integration computes $I_B(t) = \int_0^t H_{\text{hom}} dM_*$, $B_0 = H_{\text{hom}} M_* - I_B$, and $Y_F(t) = \int_0^t \frac{R}{x^2} B_0(x) \, dx$ across all 156 cells of $[T_0, T_{\text{surf}}]$.

### 5.3 Summary of Verified Certificates on Center, Interior, and Surface
- **Interior elimination of dependency:** In Cert 1, we verify $W_{\text{int}} - 2 A R \kappa_- I_1 > 0$ and $2 A R \kappa_+ I_1 - W_{\text{int}} > 0$ at series level. In Certs 2–4, we form division-free polynomial numerator series ($T Z U H_{\text{out}}$, $T Z U DG_{\text{out}}$, $T^2 A Z U^2 H_{\text{out}}'$, and $Z U H_{\text{in}}$, $Z U DG_{\text{in}}$, $A Z U^2 H_1'$, $A Z U^2 H_{\text{hom}}'$ with $Z = T^3 U^{5/2} > 0$) before evaluation, eliminating interval blowup from dividing by $U$ or $T$.
- **Surface cancellation-free enclosures on $[T_{\text{surf}}, R]$:**
  - For Cert 2 (outer $H_{\text{out},\kappa} > 0, DG_{\text{out},\kappa} > 0, H_{\text{out},\kappa}' < 0$), changing variables $v = p(u)/p(r)$ writes $r^3 g = \frac{5}{2} \int_0^1 v^{3/2} Y(p v) \, dv$ and $H(r) = -\frac{M_*}{r^4} F(p)$ where $Y(p) = -r^4 Q / M_*$, $F(p) \in \frac{2}{7} Y'([0, p])$, $F'(p) \in \frac{2}{9} Y''([0, p])$, and $H'(r) = -(M_*/r^4)' F(p) + (M_*^2 / r^6) F'(p)$. Because $Q_{\text{out},\kappa} = D(h_0 - \kappa h_1)$ has no $U^{3/2}$ term, $Y_\kappa \in C^2[0, p(T_{\text{surf}})]$ is bounded directly without division by $p$.
  - For Cert 3 ($H_1' < 0$), we split $Q_1 = D(V_1 + c_1 h_0) + 2 D (p/A)^{3/2} = Q_{1,\text{sm}} + Q_{1,\text{sing}}$: the smooth part already has $H_{1,\text{sm}}' < 0$ by the same $Y''$ bound, and the singular part satisfies $Y_{1,\text{sing}}'(p) < 0$ and $Y_{1,\text{sing}}''(p) < 0$ (dominated by $-\frac{3 D}{2 A^{3/2}} p^{-1/2}$), hence $H_{1,\text{sing}}' < 0$ as well.
  - For Certs 4–6 on $[T_{\text{surf}}, R)$, `verify_all.py` proves $(3 h_1(t) - 2 A R U(t)) / (R - t) \in [0.98, 1.03] > 0$, whence $d(t) \in d_{\text{coeff}} (R - t)^4$ is strictly decreasing to $0$. Canceling $(R - t)^4$ explicitly against $(R - t)^{-7/2}$ proves $H_s > 0$, $DG_s > 0$, $\tilde{C}_1(s) \le d(s) H_{\text{hom}}(s) / \mathrm{Jmp}(s) \in [0.6027, 0.6434] < 0.685$ (matching the exact analytic limit $\frac{5}{8} = 0.625$ as $s \to 1^-$), and $\Lambda_{\text{magic}}(x) < 10^{-5} < 0.92$.

All verified margins from `verification_output.txt`:

| Certificate | Quantity | Certified Bound | Verified Enclosing Value |
|---|---|---|---|
| Cert 1 | $\kappa(s) = -\beta/a_{\text{out}}$ on $(0, 1]$ | $\in [0.914, 1.221]$ | $[0.914856, 1.219808]$ |
| Cert 2 | Outer $H_{\text{out}}, DG_{\text{out}} > 0$, $H_{\text{out}}' < 0$ at $\kappa \in \{0.914, 1.221\}$ | Strict signs on $(0, 1]$ | Passed on center + 156 interior cells + surface |
| Cert 3 | Inner $H_1' < 0$, $H_{\text{hom}} > 0$, $H_{\text{hom}}' > 0$ | Strict signs on $(0, 1)$ | Passed on center + interior + surface |
| Cert 4 | Inner $H_s(r) > 0$, $(g_s - r g_s')(r) > 0$ on $0 \le r \le s < 1$ | $> 0$ | $H_s \ge 0.8150$, $g_s - r g_s' \ge 0.6706$ |
| Cert 5 | Jump ratio $\tilde{C}_1(s)$ on $(0, 1)$ | $< \alpha = 0.685$ | Interior $\le 0.68494$, surface $\in [0.6027, 0.6434]$ |
| Cert 6 | Remainder ratio $\Lambda_{\text{magic}}(x)$ on $(0, 1)$ | $< 0.92 < 1$ | Center $\le 0.00132$, interior $\le 0.91908$, surface $\le 9 \times 10^{-6}$ |

In addition, `verify_all.py` passes **7/7 negative controls** (rejecting tampered $\kappa_-, \kappa_+, \alpha, \Lambda_{\text{cap}}$, and negated $c_1$) and independent floating-point SciPy diagnostics verifying the Exact Ground-State Identity (4) to $6.7 \times 10^{-9}$ across multiple $s \in (0, 1)$ and checking $B_s(\rho_e) / B_s(\rho_*) \ge 1.0153$ for Zhang and Cui's $e = 1/50$ mass-crossing anisotropic halo.

---

## References

1. X. Zhang and Z. Cui, *The faintest spherical annihilation signal*, pinned repository commit `0c65832f74e513965fe90c85874b083ac31dc7cd`, https://github.com/DelicateNorman/spherical-annihilation-floor/tree/0c65832f74e513965fe90c85874b083ac31dc7cd (`proof.tex`, `verify.py`, `independent.py`, `audit.md`, `output.txt`).
2. N. W. Evans, J. L. Sanders, and A. Geringer-Sameth, *Simple J-Factors and D-Factors for Indirect Dark Matter Detection*, https://arxiv.org/abs/1604.05599v2.
3. Y. Guo and G. Rein, *Isotropic steady states in galactic dynamics revised*, https://arxiv.org/abs/math-ph/0010031v2.
4. J. An and N. W. Evans, *Modified Virial Formulae and the Theory of Mass Estimators*, https://arxiv.org/abs/1012.5180v1.
