# Canonical Optimality on $[f_{\mathrm{low}}, 2/5]$, Non-Analytic Transitions, and Explicit Low-Parameter Upper Bounds for Two-Qubit Werner Entanglement of Purification (`PC-090670`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## 1. Setup, Notation, and Main Results

For $f \in [0, 1]$, the two-qubit Werner state on $A \otimes B = \mathbb{C}^2 \otimes \mathbb{C}^2$ is
$$W(f) = f |\Psi^-\rangle\langle\Psi^-| + \frac{1-f}{3} P_{\mathrm{sym}}, \qquad |\Psi^-\rangle = \frac{|01\rangle - |10\rangle}{\sqrt{2}}, \quad P_{\mathrm{sym}} = I_4 - |\Psi^-\rangle\langle\Psi^-|.$$
Its one-copy von Neumann entanglement of purification (measured in bits, $\log_2$, with $0 \log_2 0 = 0$) is
$$F(f) := E_P(W(f)) = \inf_{\psi : \operatorname{Tr}_{A'B'} |\psi\rangle\langle\psi| = W(f)} S\big(\operatorname{Tr}_{BB'} |\psi\rangle\langle\psi|\big),$$
where the infimum runs over all pure states $|\psi\rangle_{AA'BB'}$ with arbitrary finite ancillary Hilbert space dimensions $d_{A'}, d_{B'} < \infty$ (and is attained with $d_{A'} \le 4, d_{B'} \le 16$, or vice versa, by Terhal et al. [1, Lemma 1]).

Set $v := \sqrt{f}$ and $u := \sqrt{(1-f)/3}$, so $v^2 + 3u^2 = 1$. The **canonical purification** $|\sqrt{W(f)}\rangle_{AA'BB'}$ has Schmidt amplitudes across $AA' : BB'$ given by $(a_f, b_f, b_f, b_f)$, where
$$a_f := \frac{v + 3u}{2} = \frac{\sqrt{f} + \sqrt{3(1-f)}}{2}, \qquad b_f := \frac{|u - v|}{2} = \frac{|\sqrt{(1-f)/3} - \sqrt{f}|}{2},$$
with squared probabilities $q_f := a_f^2$, $t_f := b_f^2$, $q_f + 3t_f = 1$, and canonical entanglement (reflected entropy)
$$C(f) := H(q_f, t_f, t_f, t_f) = -q_f \log_2 q_f - 3 t_f \log_2 t_f.$$
Note that $a_f - 3 b_f = 2\sqrt{f}$ for $f \in [0, 1/4]$ and $a_f + 3 b_f = 2\sqrt{f}$ for $f \in [1/4, 1]$.

Previously established results on $F(f)$ are:
- Endpoint values $F(0) = 1$ (Christandl–Winter [2, Prop. 7]), $F(1/4) = 0$ ($W(1/4) = I_4/4$), and $F(1) = 1$ ($W(1) = |\Psi^-\rangle\langle\Psi^-|$).
- Canonical optimality $F(f) = C(f)$ on $f \in [1/64, 1/4]$ and strict von Neumann nonadditivity $E_P^\infty(W(f)) < E_P(W(f))$ on $[1/64, f_*)$, where $f_* = 0.0170859555907034\ldots$ is the unique root on $(0, 1/4)$ of $\log_2(8/3) - 2 h_2\big((1 - \sqrt{3f/(1-f)})/4\big) = 0$ (Baghali Khanian–Negari [4, Prop. III.1 & Prop. IV.3]).

The remaining domain $\mathcal{I} = (0, 1/64) \cup (1/4, 1)$ was completely open; in particular, no rigorous global lower bound proving canonical optimality was known anywhere inside $(1/4, 1)$, nor below $1/64$. We establish the following four rigorous theorems (with **honest scope: `partial result`** on $\mathcal{I}$, cleanly separating what is proved globally over all complex purifications from numerical evidence on the remaining open sub-intervals $(0, f_{\mathrm{low}}) \cup (2/5, 1)$).

---

### Summary of Main Theorems

- **Theorem 1 (Sharp Lower Extension Below $1/64$):** Let $t_{\mathrm{low}} = 5.0162834145749043\ldots > 1$ and $u_{\mathrm{low}} = 9.3060886299089164\ldots > t_{\mathrm{low}}$ be the unique solution with $1.90\le t\le 5.10$ of
  $$\frac{u \ln u}{u + 1} = \frac{t \ln t}{t - 1}, \qquad H\!\left(\frac{u^2}{N}, \frac{t^2}{N}, \frac{1}{N}, \frac{1}{N}\right) = C\!\left(\frac{(u-t-2)^2}{4N}\right), \qquad N := u^2 + t^2 + 2,$$
  and set
  $$c_{\mathrm{low}} := \frac{u_{\mathrm{low}} - t_{\mathrm{low}} - 2}{\sqrt{u_{\mathrm{low}}^2 + t_{\mathrm{low}}^2 + 2}} = 0.214679987467606705317567819541\ldots, \qquad f_{\mathrm{low}} := \frac{c_{\mathrm{low}}^2}{4} = 0.011521874254772943014008152899\ldots < \frac{1}{64}.$$
  Then for every $f \in [f_{\mathrm{low}}, 1/4]$, optimizing over all finite-dimensional complex purifications gives
  $$F(f) = E_P(W(f)) = C(f).$$
  Consequently, $f = 1/64$ is **not** a non-analytic transition point, and strict von Neumann nonadditivity $E_P^\infty(W(f)) < E_P(W(f))$ holds on $[f_{\mathrm{low}}, f_*)$—expanding the proved nonadditivity interval $[1/64, f_*)$ by a factor of $3.808522\times$ ($3.81\times$). Moreover, $f_{\mathrm{low}}$ is the exact sharp limit of the four-probability symmetric-extension constraint of [4, Lemma IV.1].

- **Theorem 2 (First Rigorous Canonical Optimality Above $1/4$: Exact Resolution on $[1/4, 2/5]$):** For every $f \in [1/4, 2/5]$, optimizing over all finite-dimensional complex purifications (without symmetry or ancillary-dimension assumptions) gives
  $$F(f) = E_P(W(f)) = C(f).$$
  Combining Theorems 1 and 2 establishes $F(f) = C(f)$ across the contiguous interval $[f_{\mathrm{low}}, 2/5] \approx [0.01152187, 0.40]$, expanding the previously proved canonical interval $[1/64, 1/4]$ by $65.8\%$. The proof introduces five new ingredients: (i) a **Global Quadratic Uhlmann Bound** proved via the exact algebraic identity $(C-A)^2 - A^2(C-B)^2 \ge 0$, (ii) **Variance-Penalized Ky Fan $\hat{Z}$-Interlacing** on the singlet projection, (iii) an **Arbitrary-Dimension Tail Majorization Split** handling both $Q \le p_3$ and $Q > p_3$, (iv) **Abel Summation + Plain 4D Cauchy–Schwarz + Exact Rational Bernstein–SOS Certificates** (8 fixed degree-$(4,8,4)$ rational polynomials, 1,800 exact rational Bernstein coefficients all $\le 0$, zero subdivision, zero floating point), and (v) **Generalized Lemma IV.2** for $\gamma = 2/25$.

- **Theorem 3 (Classification of Non-Analytic Transition Points):**
  1. $f = 1/4$ is rigorously proved to be a non-analytic transition point of $F$: $F$ is $C^1$ at $1/4$ with $F(1/4) = F'(1/4) = 0$, while
     $$F(f) = -\frac{4}{3}\!\left(f - \frac{1}{4}\right)^2 \log_2\!\left(\frac{4}{9}\!\left(f - \frac{1}{4}\right)^2\right) + O\!\left(\left(f - \frac{1}{4}\right)^2\right),$$
     so $F''(f) \to +\infty$ logarithmically as $f \to 1/4$.
  2. $F$ is real analytic on $(f_{\mathrm{low}}, 1/4) \cup (1/4, 2/5)$ (no transitions inside either open interval; in particular $1/64$ is not a transition).
  3. At least two additional non-analytic transition points exist on $(0, 1)$: specifically, $f_{\mathrm{tr},1} := \inf\{f_0 \in (0, 1/4) : F = C \text{ on } [f_0, 1/4]\} \in [0.00542736130, f_{\mathrm{low}}]$ and $f_{\mathrm{tr},2} := \sup\{f_0 \in (1/4, 1) : F = C \text{ on } [1/4, f_0]\} \in [2/5, f_2]$ are both non-analytic points of $F$, where $f_1 = 0.005428014570690\ldots$ and $f_2 = 0.598831007668955240\ldots$.

- **Theorem 4 (Explicit Low-Parameter $\mathrm{U}(1)$-Covariant Upper Bounds, Refutation of $F = 1$ Folklore, and Exact Canonical-Failure Threshold $f_2$):**
  1. **Closed-form rank-2 purifications ($F(f) < 1$ on all of $(0, 1)$):** Explicit $(2, 3)$ purifications achieve
     $$F(f) \le \begin{cases} h_2\!\left(\dfrac{1 + 8f}{2(1 + 2f)}\right) < 1, & 0 < f < \dfrac{1}{4}, \\[10pt] h_2\!\left(\dfrac{3}{2(1 + 2f)}\right) < 1, & \dfrac{1}{4} < f < 1, \end{cases}$$
     where $h_2(x) = -x\log_2 x - (1-x)\log_2(1-x)$. For $f \to 0^+$, $1 - h_2\big(\frac{1+8f}{2(1+2f)}\big) = \frac{18}{\ln 2} f^2 + O(f^3)$, strictly refuting the long-standing numerical folklore (Terhal et al. [1]; Chen–Winter [3]) that $F(f) = 1$ on $[0, 0.004]$ (explicitly, $F(0.004) \le h_2(1.032/2.016) = 0.999591034189\ldots < 1$).
  2. **Exact canonical-failure threshold $f_2$:** Let $r_2 = 2.116162863259898034954321502266\ldots$ be the unique root on $(1, \infty)$ of
     $$\varphi(r) := \frac{(r+3)(1 + 4r - r^2)}{4} \ln\!\left(\frac{r+3}{r-1}\right) - (r+1)^2 = 0,$$
     and $f_2 := \frac{r_2^2}{3 + r_2^2} = 0.598831007668955240330326849600\ldots$. Then for **every** $f \in (f_2, 1)$, the 1-parameter $\mathrm{U}(1)$-covariant $(2, 2)$ family (Regime IIIb) strictly beats the canonical purification, proving $F(f) < C(f)$ throughout $(f_2, 1)$.
  3. **Complete 4-regime $\mathrm{U}(1)$-covariant upper bound ($\le 2$ real variables per branch):** Explicit $\mathrm{U}(1)$-covariant purifications on $(d_{A'}, d_{B'}) \in \{(2,2), (2,3)\}$ give a 4-branch upper bound across $[0, 1]$ (Regime I: 2 vars on $(0, f_1]$; Canonical: 0 vars on $[0.00542736130, f_2]$; Regime IIIb: 1 var on $[f_2, f_3]$; Regime IV: 1 var on $[f_3, 1)$, with $f_3 = 0.680703262883750\ldots$). Across 800 unrestricted complex $(4,4)$ Stiefel-manifold L-BFGS restarts in `verify.py` (and 3,600 runs in our wider numerical survey), unrestricted optimization never improves upon this $\le 2$-variable upper bound by more than $3 \times 10^{-15}$ (floating-point precision). We state this strictly as **numerical evidence** supporting the conjecture that the 4-regime bound is globally exact on $[0, 1]$; proving global lower bounds on $(0, f_{\mathrm{low}}) \cup (2/5, 1)$ remains open.

---

## 2. Matrix Representation of Arbitrary Finite-Dimensional Purifications

Let $|\psi\rangle_{AA'BB'}$ be any purification of $W(f)$ with arbitrary finite ancillary dimensions $d_{A'}, d_{B'} \ge 1$. Write the Bell basis of $A \otimes B$ as $|\Psi^-\rangle$, $|\Phi^+\rangle = \frac{|00\rangle+|11\rangle}{\sqrt{2}}$, $|\Phi^-\rangle = \frac{|00\rangle-|11\rangle}{\sqrt{2}}$, $|\Psi^+\rangle = \frac{|01\rangle+|10\rangle}{\sqrt{2}}$. Since $\operatorname{Tr}_{A'B'}|\psi\rangle\langle\psi| = W(f) = f|\Psi^-\rangle\langle\Psi^-| + \frac{1-f}{3}(|\Phi^+\rangle\langle\Phi^+| + |\Phi^-\rangle\langle\Phi^-| + |\Psi^+\rangle\langle\Psi^+|)$, there exist four orthonormal unit vectors $|\chi_\mu\rangle_{A'B'}$ ($\mu = 0, x, y, z$, $\langle\chi_\mu|\chi_\nu\rangle = \delta_{\mu\nu}$) such that
$$|\psi\rangle_{AA'BB'} = \sqrt{f}\,|\Psi^-\rangle_{AB}|\chi_0\rangle_{A'B'} + \sqrt{\frac{1-f}{3}}\Big(|\Phi^-\rangle_{AB}|\chi_x\rangle_{A'B'} + i|\Phi^+\rangle_{AB}|\chi_y\rangle_{A'B'} + |\Psi^+\rangle_{AB}|\chi_z\rangle_{A'B'}\Big)$$
(where phases of $|\chi_\mu\rangle$ have been absorbed into the orthonormal basis $\{|\chi_\mu\rangle\}$).

Apply the local unitary $I_A \otimes I_{A'} \otimes (-i\sigma_y)_B \otimes I_{B'}$ on $B$ (which leaves all Schmidt coefficients across $AA' : BB'$ invariant). Using $(-i\sigma_y)|0\rangle = |1\rangle$, $(-i\sigma_y)|1\rangle = -|0\rangle$, we have
$$(I \otimes (-i\sigma_y))|\Psi^-\rangle = -|\Phi^+\rangle, \quad (I \otimes (-i\sigma_y))|\Phi^-\rangle = \frac{|01\rangle + |10\rangle}{\sqrt{2}}, \quad \text{etc.}$$
More cleanly, reshaping each $|\chi_\mu\rangle_{A'B'}$ into a $d_{A'} \times d_{B'}$ matrix $M_\mu$ via $(M_\mu)_{\alpha\beta} = \langle\alpha,\beta|\chi_\mu\rangle$ (so $\operatorname{Tr}(M_\mu^\dagger M_\nu) = \delta_{\mu\nu}$) and reshaping $|\tilde{\psi}\rangle := (I_{AA'} \otimes (-i\sigma_y)_B \otimes I_{B'})|\psi\rangle$ across the bipartition $AA' : BB'$ into the $(2 d_{A'}) \times (2 d_{B'})$ amplitude matrix $X$ (up to an overall sign) gives the exact characterization:
$$X = \frac{1}{\sqrt{2}}\left(v\, I_2 \otimes M_0 - u\sum_{k \in \{x,y,z\}} \sigma_k \otimes M_k\right), \qquad \operatorname{Tr}(M_\mu^\dagger M_\nu) = \delta_{\mu\nu} \quad (\mu,\nu \in \{0,x,y,z\}). \tag{2.1}$$
Conversely, any 4-tuple of $d_{A'} \times d_{B'}$ complex matrices $(M_0, M_x, M_y, M_z)$ satisfying $\operatorname{Tr}(M_\mu^\dagger M_\nu) = \delta_{\mu\nu}$ defines via (2.1) and $M_{\mathrm{orig}} = X(i\sigma_y \otimes I_{B'})$ an exact purification $|\psi\rangle_{AA'BB'}$ of $W(f)$ whose Schmidt probabilities across $AA' : BB'$ are the squared singular values $p_i = s_i(X)^2$ of $X$.

Let $X = \sum_{i=1}^r s_i |u_i\rangle\langle v_i^*|$ be the singular value decomposition of $X$, with $s_1 \ge s_2 \ge \cdots \ge s_r > 0$, $p_i = s_i^2$, $\sum_i p_i = 1$. In the original purification $|\psi\rangle = \sum_i s_i |u_i\rangle_{AA'} |v_i\rangle_{BB'}$, the local-unitary-transformed right singular vector is $|\tilde{v}_i^*\rangle = (-i\sigma_y \otimes I_{B'})|v_i^*\rangle$ (for notational brevity below we write $|v_1^*\rangle$ for the right singular vector of $X$ directly, and track the spin-flip explicitly on the qubit Bloch vector).

---

## 3. Proof of Theorem 1: Sharp Lower Extension to $[f_{\mathrm{low}}, 1/4]$

By [4, Lemma IV.1] (which holds for all $f \in [0, 1/4]$ and arbitrary finite ancillary dimensions without any restriction on $c = 2\sqrt{f}$), any purification of $W(f)$ with Schmidt probabilities $p_1 \ge p_2 \ge \cdots$ and grouped tail $Q := \sum_{i \ge 4} p_i$ satisfies:
- if $p_1 \le 1/2$, then $H(p) = -\sum_i p_i \log_2 p_i \ge \sum_i p_i \log_2 2 = 1$;
- if $p_1 > 1/2$, then $q = (p_1, p_2, p_3, Q)$ has $p_1$ as its largest entry, satisfies $H(p) \ge H(q)$ by grouping, and obeys the joint symmetric-extension constraint
  $$\sqrt{p_1} - \sqrt{p_2} - \sqrt{p_3} - \sqrt{Q} \le 2\sqrt{f} =: c. \tag{3.1}$$

In [4, Lemma IV.2], the four-entry minimum
$$m(c) := \min\left\{ H(s_1^2, s_2^2, s_3^2, s_4^2) \;:\; s_1 \ge s_2, s_3, s_4 \ge 0,\; \sum_{i=1}^4 s_i^2 = 1,\; s_1 - s_2 - s_3 - s_4 \le c \right\}$$
was proved to equal $C(c^2/4)$ for $c \ge 1/4$ (i.e. $f \ge 1/64$) by a sufficient tangent-line bound excluding unequal-tail stationary points. We now perform the **complete exact critical-point classification** of $m(c)$ for all $c \in [c_{\mathrm{low}}, 1)$.

### Step 3.1. Strict Positivity and Active Constraint

For $c \in [c_{\mathrm{low}}, 1)$, we have $f = c^2/4 \in [f_{\mathrm{low}}, 1/4)$. Because $C(f)$ is strictly decreasing on $[0, 1/4]$ and $C(f_{\mathrm{low}}) = 0.90112363\ldots < 1$, any global minimizer $s = (s_1, s_2, s_3, s_4)$ of $m(c)$ satisfies $H(s^2) \le C(f) < 1$, which forces $s_1^2 > 1/2$ and hence $s_1 > \max(s_2, s_3, s_4)$.

1. **Constraint is active:** If $s_1 - s_2 - s_3 - s_4 < c$, then since $c < 1$ we cannot have $s_1 = 1$, so some $s_j > 0$ ($j \ge 2$). Transferring sufficiently small probability $\delta > 0$ from $s_j^2$ to $s_1^2$ preserves feasibility and strictly decreases $H$ (since $s_1^2 > s_j^2$). Hence $s_1 - s_2 - s_3 - s_4 = c$.
2. **All tail entries are strictly positive:** By symmetry assume $s_2 \ge s_3 \ge s_4 \ge 0$. Since $s_1 < 1$, $s_2 > 0$. Suppose $s_4 = 0$. Consider the feasible perturbation $s_4(\epsilon) = \epsilon > 0$, $s_3(\epsilon) = s_3$, and $(s_1(\epsilon), s_2(\epsilon))$ solving $s_1(\epsilon) - s_2(\epsilon) = s_1 - s_2 + \epsilon$ and $s_1(\epsilon)^2 + s_2(\epsilon)^2 = s_1^2 + s_2^2 - \epsilon^2$. Differentiating at $\epsilon = 0^+$ yields
   $$s_1'(0) = \frac{s_2}{s_1 + s_2} > 0, \qquad s_2'(0) = -\frac{s_1}{s_1 + s_2} < 0.$$
   Since $h(\epsilon^2) = -\epsilon^2 \ln(\epsilon^2) = o(\epsilon)$ as $\epsilon \to 0^+$, the first-order change in entropy (in nats) is
   $$\frac{d}{d\epsilon}\Big|_{\epsilon=0^+} H_{\mathrm{nats}}(s(\epsilon)^2) = -4 s_1 s_2 \frac{1}{s_1 + s_2} \ln\!\left(\frac{s_1}{s_2}\right) < 0,$$
   contradicting minimality. Therefore every global minimizer satisfies $s_1 > s_2 \ge s_3 \ge s_4 > 0$.

### Step 3.2. Complete KKT Classification via Strict Convexity

Consider the Lagrangian $\mathcal{L}(s, \lambda, \nu) = -\sum_{i=1}^4 s_i^2 \ln(s_i^2) + \lambda\big(\sum_{i=1}^4 s_i^2 - 1\big) + \nu\big(s_1 - s_2 - s_3 - s_4 - c\big)$ on $s_1 > s_2 \ge s_3 \ge s_4 > 0$. Setting $\partial \mathcal{L} / \partial s_i = 0$ gives:
$$\psi(s_1) = \nu, \qquad \psi(s_j) = -\nu \quad (j = 2, 3, 4), \qquad \text{where } \psi(x) := 4x\ln x + (2 - 2\lambda)x.$$
Because $\psi''(x) = 4/x > 0$ on $(0, \infty)$, $\psi$ is **strictly convex**, so the equation $\psi(x) = -\nu$ admits **at most two distinct positive solutions**. Consequently, every strictly positive stationary point falls into one of exactly three families:
- **Symmetric (canonical):** $s_2 = s_3 = s_4 = b_f$, $s_1 = a_f$, achieving $H = C(f)$.
- **Case $(1, 1, 2)$:** $s_1 = a > s_2 = b > s_3 = s_4 = d > 0$.
- **Case $(1, 2, 1)$:** $s_1 = a > s_2 = s_3 = b > s_4 = d > 0$.

In both unequal-tail cases, set $u := a/d > t := b/d > 1$. Eliminating $(2 - 2\lambda) + 4\ln d$ and $\nu$ from $\psi(b) = \psi(d) = -\nu$ and $\psi(a) = \nu$ gives:
$$(2 - 2\lambda) + 4\ln d = -4 \frac{t\ln t}{t - 1}, \qquad \nu = 4 d \frac{t\ln t}{t - 1}, \qquad \frac{u \ln u}{u + 1} = \frac{t \ln t}{t - 1}. \tag{3.2}$$
Since $h(u) := \frac{u\ln u}{u+1}$ satisfies $h'(u) = \frac{\ln u + u + 1}{(u+1)^2} > 0$ for all $u > 1$ with $h(1) = 0$ and $\lim_{u\to\infty} h(u) = \infty$, while $g(t) := \frac{t\ln t}{t-1}$ satisfies $g'(t) = \frac{t - 1 - \ln t}{(t-1)^2} > 0$ for all $t > 1$ with $g(1^+) = 1$, Eq. (3.2) defines a unique smooth strictly increasing function $u(t) > t$ on $(1, \infty)$. Normalization yields:
$$c_{121}(t) := \frac{u(t) - 2t - 1}{\sqrt{u(t)^2 + 2t^2 + 1}}, \qquad c_{112}(t) := \frac{u(t) - t - 2}{\sqrt{u(t)^2 + t^2 + 2}}, \qquad H_{112}(t) := H\!\left(\frac{u^2}{N}, \frac{t^2}{N}, \frac{1}{N}, \frac{1}{N}\right)$$
with $N(t) := u(t)^2 + t^2 + 2$.

### Step 3.3. Global Certification of Case $(1, 2, 1)$ and Case $(1, 1, 2)$

Define $D(t) := H_{112}(t) - C(c_{112}(t)^2 / 4)$. By the **Envelope Theorem** applied along the stationary curve $(s_1(t), s_2(t), s_3(t), s_4(t)) = (u(t), t, 1, 1)/\sqrt{N(t)}$ and along the canonical curve $(a, b, b, b)$ (whose Lagrange multiplier is $\nu_{\mathrm{can}}(c) = \frac{4ab}{a+b}\ln(a/b)$),
$$D'(t) = -\frac{c_{112}'(t)}{\ln 2}\big(\nu_{112}(t) - \nu_{\mathrm{can}}(c_{112}(t))\big), \qquad \nu_{112}(t) = \frac{4}{\sqrt{N(t)}} \frac{t\ln t}{t - 1}. \tag{3.3}$$

We certify every $t \in (1, \infty)$ using 50-digit outward-rounded interval arithmetic (`verify.py`, Suite 2) together with explicit elementary analytic tail bounds:
1. **Case $(1, 2, 1)$ is absent for all $c \ge c_{\mathrm{low}}$:**
   - For $t \in (1, 6]$: 120 outward-rounded interval slices certify $c_{121}(t) \le 0.166922 < c_{\mathrm{low}} = 0.21467998\ldots$ (exact peak is $\max_{t>1} c_{121}(t) \approx 0.148249$).
   - For $t \ge 6$: $h(2t+1) - g(t) = \ln\!\frac{2t+1}{t} - \frac{\ln(2t+1)}{2t+2} - \frac{\ln t}{t-1} > \ln 2 - \frac{\ln 13}{14} - \frac{\ln 6}{5} > 0.1515 > 0$, because $x \mapsto \frac{\ln x}{x+1}$ and $x \mapsto \frac{\ln x}{x-1}$ are decreasing for $x \ge 6$. By monotonicity of $h$, $u(t) < 2t + 1$, hence $c_{121}(t) < 0 < c_{\mathrm{low}}$.
2. **Case $(1, 1, 2)$ satisfies either $c_{112}(t) < c_{\mathrm{low}}$ or $H_{112}(t) \ge C(c_{112}(t)^2/4)$ for all $t > 1$:**
   - **Zone 1 ($t \in (1, 1.90]$):** 60 interval slices certify $c_{112}(t) \le 0.212131 < c_{\mathrm{low}}$.
   - **Zone 2 ($t \in [1.90, 4.95]$):** 80 Mean-Value-Theorem interval boxes using (3.3) certify $D(t) \ge 1.344 \times 10^{-4} > 0$.
   - **Zone 3 ($t \in [4.95, 5.10]$):** 15 interval slices certify both $c_{112}'(t) \le -0.005739 < 0$ and $D'(t) \le -0.002091 < 0$ everywhere on $[4.95, 5.10]$, with $D(4.95) > 0 > D(5.10)$. Therefore $D$ has a **unique root** $t_{\mathrm{low}} \in [5.0162834145749043\ldots]$ on $[4.95, 5.10]$; for $t \in [4.95, t_{\mathrm{low}}]$ we have $D(t) \ge 0$, and for $t \in (t_{\mathrm{low}}, 5.10]$ strict decrease of $c_{112}$ gives $c_{112}(t) < c_{112}(t_{\mathrm{low}}) = c_{\mathrm{low}}$.
   - **Zone 4 ($t \in [5.10, 30]$):** 150 interval slices certify $c_{112}(t) \le 0.214088 < c_{\mathrm{low}}$.
   - **Zone 5 ($t \ge 30$):** Set $c_0 = 214/1000 < c_{\mathrm{low}}$. The unique positive root $U_1(t)$ of $\frac{U - (t+2)}{\sqrt{U^2+t^2+2}} = c_0$ satisfies $U_1(t) > \frac{1 + c_0\sqrt{2 - c_0^2}}{1 - c_0^2} t > 1.361 t > 1.32 t$. For $u = 1.32 t$ and $t \ge 30$:
     $$h(1.32 t) - g(t) = \ln(1.32) - \frac{\ln(1.32 t)}{1.32 t + 1} - \frac{\ln t}{t - 1} \ge \ln(1.32) - \frac{\ln(39.6)}{40.6} - \frac{\ln 30}{29} > 0.0697 > 0.$$
     Hence $u(t) < 1.32 t < U_1(t)$, and by monotonicity of $u \mapsto \frac{u - t - 2}{\sqrt{u^2 + t^2 + 2}}$ we conclude $c_{112}(t) < c_0 < c_{\mathrm{low}}$.

Thus for every $c \in [c_{\mathrm{low}}, 1)$, every unequal-tail stationary point with $c_{112}(t) = c$ has $H_{112}(t) \ge C(c^2/4)$, proving $m(c) = C(c^2/4)$. Combining with [4, Lemma IV.1] and the canonical upper bound yields $F(f) = C(f)$ for all $f \in [f_{\mathrm{low}}, 1/4]$.

Finally, Proposition III.1 of [4] proves $E_P^\infty(W(f)) < C(f)$ for all $f \in (0, f_*)$ with $f_* = 0.0170859555907034\ldots$. Intersecting with $[f_{\mathrm{low}}, 1/4]$ yields $E_P^\infty(W(f)) < E_P(W(f))$ on $[f_{\mathrm{low}}, f_*)$, whose width $f_* - f_{\mathrm{low}} = 0.00556408\ldots$ is $3.808522\times$ the width $f_* - 1/64 = 0.00146096\ldots$ proved in [4]. $\square$

---

## 4. Proof of Theorem 2: Global Canonical Optimality on $[1/4, 2/5]$

Fix $f \in [1/4, 2/5]$ (for $f = 1/4$, $F(1/4) = 0 = C(1/4)$ trivially; assume $f \in (1/4, 2/5]$) and let $|\psi\rangle_{AA'BB'}$ be any finite-dimensional complex purification of $W(f)$, represented by $X = \sum_{i=1}^r s_i |u_i\rangle\langle v_i^*|$ as in (2.1), with $s_1 \ge s_2 \ge \cdots \ge s_r > 0$, $p_i = s_i^2$, $\sum_i p_i = 1$, and $Q := \sum_{i \ge 4} p_i$. If $p_1 \le 1/2$, then $H(p) \ge 1 > C(2/5) = 0.213325\ldots \ge C(f)$, so assume $p_1 > 1/2$.

### Lemma 2.1 (Global Quadratic Uhlmann Bound)

Let $\tau_1 := \operatorname{Tr}_{A'}(|u_1\rangle\langle u_1|) = \frac{1}{2}(I_2 + \vec{u}_1 \cdot \vec{\sigma})$ and $\omega_1 := \operatorname{Tr}_{B'}(|v_1\rangle\langle v_1|) = \frac{1}{2}(I_2 + \vec{v}_1 \cdot \vec{\sigma})$ be the qubit marginals of the leading Schmidt vectors of $|\psi\rangle$, with Bloch norms $u_a = \|\vec{u}_1\|, u_b = \|\vec{v}_1\| \in [0, 1]$ and $\vec{u}_1 \cdot \vec{v}_1 = u_a u_b d_c$ ($d_c \in [-1, 1]$). Let $K_1 := \operatorname{Tr}_A(|v_1^*\rangle\langle u_1|)$ (a $d_{B'} \times d_{A'}$ matrix of rank $\le 2$, where $|v_1^*\rangle$ is the leading right singular vector of $X$ in (2.1)) have singular values $\kappa_1 \ge \kappa_2 \ge 0$. Then:
1. $\kappa_1^2 + \kappa_2^2 = \frac{1 - u_a u_b d_c}{2}$, $\kappa_1 \kappa_2 = \frac{1}{4}\sqrt{(1 - u_a^2)(1 - u_b^2)}$, and $\kappa_1 + \kappa_2 \le 1$.
2. For every $f \in \big[1/4, \frac{9+4\sqrt{5}}{12+4\sqrt{5}}\big)$ ($\approx [0.25, 0.8588)$), setting
   $$c_X(f) := \frac{u^2 + 4uv - v^2}{16(u + v)} > 0, \qquad c_Y(f) := \frac{u + v}{16} > 0, \qquad K_0(f) := 8\sqrt{c_Y(f)}\Big(\sqrt{c_X(f) + c_Y(f)} - \sqrt{c_Y(f)}\Big) > 0,$$
   we have
   $$s_1 \le a_f - K_0(f)\,(\kappa_1 - \kappa_2)^2. \tag{4.1}$$

**Proof.**
*Part 1:* Write $|u_1\rangle = \sum_{a=0}^1 |a\rangle_A |\alpha_a\rangle_{A'}$ and $|v_1^*\rangle = \sum_{a=0}^1 |a\rangle_A |\tilde{\beta}_a\rangle_{B'}$. Since $|v_1^*\rangle$ includes the local unitary $(-i\sigma_y)$ on $B$ applied to $|v_1\rangle$, the reduced state $\operatorname{Tr}_{B'}(|v_1^*\rangle\langle v_1^*|) = \sigma_y \omega_1^* \sigma_y = \frac{1}{2}(I_2 - \vec{v}_1 \cdot \vec{\sigma})$ has antipodal Bloch vector $-\vec{v}_1$. The nonzero eigenvalues $\kappa_1^2, \kappa_2^2$ of $K_1^\dagger K_1$ equal those of $G_u G_{\tilde{v}}$, where $(G_u)_{ab} = \langle\alpha_a|\alpha_b\rangle = (\tau_1^T)_{ab}$ and $(G_{\tilde{v}})_{ab} = \langle\tilde{\beta}_a|\tilde{\beta}_b\rangle = (\sigma_y \omega_1^* \sigma_y)^T_{ab}$. Therefore
$$\kappa_1^2 + \kappa_2^2 = \operatorname{Tr}\big(\tau_1 (\sigma_y \omega_1^* \sigma_y)\big) = \frac{1 - \vec{u}_1 \cdot \vec{v}_1}{2} = \frac{1 - u_a u_b d_c}{2},$$
$$\kappa_1^2 \kappa_2^2 = \det(\tau_1)\det(\sigma_y \omega_1^* \sigma_y) = \frac{(1 - u_a^2)(1 - u_b^2)}{16}.$$
Moreover, $(\kappa_1 + \kappa_2)^2 = \frac{1}{2}\big(1 - u_a u_b d_c + \sqrt{(1-u_a^2)(1-u_b^2)}\big) \le \frac{1}{2}\big(1 + u_a u_b + \sqrt{1-u_a^2}\sqrt{1-u_b^2}\big) \le 1$ by Cauchy–Schwarz, so $\kappa_1 + \kappa_2 \le 1$.

*Part 2:* Without loss of generality (by $A \leftrightarrow B$ symmetry of $W(f)$) assume $u_a \le u_b$. By Uhlmann's theorem applied to the purification $|\psi\rangle$ of $W(f)$ and the product purification $|u_1\rangle_{AA'}|v_1\rangle_{BB'}$ of $\tau_1 \otimes \omega_1$,
$$s_1 = |\langle\psi|(|u_1\rangle|v_1\rangle)| \le F(W(f), \tau_1 \otimes \omega_1).$$
Rotate via $U \otimes U$ ($U \in \mathrm{SU}(2)$, leaving $W(f)$ invariant) so $\vec{v}_1 = (0, 0, u_b)$ and $\vec{u}_1$ has $z$-component $v_{zb} := u_a d_c$. Averaging $\tau_1 \otimes \omega_1$ under $e^{i\theta\sigma_z} \otimes e^{i\theta\sigma_z}$ (which preserves $W(f)$ and $\omega_1$, and dephases $\tau_1$ to $D(\tau_1) = \frac{1}{2}(I_2 + v_{zb}\sigma_z)$) increases fidelity by concavity of $F(W(f), \cdot)$, giving $s_1 \le F(W(f), D(\tau_1) \otimes \omega_1)$. Direct block-diagonal evaluation in $\{|00\rangle, |11\rangle\} \oplus \{|01\rangle, |10\rangle\}$ gives
$$F(W(f), D(\tau_1) \otimes \omega_1) = u X_b + \frac{1}{2}\sqrt{(u + v)^2 Y_b^2 + (v - u)^2(1 - X_b^2)},$$
where
$$X_b := \frac{\sqrt{(1+u_b)(1+v_{zb})} + \sqrt{(1-u_b)(1-v_{zb})}}{2}, \qquad Y_b := \frac{\sqrt{(1+u_b)(1-v_{zb})} + \sqrt{(1-u_b)(1+v_{zb})}}{2}.$$
Write $\delta_X := 1 - X_b^2 \in [0, 1]$ and $\delta_Y := 1 - Y_b^2 \in [0, 1]$. Using $\sqrt{1 + t} \le 1 + t/2$ (valid for all $t \ge -1$) on both square roots gives
$$u\sqrt{1 - \delta_X} + \frac{u+v}{2}\sqrt{1 - \delta_Y + \left(\frac{v-u}{u+v}\right)^2 \delta_X} \le a_f - 4 c_X(f)\,\delta_X - 4 c_Y(f)\,\delta_Y.$$
Note that $c_X(f) > 0 \iff u^2 + 4uv - v^2 > 0 \iff v/u < 2 + \sqrt{5} \iff f < \frac{9+4\sqrt{5}}{12+4\sqrt{5}}$.

Now set $x^2 := (\kappa_1 - \kappa_2)^2 = \frac{1 - p - P}{2}$ and $z := 1 - (\kappa_1 + \kappa_2)^2 = \frac{1 + p - P}{2}$, where $p := u_a u_b d_c$ and $P := \sqrt{(1-u_a^2)(1-u_b^2)}$. Direct expansion of $X_b^2$ and $Y_b^2$ gives
$$\delta_X = x^2 - \Delta_b, \qquad \delta_Y = z - \Delta_b, \qquad \Delta_b := \frac{\sqrt{(1-u_b^2)(1-u_a^2 d_c^2)} - P}{2} \ge 0.$$
Set $A := \sqrt{1 - u_b^2}$, $B := \sqrt{1 - u_a^2}$, and $C := \sqrt{1 - u_a^2 d_c^2}$. Since $0 \le u_a \le u_b \le 1$ and $d_c^2 \le 1$, we have $0 \le A \le B \le C \le 1$, with $P = AB$, $p^2 = (1 - A^2)(1 - C^2)$, $x^2 + z = 1 - AB$, $4 x^2 z = (1 - AB)^2 - (1 - A^2)(1 - C^2)$, and $2\Delta_b = AC - AB$. An exact algebraic factorization gives
$$4(x^2 + z)\left(\frac{x^2 z}{x^2 + z} - \Delta_b\right) = (1 - AB)^2 - (1 - A^2)(1 - C^2) - 2(1 - AB)(AC - AB) = (C - A)^2 - A^2(C - B)^2 \ge 0,$$
since $0 \le C - B \le C - A$ and $0 \le A \le 1$. Thus $\Delta_b \le \frac{x^2 z}{x^2 + z}$ (with $\frac{0}{0} := 0$). Finally, for any $s \in (0, 1)$, $(s x^2 - (1-s) z)^2 \ge 0$ implies $\frac{x^2 z}{x^2 + z} \le s^2 x^2 + (1-s)^2 z$. Choosing $1 - s = \sqrt{\frac{c_Y}{c_X + c_Y}} \in (0, 1)$ cancels the $z$-term identically:
$$4 c_X \delta_X + 4 c_Y \delta_Y \ge 4\big(c_X - (c_X + c_Y) s^2\big) x^2 = 8\sqrt{c_Y}\big(\sqrt{c_X + c_Y} - \sqrt{c_Y}\big) x^2 = K_0(f)\,(\kappa_1 - \kappa_2)^2,$$
establishing (4.1). $\square$

---

### Lemma 2.2 (Singlet Projection and Variance-Penalized Ky Fan Interlacing)

Define the normalized singlet-sector operator $\hat{Z} := \frac{1}{\sqrt{2}} I_2 \otimes M_0$, where $\operatorname{Tr}(M_0^\dagger M_0) = 1$, and let $\sigma_1 \ge \sigma_2 \ge \sigma_3 \ge \cdots \ge 0$ ($\sum_{j \ge 1} \sigma_j^2 = 1$) be the singular values of $M_0$. Set
$$\rho := \sqrt{\sigma_1^2 + \sigma_2^2} \in [0, 1], \qquad \delta := 1 - \rho \in [0, 1], \qquad \sigma_1 = \rho \cos\!\left(\frac{\pi}{4} - \epsilon\right), \quad \sigma_2 = \rho \sin\!\left(\frac{\pi}{4} - \epsilon\right), \quad \epsilon \in \left[0, \frac{\pi}{4}\right].$$
Let $P_\perp := I - |u_1\rangle\langle u_1|$, $Q_\perp := I - |v_1^*\rangle\langle v_1^*|$, $\tilde{Z} := P_\perp \hat{Z} Q_\perp$ with singular values $\tilde{z}_1 \ge \tilde{z}_2 \ge \cdots \ge 0$, and $\eta := |\langle u_1|\hat{Z}|v_1^*\rangle| \ge 0$. Then:
1. $\sqrt{f} \le s_1 \eta + \sum_{k \ge 1} s_{k+1} \tilde{z}_k$.
2. $\eta \le \frac{\kappa_1 \sigma_1 + \kappa_2 \sigma_2}{\sqrt{2}} \le \frac{\rho}{2}\big(\cos\epsilon + (\kappa_1 - \kappa_2)\sin\epsilon\big)$.
3. $\|\tilde{Z}\|_F^2 \le 1 + \eta^2 - \sqrt{2}(\sigma_1 + \sigma_2)\eta + \sigma_1\sigma_2 = 1 - \frac{1}{2}\rho^2 + (\rho\cos\epsilon - \eta)^2 =: R^2$.
4. $\tilde{z}_1 \le \frac{\sigma_1}{\sqrt{2}}$ and $\tilde{z}_1 + \tilde{z}_2 \le \sqrt{2}\sigma_1 + \frac{\sigma_2}{\sqrt{2}} - \eta =: L_{12}$.

**Proof.**
1. From (2.1) and $\operatorname{Tr}(M_\mu^\dagger M_\nu) = \delta_{\mu\nu}$, $\langle \hat{Z}, X \rangle_F = \operatorname{Tr}(\hat{Z}^\dagger X) = \sqrt{f}$. Writing $X = s_1 |u_1\rangle\langle v_1^*| + X_\perp$ with $X_\perp = P_\perp X Q_\perp$, triangle and von Neumann trace inequalities give
   $$\sqrt{f} = \big|s_1 \langle u_1|\hat{Z}|v_1^*\rangle^* + \langle \tilde{Z}, X_\perp\rangle_F\big| \le s_1 \eta + \sum_{k \ge 1} s_{k+1}\tilde{z}_k.$$
2. Since $\langle u_1|\hat{Z}|v_1^*\rangle = \frac{1}{\sqrt{2}}\operatorname{Tr}(M_0 K_1)$ with $K_1 = \operatorname{Tr}_A(|v_1^*\rangle\langle u_1|)$, von Neumann's trace inequality gives $\eta \le \frac{1}{\sqrt{2}}(\kappa_1 \sigma_1 + \kappa_2 \sigma_2)$. Substituting $\sigma_1 = \frac{\rho}{\sqrt{2}}(\cos\epsilon + \sin\epsilon)$, $\sigma_2 = \frac{\rho}{\sqrt{2}}(\cos\epsilon - \sin\epsilon)$, and $\kappa_1 + \kappa_2 \le 1$ (Lemma 2.1) yields
   $$\eta \le \frac{\rho}{2}\big((\kappa_1 + \kappa_2)\cos\epsilon + (\kappa_1 - \kappa_2)\sin\epsilon\big) \le \frac{\rho}{2}\big(\cos\epsilon + (\kappa_1 - \kappa_2)\sin\epsilon\big).$$
3. Let $M_0 = \sum_{j \ge 1} \sigma_j |p_j\rangle\langle q_j|$ be an SVD of $M_0$. Expanding $\|\tilde{Z}\|_F^2 = \operatorname{Tr}(P_\perp \hat{Z} Q_\perp \hat{Z}^\dagger)$ gives
   $$\|\tilde{Z}\|_F^2 = 1 + \eta^2 - \langle u_1|\hat{Z}\hat{Z}^\dagger|u_1\rangle - \langle v_1^*|\hat{Z}^\dagger\hat{Z}|v_1^*\rangle = 1 + \eta^2 - \frac{1}{2}\sum_{j \ge 1} \sigma_j^2 (x_j + y_j),$$
   where $x_j := \langle p_j|\rho_{A'}^{(1)}|p_j\rangle \ge 0$, $y_j := \langle q_j|\rho_{B'}^{(1)}|q_j\rangle \ge 0$, $\sum_j x_j = \sum_j y_j = 1$. Writing $|u_1\rangle = \sum_{a=0}^1 |a\rangle|\alpha_a\rangle$ and $|v_1^*\rangle = \sum_{a=0}^1 |a\rangle|\tilde{\beta}_a\rangle$, Cauchy–Schwarz over $a \in \{0, 1\}$ gives $|\langle u_1|(I_2 \otimes |p_j\rangle\langle q_j|)|v_1^*\rangle| \le \sqrt{x_j y_j} =: w_j$. Thus $\sum_j w_j \le 1$, $\frac{x_j+y_j}{2} \ge w_j$, and $\sum_j \sigma_j w_j \ge \sqrt{2}\eta$. Since $\sigma_1 \ge \sigma_2 \ge \sigma_j$ for all $j \ge 3$, we have $(\sigma_j - \sigma_1)(\sigma_j - \sigma_2) \ge 0$ for **every** $j \ge 1$, i.e. $\sigma_j^2 \ge (\sigma_1 + \sigma_2)\sigma_j - \sigma_1\sigma_2$. Multiplying by $w_j \ge 0$ and summing gives
   $$\frac{1}{2}\sum_{j \ge 1} \sigma_j^2(x_j + y_j) \ge \sum_{j \ge 1} \sigma_j^2 w_j \ge (\sigma_1 + \sigma_2)\sqrt{2}\eta - \sigma_1\sigma_2.$$
   Substituting $\sqrt{2}(\sigma_1 + \sigma_2) = 2\rho\cos\epsilon$ and $\sigma_1\sigma_2 = \frac{1}{2}\rho^2(2\cos^2\epsilon - 1)$ completes the square to $R^2 = 1 - \frac{1}{2}\rho^2 + (\rho\cos\epsilon - \eta)^2$.
4. The singular values of $\hat{Z} = \frac{1}{\sqrt{2}}I_2 \otimes M_0$ are $(\frac{\sigma_1}{\sqrt{2}}, \frac{\sigma_1}{\sqrt{2}}, \frac{\sigma_2}{\sqrt{2}}, \frac{\sigma_2}{\sqrt{2}}, \dots)$. Since $\tilde{Z}$ is a compression of $\hat{Z}$, $\tilde{z}_1 \le \frac{\sigma_1}{\sqrt{2}}$. Moreover, let $C_2$ be the $3 \times 3$ compression of $\hat{Z}$ onto $\operatorname{span}(u_1, \tilde{u}_1, \tilde{u}_2)$ (left) and $\operatorname{span}(v_1^*, \tilde{v}_1, \tilde{v}_2)$ (right), where $(\tilde{u}_k, \tilde{v}_k)$ are the top two singular vector pairs of $\tilde{Z}$. Rotating the first row of $C_2$ by a unit phase $e^{-i\theta}$ so $e^{-i\theta}\langle u_1|\hat{Z}|v_1^*\rangle = \eta$ produces a $3\times 3$ matrix $D C_2$ with diagonal entries $(\eta, \tilde{z}_1, \tilde{z}_2)$ and the same singular values as $C_2$. By Ky Fan's trace-norm inequality,
   $$\eta + \tilde{z}_1 + \tilde{z}_2 = \operatorname{Tr}(D C_2) \le \|C_2\|_1 \le \frac{\sigma_1}{\sqrt{2}} + \frac{\sigma_1}{\sqrt{2}} + \frac{\sigma_2}{\sqrt{2}} = \sqrt{2}\sigma_1 + \frac{\sigma_2}{\sqrt{2}}. \qquad \square$$

---

### Lemma 2.3 (Arbitrary-Dimension Tail Majorization Split)

For any purification with $p_1 > 1/2$ and $Q = \sum_{i \ge 4} p_i$, one of three exhaustive cases holds:
- **Subcase 2a ($Q > p_3$ and $p_2 \le \frac{1-p_1}{3}$):** Then $p_i \le \frac{1-p_1}{3}$ for all $i \ge 2$, so $(p_1, \frac{1-p_1}{3}, \frac{1-p_1}{3}, \frac{1-p_1}{3}) \succ p$. By Lemma 2.1, $p_1 \le a_f^2$, and since $g(q) := h(q) + 3 h(\frac{1-q}{3})$ is strictly decreasing on $[1/4, 1]$ while $p_1 > 1/2 > 1/4$, we obtain immediately $H(p) \ge g(p_1) \ge g(a_f^2) = C(f)$.
- **Branch 1 ($Q \le p_3$):** Set $\hat{s} := (s_1, s_2, s_3, \sqrt{Q})$. Then $\hat{s}_1 \ge \hat{s}_2 \ge \hat{s}_3 \ge \hat{s}_4 \ge 0$, $\|\hat{s}\|_2 = 1$, $\hat{s}^2 \succ p$ (hence $H(p) \ge H(\hat{s}^2)$), and Cauchy–Schwarz on $k \ge 3$ gives $\sqrt{f} \le \hat{s}_1 \eta + \hat{s}_2 w_1 + \hat{s}_3 w_2 + \hat{s}_4 w_3$ with $w_1 = \tilde{z}_1$, $w_2 = \tilde{z}_2$, $w_3 = \sqrt{\sum_{k \ge 3} \tilde{z}_k^2}$.
- **Branch 2 ($Q > p_3$ and $p_2 > \frac{1-p_1}{3}$):** Set $\tilde{p}_3 := \frac{p_3 + Q}{2} = \frac{1 - p_1 - p_2}{2}$ and $\hat{s} := (s_1, s_2, \sqrt{\tilde{p}_3}, \sqrt{\tilde{p}_3})$. Then $p_2 > \tilde{p}_3 > p_3 \ge p_i$ ($i \ge 3$), so $\hat{s}_1 \ge \hat{s}_2 > \hat{s}_3 = \hat{s}_4 > 0$, $\|\hat{s}\|_2 = 1$, $\hat{s}^2 \succ p$ (hence $H(p) \ge H(\hat{s}^2)$), and Cauchy–Schwarz on $k \ge 2$ gives $\sqrt{f} \le \hat{s}_1 \eta + \hat{s}_2 w_1 + \hat{s}_3 w_2 + \hat{s}_4 w_3$ with $w_1 = \tilde{z}_1$ and $w_2 = w_3 = \sqrt{(\|\tilde{Z}\|_F^2 - \tilde{z}_1^2)/2}$.

In both Branch 1 and Branch 2, we define explicit polynomial partial-sum upper bounds $(W_1, W_{12}, W_{123})$ satisfying $w_1 \le W_1$, $w_1 + w_2 \le W_{12}$, and $w_1 + w_2 + w_3 \le W_{123}$:
- Common $W_{123} := \frac{3}{2} + (R^2 - \frac{3}{4})$: since $w_1 + w_2 + w_3 \le \sqrt{3}\sqrt{w_1^2 + w_2^2 + w_3^2} \le \sqrt{3} R$ and $\frac{3}{2} + R^2 - \frac{3}{4} - \sqrt{3}R = (R - \frac{\sqrt{3}}{2})^2 \ge 0$, we have $w_1 + w_2 + w_3 \le W_{123}$.
- **Branch 1:** $W_1^{(1)} := \frac{\sigma_1}{\sqrt{2}} + \frac{\delta}{2} \ge \frac{\sigma_1}{\sqrt{2}} \ge w_1$, and $W_{12}^{(1)} := L_{12} + \delta \ge L_{12} \ge w_1 + w_2$ (since $\delta = 1 - \rho \ge 0$).
- **Branch 2:** $W_1^{(2)} := \frac{\sigma_1}{\sqrt{2}} \ge w_1$, and $W_{12}^{(2)} := \frac{1}{4} + \frac{1}{2} R^2 + W_1^{(2)} - \frac{1}{2}(W_1^{(2)})^2$. Indeed, for every $t \ge 0$, $\sqrt{t/2} \le \frac{1}{4} + \frac{t}{2}$ (as $(\frac{1}{4}+\frac{t}{2})^2 - \frac{t}{2} = (\frac{1}{4} - \frac{t}{2})^2 \ge 0$). Applying this to $t = R^2 - w_1^2 \ge 0$ gives $w_1 + w_2 \le \frac{1}{4} + \frac{1}{2}R^2 + (w_1 - \frac{1}{2}w_1^2) \le W_{12}^{(2)}$, because $0 \le w_1 \le W_1^{(2)} \le \frac{1}{\sqrt{2}} < 1$ and $s \mapsto s - s^2/2$ is increasing on $[0, 1]$. $\square$

---

### Lemma 2.4 ($\mu$-Uhlmann Dual + Exact Rational Bernstein–SOS Certificate)

Set the fixed rational parameters $\gamma := \frac{2}{25}$, $\kappa := \frac{2}{5}$, and for $f \in [1/4, 2/5]$ define
$$\lambda(f) := 2\gamma + 2\kappa b_f > 0, \qquad \mu(f) := 1 + \gamma - \kappa(a_f - b_f) > 0.$$
(Note $\mu(f) \ge 1 + \frac{2}{25} - \frac{2}{5} = \frac{17}{25} > 0$.) Then in both Branch 1 and Branch 2 of Lemma 2.3,
$$\hat{s}_1 - \gamma(\hat{s}_2 + \hat{s}_3 + \hat{s}_4) \le a_f - 3\gamma b_f. \tag{4.2}$$

**Proof.** Using $\sqrt{f} = \frac{a_f + 3 b_f}{2}$ (valid on $f \ge 1/4$), verify the exact identity
$$(a_f - 3\gamma b_f) + \lambda \sqrt{f} = (1 + \gamma) a_f + \kappa b_f(a_f + 3b_f) = \mu a_f + \kappa(a_f^2 + 3 b_f^2) = \mu a_f + \kappa. \tag{4.3}$$
By Lemma 2.3, $\lambda\sqrt{f} \le \lambda(\hat{s}_1 \eta + \hat{s}_2 w_1 + \hat{s}_3 w_2 + \hat{s}_4 w_3)$. Adding $\hat{s}_1 - \gamma(\hat{s}_2 + \hat{s}_3 + \hat{s}_4)$ gives
$$\big[\hat{s}_1 - \gamma(\hat{s}_2 + \hat{s}_3 + \hat{s}_4)\big] + \lambda\sqrt{f} \le \mu \hat{s}_1 + (1 - \mu + \lambda\eta)\hat{s}_1 + \sum_{j=1}^3 (\lambda w_j - \gamma)\hat{s}_{j+1}.$$
Because $\hat{s}_2 \ge \hat{s}_3 \ge \hat{s}_4 \ge 0$ and $\lambda > 0$, **Abel summation** gives
$$\sum_{j=1}^3 w_j \hat{s}_{j+1} = (\hat{s}_2 - \hat{s}_3) w_1 + (\hat{s}_3 - \hat{s}_4)(w_1 + w_2) + \hat{s}_4(w_1 + w_2 + w_3) \le \sum_{j=1}^3 w_{\mathrm{eff},j} \hat{s}_{j+1},$$
where $w_{\mathrm{eff}} := (W_1, W_{12} - W_1, W_{123} - W_{12})$. Next, **plain 4-term Cauchy–Schwarz** (using $\|\hat{s}\|_2 = 1$) gives
$$(1 - \mu + \lambda\eta)\hat{s}_1 + \sum_{j=1}^3 (\lambda w_{\mathrm{eff},j} - \gamma)\hat{s}_{j+1} \le \sqrt{A^2 + \sum_{j=1}^3 (\lambda w_{\mathrm{eff},j} - \gamma)^2}, \qquad A := 1 - \mu + \lambda\eta.$$
Define the deviations from canonical $\Delta\eta := \eta - \frac{1}{2}$, $\Delta R^2 := R^2 - \frac{3}{4}$, $d_1 := W_1 - \frac{1}{2}$, $d_2 := (W_{12} - W_1) - \frac{1}{2}$, $d_3 := (W_{123} - W_{12}) - \frac{1}{2}$, so $d_1 + d_2 + d_3 = W_{123} - \frac{3}{2} = \Delta R^2$. Since $A = \kappa a_f + \lambda\Delta\eta$, $\lambda w_{\mathrm{eff},j} - \gamma = \kappa b_f + \lambda d_j$, and $a_f^2 + 3 b_f^2 = 1$, exact expansion gives
$$A^2 + \sum_{j=1}^3 (\lambda w_{\mathrm{eff},j} - \gamma)^2 = \kappa^2 + 2\kappa\lambda(a_f \Delta\eta + b_f \Delta R^2) + \lambda^2\big((\Delta\eta)^2 + d_1^2 + d_2^2 + d_3^2\big).$$
By concavity of $\sqrt{\cdot}$, $\sqrt{\kappa^2 + \Delta} \le \kappa + \frac{\Delta}{2\kappa}$ for all $\Delta \ge -\kappa^2$. Substituting $\mu \hat{s}_1 \le \mu(a_f - K_0(f)(\kappa_1 - \kappa_2)^2)$ (Lemma 2.1), using (4.3), and dividing by $\lambda a_f > 0$, we see that (4.2) follows if
$$-C_1(f)(\kappa_1 - \kappa_2)^2 + \Delta\eta + \beta(f)\Delta R^2 + C_3(f)\big((\Delta\eta)^2 + d_1^2 + d_2^2 + d_3^2\big) \le 0, \tag{4.4}$$
where $\beta(f) := \frac{b_f}{a_f}$, $C_1(f) := \frac{\mu(f) K_0(f)}{\lambda(f) a_f}$, and $C_3(f) := \frac{\lambda(f)}{2\kappa a_f}$.

**Step A (Elimination of $\kappa_1 - \kappa_2$):** Split into two exhaustive modes:
- **Mode A ($\eta > \frac{\rho}{2}\cos\epsilon$):** Necessarily $\rho > 0$ and $\epsilon > 0$; setting $x := \frac{2\eta/\rho - \cos\epsilon}{\sin\epsilon}$, Lemma 2.2(2) forces $0 < x \le \kappa_1 - \kappa_2 \le 1$, so $(\kappa_1 - \kappa_2)^2 \ge x^2$ and $\eta = \frac{\rho}{2}(\cos\epsilon + x\sin\epsilon)$ with $x \in [0, 1]$.
- **Mode B ($0 \le \eta \le \frac{\rho}{2}\cos\epsilon$):** Write $\eta = \frac{\rho}{2}(1 - \alpha)\cos\epsilon$ with $\alpha \in [0, 1]$ and drop $-C_1(f)(\kappa_1-\kappa_2)^2 \le 0$.

**Step B (Elimination of $f \in [1/4, 2/5]$ via affine envelope in $\beta$):** Set $\beta_{\max} := \frac{47}{500}$, and define the affine functions of $\beta \in [0, \beta_{\max}]$:
$$\ell_1(\beta) := \frac{4}{5}\!\left(1 - \frac{\beta}{\beta_{\max}}\right) + \frac{57}{100}\frac{\beta}{\beta_{\max}}, \qquad \ell_3(\beta) := \frac{21}{100}\!\left(1 - \frac{\beta}{\beta_{\max}}\right) + \frac{3}{10}\frac{\beta}{\beta_{\max}}.$$
Across 1,000 outward-rounded 50-digit interval slices covering $f \in [1/4, 2/5]$ (`verify.py`, Suite 3A), we certify simultaneously:
$$\beta_{\max} - \beta(f) \ge 1.580 \times 10^{-4} > 0, \qquad C_1(f) - \ell_1(\beta(f)) \ge 4.026 \times 10^{-3} > 0, \qquad \ell_3(\beta(f)) - C_3(f) \ge 3.044 \times 10^{-3} > 0.$$
Replacing $(C_1(f), C_3(f))$ by $(\ell_1(\beta), \ell_3(\beta))$ yields a bound that is **affine in $\beta \in [0, \beta_{\max}]$**; hence its maximum over $\beta \in [0, \beta_{\max}]$ is achieved at one of the two rational endpoints:
- **Endpoint 0:** $(\beta, c_1, c_3) = (0, \frac{4}{5}, \frac{21}{100})$,
- **Endpoint 1:** $(\beta, c_1, c_3) = (\frac{47}{500}, \frac{57}{100}, \frac{3}{10})$.

**Step C (Exact Rational Weierstrass–Bernstein–SOS Certificate):** Perform the exact rational Weierstrass substitution
$$\cos\epsilon = \frac{1 - t^2}{1 + t^2}, \qquad \sin\epsilon = \frac{2t}{1 + t^2}, \qquad t = t_{\max} u, \quad t_{\max} := \frac{5}{12}, \quad u \in [0, 1].$$
Because $(1 + \frac{5}{12})^2 = \frac{289}{144} > 2$, we have $\frac{5}{12} > \sqrt{2} - 1 = \tan(\pi/8)$, so $u \in [0, 1]$ covers all $\epsilon \in [0, \pi/4]$. Setting $D(u) := 1 + t^2 > 0$ and clearing the positive denominator $D(u)^4$ yields, for each of the 8 cases `(Mode in {A, B}) x (Branch in {1, 2}) x (Endpoint in {0, 1})`, an exact multivariate rational polynomial $Q(d, u, x) \in \mathbb{Q}[d, u, x]$ on $[0, 1]^3$ (with $x$ denoting $\alpha$ in Mode B). In Mode A, to cancel the positive $x u$ cross-term at the corner $(0,0,0)$, we add the manifestly nonnegative exact rational square
$$S(u, x) := \alpha_e \big(x - \lambda_s u\big)^2 D(u)^2 \ge 0, \qquad \lambda_s := \frac{(1 - \beta) t_{\max}}{2 \alpha_e},$$
with $\alpha_e = \frac{3}{5}$ at Endpoint 0 and $\alpha_e = \frac{11}{20}$ at Endpoint 1, setting $Q_{\mathrm{cert}} := Q + S$ in Mode A and $Q_{\mathrm{cert}} := Q$ in Mode B. Every $Q_{\mathrm{cert}}$ has exact multi-degree $(4, 8, 4)$ (hence $5 \times 9 \times 5 = 225$ Bernstein coefficients on $[0, 1]^3$). In **100% exact arbitrary-precision rational arithmetic (`fractions.Fraction`)** (`verify.py`, Suite 3B), every single one of the $8 \times 225 = 1,800$ exact rational Bernstein coefficients is $\le 0$ (zero positive coefficients, maximum $= 0$ attained at $(0,0,0)$). Since every Bernstein basis polynomial is nonnegative on $[0, 1]^3$, we conclude $Q \le Q_{\mathrm{cert}} \le 0$ everywhere on $[0, 1]^3$, proving (4.4) and hence (4.2). $\square$

---

### Lemma 2.5 (Generalized Lemma IV.2 for $\gamma = 2/25$)

For $\gamma = \frac{2}{25}$ and every $c \in [a_{2/5} - 3\gamma b_{2/5}, 1]$ (note $a_{2/5} - 3\gamma b_{2/5} = 0.9648191269\ldots$), every vector $\hat{s} = (\hat{s}_1, \hat{s}_2, \hat{s}_3, \hat{s}_4)$ with $\hat{s}_1 \ge \hat{s}_2 \ge \hat{s}_3 \ge \hat{s}_4 \ge 0$, $\|\hat{s}\|_2 = 1$, and $\hat{s}_1 - \gamma(\hat{s}_2 + \hat{s}_3 + \hat{s}_4) \le c$ satisfies
$$H(\hat{s}_1^2, \hat{s}_2^2, \hat{s}_3^2, \hat{s}_4^2) \ge H(a^2, b^2, b^2, b^2),$$
where $a > b \ge 0$ solve $a^2 + 3b^2 = 1$ and $a - 3\gamma b = c$.

**Proof.** For $c = 1$ ($f = 1/4$), $(1, 0, 0, 0)$ achieves $0$. Assume $c < 1$. Since $c > 0.96 > 1/\sqrt{2}$, every feasible vector has $\hat{s}_1 \ge c > 0.96$, hence $\hat{s}_1^2 > 0.92 > \hat{s}_2^2$, so $\hat{s}_1 > \hat{s}_2$. By concavity of $H$, the constraint is active ($\hat{s}_1 - \gamma(\hat{s}_2 + \hat{s}_3 + \hat{s}_4) = c$) at any global minimizer. If $\hat{s}_4 = 0$, perturbing $\hat{s}_4(\epsilon) = \epsilon > 0$ and adjusting $(\hat{s}_1, \hat{s}_2)$ to maintain both constraints gives $\hat{s}_1'(0) = \frac{\gamma \hat{s}_2}{\gamma \hat{s}_1 + \hat{s}_2}$, $\hat{s}_2'(0) = -\frac{\gamma \hat{s}_1}{\gamma \hat{s}_1 + \hat{s}_2}$, and first-order entropy derivative
$$-4 \hat{s}_1 \hat{s}_2 \frac{\gamma}{\gamma \hat{s}_1 + \hat{s}_2}\ln\!\left(\frac{\hat{s}_1}{\hat{s}_2}\right) < 0,$$
contradicting minimality. Hence $\hat{s}_1 > \hat{s}_2 \ge \hat{s}_3 \ge \hat{s}_4 > 0$.

By the same KKT argument as Step 3.2, $\psi(x) = 4x\ln x + (2 - 2\lambda)x$ satisfies $\psi(\hat{s}_1) = \nu$ and $\psi(\hat{s}_j) = -\gamma \nu$ ($j = 2, 3, 4$). Strict convexity of $\psi$ limits unequal tails to Case $(1,1,2)$ or Case $(1,2,1)$, both obeying (with $u = a/d > t = b/d > 1$):
$$\frac{\gamma u \ln u}{\gamma u + 1} = \frac{t \ln t}{t - 1}. \tag{4.5}$$
For every $u > t > 1$, $\frac{u - \gamma(2t+1)}{\sqrt{u^2 + 2t^2 + 1}} < \frac{u - \gamma(t+2)}{\sqrt{u^2 + t^2 + 2}} =: c_{112,\gamma}(t)$, so Case $(1,2,1)$ is dominated by Case $(1,1,2)$. Let $c_0 := \frac{964}{1000} < 0.964819\ldots = a_{2/5} - 3\gamma b_{2/5}$. Because $u \mapsto \frac{u - \gamma(t+2)}{\sqrt{u^2 + t^2 + 2}}$ is strictly increasing for $u > 0$, we have $c_{112,\gamma}(t) < c_0 \iff u(t) < U_0(t) \iff \frac{\gamma U_0(t)\ln U_0(t)}{\gamma U_0(t) + 1} > \frac{t\ln t}{t-1}$, where
$$U_0(t) := \frac{\gamma(t+2) + c_0\sqrt{(1 - c_0^2)(t^2 + 2) + \gamma^2(t+2)^2}}{1 - c_0^2}.$$
- **For $t \in (1, 10]$:** 400 outward-rounded 50-digit interval slices (`verify.py`, Suite 3C) certify $\frac{\gamma U_0(t)\ln U_0(t)}{\gamma U_0(t) + 1} - \frac{t\ln t}{t - 1} \ge 2.422 \times 10^{-2} > 0$.
- **For $t \ge 10$:** $U_0(t) > \frac{\gamma + c_0\sqrt{1 - c_0^2 + \gamma^2}}{1 - c_0^2} t > 4.917 t > 4.9 t$, so $\gamma U_0(t) > 3.92$ and
  $$\frac{\gamma U_0(t)\ln U_0(t)}{\gamma U_0(t)+1} - \frac{t\ln t}{t-1} > \ln(4.9) - \frac{\ln(49)}{0.08 \cdot 49 + 1} - \frac{\ln 10}{9} > 0.5423 > 0.$$

Therefore **no unequal-tail stationary point exists** for any $c \ge a_{2/5} - 3\gamma b_{2/5}$, forcing $\hat{s}_2 = \hat{s}_3 = \hat{s}_4$ and $H(\hat{s}^2) \ge H(a^2, b^2, b^2, b^2)$. $\square$

### Completion of Proof of Theorem 2

For $f \in [1/4, 2/5]$, $a_f - 3\gamma b_f = \frac{1}{2}(\sqrt{f} + \sqrt{3(1-f)}) - \frac{3}{25}(\sqrt{f} - \sqrt{(1-f)/3}) = \frac{19}{50}\sqrt{f} + \frac{27}{50}\sqrt{3(1-f)}$ is strictly decreasing on $[1/4, 2/5]$ (its derivative vanishes at $f = \frac{361}{2548} \approx 0.1417 < 1/4$), so $a_f - 3\gamma b_f \ge a_{2/5} - 3\gamma b_{2/5} > c_0$ for all $f \in [1/4, 2/5]$. Combining Lemmas 2.3, 2.4, and 2.5 yields $H(p) \ge H(\hat{s}^2) \ge C(f)$ for every finite-dimensional complex purification of $W(f)$. Matching with the canonical purification proves $F(f) = C(f)$ throughout $[1/4, 2/5]$. $\square$

---

## 5. Proof of Theorems 3 and 4: Achievable Families, Refutation of $F = 1$ Folklore, Bifurcation $f_2$, and Transitions

### 5.1. Explicit $\mathrm{U}(1)$-Covariant Purification Families ($\le 2$ Real Variables)

We construct four explicit families of orthonormal matrix 4-tuples $(M_0, M_x, M_y, M_z)$ in (2.1) (where $M_\pm := M_x \pm i M_y$, so $M_x = \frac{1}{2}(M_+ + M_-)$ and $M_y = \frac{-i}{2}(M_+ - M_-)$):

1. **Regime I — 2-parameter $(2, 3)$ family `Type I` ($\theta, \phi \in \mathbb{R}$):**
   $$M_0 = \begin{pmatrix} \cos\theta & 0 & 0 \\ 0 & \sin\theta & 0 \end{pmatrix}, \quad M_z = \begin{pmatrix} -\sin\theta & 0 & 0 \\ 0 & \cos\theta & 0 \end{pmatrix}, \quad M_+ = \begin{pmatrix} 0 & 0 & 0 \\ \sqrt{2} & 0 & 0 \end{pmatrix}, \quad M_- = \begin{pmatrix} 0 & \sqrt{2}\cos\phi & 0 \\ 0 & 0 & \sqrt{2}\sin\phi \end{pmatrix}.$$
   Orthonormality $\operatorname{Tr}(M_\mu^\dagger M_\nu) = \delta_{\mu\nu}$ holds identically. The $4 \times 6$ matrix $X$ decomposes into three orthogonal $\mathrm{U}(1)$-charge blocks yielding exact Schmidt probabilities:
   $$p_a = \frac{(v\cos\theta - u\sin\theta)^2}{2}, \qquad p_b = \frac{(v\sin\theta - u\cos\theta)^2}{2} + u^2\sin^2\phi,$$
   and the squared singular values of the $2 \times 2$ matrix
   $$B_{\mathrm{I}} = \begin{pmatrix} (v\cos\theta + u\sin\theta)/\sqrt{2} & -u\cos\phi \\ -u & (v\sin\theta + u\cos\theta)/\sqrt{2} \end{pmatrix}.$$
   - *Closed-form rank-2 specialization on $(0, 1/4)$:* Since $0 < v < u$, choose $\tan\theta = v/u$ and $\cos\phi = v/u \in (0, 1)$. Then $p_a = 0$ and $\det(B_{\mathrm{I}}) = uv - u^2(v/u) = 0$, leaving a rank-2 spectrum with
     $$p_b = \frac{(u^2 - v^2)(3u^2 + v^2)}{2(u^2 + v^2)} = \frac{1 - 4f}{2(1 + 2f)}, \qquad 1 - p_b = \frac{1 + 8f}{2(1 + 2f)}.$$
     Hence $F(f) \le h_2\!\left(\frac{1 + 8f}{2(1 + 2f)}\right) < 1$ for every $f \in (0, 1/4)$. At $f = 0.004$, $F(0.004) \le h_2(1.032/2.016) = 0.999591034189\ldots < 1$, refuting the folklore that $F(f) = 1$ on $[0, 0.004]$. Optimizing over $(\theta, \phi)$ yields a slight further improvement with a small nonzero third eigenvalue ($p_3 \sim 10^{-7}$), with a numerical crossing of $C(f)$ at $f_1 = 0.005428014570690\ldots$.

2. **Regime II/IIIa — 0-parameter Canonical family ($\phi = 0, \theta = \pi/4$ in Type I):** Recovers $C(f)$.

3. **Regime IIIb — 1-parameter $(2, 2)$ axial-broken family ($\epsilon \in [0, \pi/4]$, setting $\theta = \pi/4 - \epsilon$):**
   $$M_0 = \operatorname{diag}(\cos\theta, \sin\theta), \qquad M_z = \operatorname{diag}(\sin\theta, -\cos\theta), \qquad M_x = \frac{\sigma_x}{\sqrt{2}}, \qquad M_y = \frac{\sigma_y}{\sqrt{2}}.$$
   Its exact closed-form Schmidt amplitudes are
   $$s_{1,3}(\epsilon) = \frac{v+u}{2}\cos\epsilon \pm \sqrt{u^2 + \frac{(v-u)^2}{4}\sin^2\epsilon}, \qquad s_{2,4}(\epsilon) = \frac{(v-u)\cos\epsilon \pm (v+u)\sin\epsilon}{2}. \tag{5.1}$$
   *Proof of canonical failure throughout $(f_2, 1)$:* For $f \in (1/4, 1)$ ($v > u$), at $\epsilon = 0$ we have $s_1(0) = a_f$, $s_2(0) = s_3(0) = s_4(0) = b_f > 0$. Expanding $p_i(\epsilon) = s_i(\epsilon)^2$ to $O(\epsilon^2)$ gives $p_1'(0) = p_3'(0) = 0$, $p_2'(0) = -p_4'(0) = b_f(v+u)$, and $p_1''(0) = -\frac{a_f(u^2 + 4uv - v^2)}{2u}$ with $\sum_{i=2}^4 p_i''(0) = -p_1''(0)$. Hence the second derivative of $H_{\mathrm{nats}}(p(\epsilon))$ at $\epsilon = 0$ is
   $$H_{\mathrm{nats}}''(0) = -p_1''(0)\ln\!\left(\frac{a_f^2}{b_f^2}\right) - \sum_{i=1}^4 \frac{(p_i'(0))^2}{p_i(0)} = 2u^2 \varphi(r), \qquad r := \frac{v}{u} = \sqrt{\frac{3f}{1-f}} > 1,$$
   where $\varphi(r) = \frac{(r+3)(1 + 4r - r^2)}{4}\ln\!\left(\frac{r+3}{r-1}\right) - (r+1)^2$.
   - For $r \ge 2 + \sqrt{5} \approx 4.2361$, $1 + 4r - r^2 \le 0$ so $\varphi(r) < 0$ immediately.
   - For $r \in [2, 4.25]$, 200 outward-rounded 50-digit interval slices (`verify.py`, Suite 4C) certify $\varphi'(r) \le -8.876 < 0$, with $\varphi(2) > 0 > \varphi(2.2)$.
   - For $r \in (1, 2]$, $\varphi(r) > 0$ (100 interval slices on $[1.01, 2]$ certify $\varphi(r) \ge 0.9473 > 0$, while on $(1, 1.01]$, $\frac{(r+3)(1+4r-r^2)}{4} > 4$, $\ln\frac{r+3}{r-1} > \ln 400 > 5.9$, and $(r+1)^2 < 4.05$).
   Therefore $\varphi$ has a unique root $r_2 = 2.116162863259898034954321502266\ldots$ on $(1, \infty)$, corresponding to $f_2 = \frac{r_2^2}{3 + r_2^2} = 0.598831007668955240330326849600\ldots$, and $\varphi(r) < 0$ for **every** $r > r_2$. Consequently $H_{\mathrm{nats}}''(0) < 0$ for every $f \in (f_2, 1)$, proving $F(f) < C(f)$ throughout $(f_2, 1)$.

4. **Regime IV — 1-parameter $(2, 3)$ family `Type IV` ($\theta \in [-\arctan(u/v), 0]$):**
   $$M_0 = \begin{pmatrix} \cos\theta & 0 & 0 \\ 0 & \sin\theta & 0 \end{pmatrix}, \quad M_z = \begin{pmatrix} \sin\theta\cos\alpha & 0 & \sin\alpha \\ 0 & -\cos\theta\cos\alpha & 0 \end{pmatrix}, \quad M_- = \begin{pmatrix} 0 & \sqrt{2} & 0 \\ 0 & 0 & 0 \end{pmatrix}, \quad M_+ = \begin{pmatrix} 0 & 0 & 0 \\ \sqrt{2}\cos\phi & 0 & \sqrt{2}\sin\phi \end{pmatrix},$$
   with $\cos\alpha := -\frac{v}{u}\tan\theta \in [0, 1]$, $\sin\alpha := \sqrt{1 - \cos^2\alpha}$. This choice annihilates the $Q = +3/2$ block identically ($p_4 = 0$). Setting $s := \sqrt{2f}\,|\sin\theta| \in \big[0, \sqrt{\frac{2f(1-f)}{1+2f}}\big]$ and choosing $\phi$ via Cauchy–Schwarz to maximize the inner product of the two rows of the remaining $2\times 3$ block reduces the exact rank-3 spectrum to:
   $$p_b(s) = \frac{1 + 2f}{6} - s^2, \qquad \{\lambda_+(s), \lambda_-(s)\} = \operatorname{spec}\begin{pmatrix} \frac{1}{2} & \sqrt{\frac{1-f}{3}}\!\left(\sqrt{\frac{1+2f}{6}} + s\right) \\ \sqrt{\frac{1-f}{3}}\!\left(\sqrt{\frac{1+2f}{6}} + s\right) & \frac{1-f}{3} + s^2 \end{pmatrix}. \tag{5.2}$$
   - *Closed-form rank-2 specialization on $(1/4, 1)$:* Choosing $s = s_{\mathrm{rank2}} := \frac{(1-f)/3}{\sqrt{(1+2f)/6}}$ (valid for all $f \in (1/4, 1)$ since $s_{\mathrm{rank2}} \le s_{\max} \iff u^2 \le v^2 \iff f \ge 1/4$) makes the $2\times 2$ determinant vanish identically, yielding the exact rank-2 spectrum $\big(\frac{3}{2(1+2f)}, \frac{4f-1}{2(1+2f)}, 0, 0\big)$ and proving $F(f) \le h_2\!\left(\frac{3}{2(1+2f)}\right) < 1$ for every $f \in (1/4, 1)$. Optimizing over $s$ strictly beats Regime IIIb for all $f > f_3 = 0.680703262883750\ldots$.

### 5.2. Proof of Theorem 3 (Non-Analytic Transition Points)

1. By Theorems 1 and 2, $F(f) = C(f)$ on the two-sided neighborhood $[f_{\mathrm{low}}, 2/5]$ of $f = 1/4$. Expanding $b_f = \frac{1}{2}|\sqrt{f} - \sqrt{(1-f)/3}| = \frac{2}{3}|f - 1/4| + O((f-1/4)^2)$ yields $t_f = b_f^2 = \frac{4}{9}(f - 1/4)^2 + O((f-1/4)^3)$, $q_f = 1 - 3 t_f$, and
   $$F(f) = -q_f \log_2 q_f - 3 t_f \log_2 t_f = -\frac{4}{3}\!\left(f - \frac{1}{4}\right)^2 \log_2\!\left(\frac{4}{9}\!\left(f - \frac{1}{4}\right)^2\right) + O\!\left(\left(f - \frac{1}{4}\right)^2\right).$$
   Thus $F'(1/4) = 0$ continuously while $F''(f) = -\frac{8}{3\ln 2}\ln|f - 1/4| + O(1) \to +\infty$ as $f \to 1/4$, so $F$ is not real analytic at $f = 1/4$.
2. On $(f_{\mathrm{low}}, 1/4)$ and $(1/4, 2/5)$, both $q_f$ and $t_f$ are strictly positive real-analytic functions of $f$, so $F(f) = C(f)$ is real analytic with no transitions (in particular $f = 1/64$ is not a transition).
3. Define $f_{\mathrm{tr},1} := \inf\{f_0 \in (0, 1/4) : F(f) = C(f)\ \forall f \in [f_0, 1/4]\}$. By Theorem 1, $f_{\mathrm{tr},1} \le f_{\mathrm{low}}$; put $x=542736130/10^{11}$. The explicit rank-two trial in Theorem 4(1) satisfies
$$(\ln 2)\left[C(x)-h_2\left(\frac{1+8x}{2(1+2x)}\right)\right]>10^{-12}.$$
Suite 4C evaluates this single rational input by interval arithmetic with outward padding for square roots and logarithms. Every interval of canonical equality ending at $1/4$ must therefore start above $x$, so $f_{\mathrm{tr},1}\ge x$. The numerical Type I crossover $f_1$ is not used for this inference. If $F$ were real analytic at $f_{\mathrm{tr},1}$, then because $F(f) = C(f)$ on $(f_{\mathrm{tr},1}, 1/4)$ and $C$ is real analytic on $(0, 1/4)$, the identity theorem for real-analytic functions would force $F(f) = C(f)$ on $(f_{\mathrm{tr},1} - \varepsilon, 1/4)$ for some $\varepsilon > 0$, contradicting the definition of $f_{\mathrm{tr},1}$. Hence $f_{\mathrm{tr},1} \in [0.00542736130, f_{\mathrm{low}}]$ is a non-analytic transition point. By the exact symmetric argument using Theorem 2 and Theorem 4(2), $f_{\mathrm{tr},2} := \sup\{f_0 \in (1/4, 1) : F(f) = C(f)\ \forall f \in [1/4, f_0]\} \in [2/5, f_2]$ is also a non-analytic transition point. $\square$

---

## 6. Scope Assessment and Open Questions

- **Proved globally over all finite-dimensional complex purifications:**
  1. $F(f) = C(f)$ on $[f_{\mathrm{low}}, 2/5] \approx [0.01152187, 0.40]$ (Theorems 1 & 2);
  2. $3.81\times$ wider von Neumann nonadditivity $[f_{\mathrm{low}}, f_*)$ (Theorem 1);
  3. Exact transition at $f = 1/4$, absence of transitions on $(f_{\mathrm{low}}, 1/4) \cup (1/4, 2/5)$, and existence of transitions $f_{\mathrm{tr},1} \in [0.00542736130, f_{\mathrm{low}}]$ and $f_{\mathrm{tr},2} \in [2/5, f_2]$ (Theorem 3);
  4. Explicit closed-form rank-2 bounds proving $F(f) < 1$ on all of $(0, 1)$ (refuting $F = 1$ on $[0, 0.004]$), exact canonical-failure proof $F(f) < C(f)$ on all of $(f_2, 1)$, and the complete 4-regime $\le 2$-variable $\mathrm{U}(1)$-covariant upper bound across $[0, 1]$ (Theorem 4).
- **Remaining open parts:** Rigorous global lower bounds matching the $\mathrm{U}(1)$-covariant upper bound on $(0, f_{\mathrm{low}}) \cup (2/5, 1)$ (in particular, extending canonical optimality from $f_{\mathrm{low}}$ down to $f_1 \approx 0.005428$ and from $2/5$ up to $f_2 \approx 0.598831$, and proving optimality of the symmetry-broken Regimes I, IIIb, and IV on $(0, f_1) \cup (f_2, 1)$).

---

## References

1. B. M. Terhal, M. Horodecki, D. W. Leung, and D. P. DiVincenzo, *The entanglement of purification*, J. Math. Phys. **43**, 4286–4298 (2002), `arXiv:quant-ph/0202044v3`.
2. M. Christandl and A. Winter, *Uncertainty, monogamy, and locking of quantum correlations*, IEEE Trans. Inf. Theory **51**(9), 3159–3165 (2005), `arXiv:quant-ph/0501090v2`.
3. J. Chen and A. Winter, *Non-additivity of the entanglement of purification (beyond reasonable doubt)*, `arXiv:1206.1307v1` (2012).
4. Z. Baghali Khanian and A. Negari, *Nonadditivity of the von Neumann entanglement of purification*, `arXiv:2610.03630v1` (2026).
