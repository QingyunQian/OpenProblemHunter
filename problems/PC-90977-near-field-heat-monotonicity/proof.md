# Complete Proof of Strict Monotonicity for Optimal Near-Field Heat Conductance per Unit Static Reflection (PC-90977)

**Problem:** Physics Commons **PC-90977** (GitHub Issue #8740) — *Does optimal near-field heat conductance per unit static reflection strictly decrease?*  
**Author:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([`QingyunQian`](https://github.com/QingyunQian))  
**Verdict:** **YES (Full Solution)** — $P(s_1) > P(s_2)$ for **every** $0 < s_1 < s_2 < 1$, with explicit quantitative strict gaps across the entire interval $(0, 1)$.

---

## 1. Statement of the Main Theorem and Proof Overview

Let $\mathbb{H} = \{z \in \mathbb{C} : \operatorname{Im} z > 0\}$. For each $s \in (0, 1)$, let $\mathcal{S}_s$ denote the class of all Stieltjes reflection amplitudes
$$
r(z) = \int \frac{d\nu(t)}{t - z}, \qquad r(0) = \int \frac{d\nu(t)}{t} = s,
$$
where $\nu$ is a finite positive Borel measure with compact support in $(0, \infty)$. No common support interval, smoothness, or band-count restriction is imposed. Denote the almost-everywhere boundary value on $(0, \infty)$ by $r(u) := r(u + i0)$.

Define the channel transfer kernel $F$ and normalized thermal weight $W$ by
$$
F(r) = \int_0^\infty q\,\frac{4(\operatorname{Im} r)^2 e^{-2q}}{|1 - r^2 e^{-2q}|^2}\,dq \quad (r \in \mathbb{H}), \qquad F(x) = 0 \quad (x \in \mathbb{R}),
$$
$$
J(x) = \frac{x^3}{[2\sinh(x/2)]^2}, \qquad W(u) = \frac{J(\sqrt{u})}{\max_{x > 0} J(x)},
$$
where the unique peak $p > 0$ of $J$ solves $p = 3\tanh(p/2)$ ($p = 2.5756789099\ldots$, $p^2 = 6.6341218470\ldots$). For $r \in \mathcal{S}_s$, define the normalized near-field conductance functional
$$
I(r) := \frac{1}{\pi s}\int_0^\infty W(u)\, F(r(u))\,\frac{du}{u}, \qquad P(s) := \sup_{r \in \mathcal{S}_s} I(r).
$$

### Theorem (Main Result)
**For every $0 < s_1 < s_2 < 1$, we have $P(s_1) > P(s_2)$.**

More precisely, there exists an explicit strictly positive piecewise-continuous function $\varepsilon(s) > 0$ on $(0, 1)$ (scaling as $\varepsilon(s) \ge 0.004\,s^2$ on $(0, 0.045]$ and bounded below by an explicit positive constant $\varepsilon_k \ge 2.5 \times 10^{-6}$ on each of 57 contiguous subintervals covering $[0.040, 1)$) such that
$$
P(s_1) \ge P(s_2) + \int_{s_1}^{s_2} \frac{\varepsilon(\sigma)}{\sigma}\,d\sigma > P(s_2) \qquad \forall\ 0 < s_1 < s_2 < 1.
$$

### Structural Insight: Why Quantitative Competition Is Essential
Before presenting the proof, we highlight a crucial structural phenomenon that rules out any purely qualitative monotonicity proof: if the thermal window is removed ($W \equiv 1$), the unweighted optimum
$$
P_{\mathrm{flat}}(s) := \sup_{r \in \mathcal{S}_s} \frac{1}{\pi s}\int_0^\infty F(r(u))\,\frac{du}{u}
$$
is **strictly increasing** in $s \in (0, 1)$ (rising from $A = P(0+) \approx 0.835243$ at $s = 0^+$ to $\approx 0.844305$ near $s = 1$, growing like $+0.009\,s^2$ as the static response $r(0) = s$ moves closer to the surface-polariton resonance $r = 1$). Strict monotonicity of $P(s)$ therefore arises from a **quantitative competition**: the curvature penalty of the thermal weight $W(u)$ away from $u = p^2$ ($\approx -0.042\,s^2$) strictly defeats the resonance-proximity gain ($\approx +0.009\,s^2$) at **every** $s \in (0, 1)$.

### Architecture of the Proof
Our proof requires **no attainment, no compactness, no continuity assumption on $P(s)$, and no smoothness assumption on $\nu$**:

1. **Exact Contraction Semigroup & Bootstrap Lemma (Section 2):** For any pivot $u_0 = 1/\kappa > 0$ and any $r \in \mathcal{S}_s$, the one-parameter affine contraction $R_\alpha(z) := r\bigl(u_0 + e^\alpha(z - u_0)\bigr)$ ($\alpha \ge 0$) preserves admissibility, strictly decreases $s(\alpha) = R_\alpha(0)$ smoothly from $s$ to $0$, and obeys the exact identity
   $$
   \frac{d}{d\alpha} I(R_\alpha) = \frac{u_0}{s(\alpha)}\left[R_\alpha'(0)\,I(R_\alpha) - \frac{1}{\pi}\int_0^\infty \frac{\Phi_\kappa(u)}{u^2}\,F(R_\alpha(u))\,du\right], \qquad \Phi_\kappa(u) := W(u) - (1 - \kappa u)\,u W'(u).
   $$
   A connectedness **Bootstrap Lemma** shows that certifying a uniform lower bound of the form $\ge \varepsilon\,r'(0)$ for all $s \in [s_a, s_b]$ and all near-maximizers $r \in \mathcal{S}_s$ with $I(r) \ge I_{\mathrm{th}}$ automatically integrates along the flow $R_\alpha$ to yield $P(s_1) \ge P(s_2) + \varepsilon\log(s_2/s_1)$ for all $s_a \le s_1 < s_2 \le s_b$.

2. **Derivative Sum Rules & Coupled Lagrange Dual (Section 3):** Differentiating the Möbius sum rules $r_t = r/(1 - t r)$ at $z = 0$ yields the $u^{-2}$-weighted sum rule $\frac{1}{\pi}\int_0^\infty u^{-2} H(r(u))\,du \le D(s)\,r'(0)$ with $D(s) = \sum_j c_j \frac{1 + t_j^2 s^2}{(1 - t_j^2 s^2)^2}$ finite through $s = 1$, and sending $\ell \downarrow 0^+$ in the Poisson inequality for the least superharmonic majorant $U \ge F$ yields $\frac{1}{\pi}\int_0^\infty u^{-2} F(r(u))\,du \le U_Y(s)\,r'(0)$. Adding $\alpha_h \frac{s}{p^2}(I(r) - I(r)) = 0$ cancels the unconstrained derivative $r'(0)$ identically via a coupled Lagrange dual.

3. **Certificates `[A1]` and `[A2]` (Section 4):** Using the 13-node harmonic majorant $H(r) = Y D(r)$ from Zhang & Cui (`atoms.json`), we certify both:
   - `[A1]` $F(r) \le H(r)$ on $\mathbb{H}$ and $F(r) \le (1 - \delta_0) H(r)$ on $|r| \ge R_0 = 2.5$ with $\delta_0 = 0.0028$;
   - `[A2]` four shifted global majorants $F(r) \le (1 - \eta_i) H(r) + g_i$ on $\mathbb{H}$ at $(\eta_i, g_i) \in \{(0.01, 0.01820), (0.04, 0.07465), (0.10, 0.19740), (0.20, 0.43500)\}$, giving a rigorous convex piecewise-linear upper envelope $\bar g(\eta)$ for $\sup_{r \in \mathbb{H}}[F(r) - (1 - \eta)H(r)]$.

4. **Enlarged Harmonicity Domain, Gronwall Area Theorem, and Exact $L^{-3}$ Second-Moment Identity (Section 5):** Using the univalent polynomial $Q(w) = \sum_{j=0}^{15} p_j w^{2j+1}$ (`band.json`) and an explicit 32-harmonic odd polynomial minorant $\tilde h(w) = \sum_{m=0}^{31} b_{2m+1}\operatorname{Im}(w^{2m+1})$, we certify:
   - `[H1]` $\tilde h(e^{i\theta}) < F(Q(e^{i\theta}))$ on $(0, \pi/2]$ (pure 25-digit `mpmath.iv` Cauchy-strip proof), yielding an analytic quadrature-free lower bound $A \ge b_1/p_0 > 0.83523388$;
   - `[H2]` strict interior separation $\tilde h(w) > F(Q(w))$ on $0 < |w| \le \rho_0 = 0.90$, proving $Q(0.90\,\mathbb{D}_+) \subset \Omega_N$ and $\{|z| < 1.55\} \cap \mathbb{H} \subset \Omega_N$ for all $N \ge 3$.
   Applying **Gronwall's Area Theorem** and **Bieberbach's second-coefficient bound** to the univalent composition $g_N(w) = (\rho_0 p_0)\phi_N(Q(\rho_0 w))$ yields uniform bounds $\operatorname{supp}(\mu_N) \subset [-1.0844, 1.0844]$ and $m_2(\mu_N) \le 0.265812$. Combining these with the **exact $L^{-3}$ second-moment identity** $\frac{1}{\pi}\int t^2 F(f_N(t))\,dt = A_N m_2(\mu_N) + \frac{1}{6} U_{N,Y}''(0)$ and 4D axial Harnack–Poisson bounds on the enlarged ball $B^4(0, 1.55)$ yields explicit non-asymptotic bounds $P(s) \ge A - 0.044707\,s^2$ and $U_Y(s) \le A + 0.025908\,s^2$ on $(0, 0.045]$.

5. **Two Overlapping Regimes Covering All of $(0, 1)$ (Sections 6–7):**
   - **Regime I** proves $P(s_1) > P(s_2)$ on $(0, 0.045]$ uniformly across infinitely many geometric steps $[\lambda_0 s_b, s_b]$ ($\lambda_0 = 0.99$) with explicit positive margin $\ge 0.0040\,s_b^2$.
   - **Regime II** proves $P(s_1) > P(s_2)$ on $[0.040, 1.00)$ across 57 contiguous subintervals via strict convexity $g''(u) > 0$ of $g(u) = W(u)/u$ on $[0.25, 20.25]$, closed-form 64-bin Jensen lower bounds for $I(r_{s, \lambda_k})$ derived from $\tilde h$, strict monotonicity $q'(z) > 0$ of $q(z) = (1 + z^2)\sum p_j z^{2j}$, and the coupled Lagrange dual.
   - Because $(0, 0.045] \cap [0.040, 1.00) = [0.040, 0.045]$ has nonempty overlap, strict decrease holds for **every** $0 < s_1 < s_2 < 1$.

All numerical and interval-arithmetic certificates are verified in ~30 seconds on 1 CPU core by the self-contained script `verify_all.py` (using only standard Python, `numpy`, and `mpmath.iv`).

---

## 2. Preliminaries, Contraction Semigroup, and Bootstrap Lemma

### 2.1. Dilogarithm Representation and Elementary Bounds for $F$
Write $r = X + iY$ with $Y > 0$. By symmetry $F(-X + iY) = F(X + iY)$ we restrict to $X \ge 0$. Set $B(X, Y) := F(X + iY)/Y$ for $Y > 0$. As established in Pascale & Papadakis [2] and Zhang & Cui [4, Section 2],
$$
B(X, Y) = \frac{\operatorname{Im} h(r)}{X} \quad (X > 0), \qquad h(r) := \frac{1}{2}\operatorname{Li}_2(r^2), \qquad h'(r) = -\frac{\log(1 - r^2)}{r},
$$
with continuous extensions $B(0, Y) = \frac{\log(1 + Y^2)}{Y}$ ($Y > 0$), $B(X, 0) = \frac{\pi \max(\log X, 0)}{X}$ ($X > 0$), and $B(0, 0) = 0$. Consequently $F = Y B$ is continuous on $\overline{\mathbb{H}}$ and satisfies the global bounds [4, Section 2]
$$
0 \le B(r) \le \frac{\pi \log(1 + |r|^2)}{2 |r|} \le \frac{\pi}{2}, \qquad 0 \le F(r) \le \log(1 + |r|^2) \qquad (\forall\ r \in \overline{\mathbb{H}}).
$$
Notice that $R \mapsto \frac{\log(1 + R^2)}{R}$ is strictly increasing on $(0, 1]$, since $\frac{d}{dR}\frac{\log(1+R^2)}{R} = \frac{2R^2/(1+R^2) - \log(1+R^2)}{R^2} > 0$ (as $\frac{d}{dx}[\frac{2x}{1+x} - \log(1+x)] = \frac{1-x}{(1+x)^2} \ge 0$ for $x \in [0, 1]$), and strictly decreasing for $R \ge 2$ (where $2R^2/(1+R^2) < 2 < \log 5 \le \log(1+R^2)$).

### 2.2. The Contraction Semigroup $R_\alpha$

**Lemma 2.1 (Admissibility and Exact Derivative of the Contraction Semigroup).**
*Fix any pivot $u_0 > 0$ and set $\kappa := 1/u_0$. Given any $s \in (0, 1)$ and any $r(z) = \int \frac{d\nu(t)}{t - z} \in \mathcal{S}_s$ with $\operatorname{supp}(\nu) \subset [a, b] \subset (0, \infty)$, define for every $\alpha \ge 0$:*
$$
R_\alpha(z) := r\bigl(u_0 + e^\alpha(z - u_0)\bigr) = r\bigl(e^\alpha z - (e^\alpha - 1)u_0\bigr).
$$
*Then:*
1. *(Admissibility and semigroup property)* For every $\alpha \ge 0$, $R_\alpha \in \mathcal{S}_{s(\alpha)}$ with representing positive Borel measure $\nu_\alpha := e^{-\alpha} (T_\alpha)_\# \nu$ supported in $[a_\alpha, b_\alpha] := T_\alpha([a, b]) \subset [\min(a, u_0), \max(b, u_0)] \subset (0, \infty)$, where $T_\alpha(t) := u_0 + e^{-\alpha}(t - u_0)$. Moreover, $(R_\alpha)_\beta = R_{\alpha + \beta}$ for all $\alpha, \beta \ge 0$.
2. *(Strict monotonicity of static reflection)* The map $\alpha \mapsto s(\alpha) := R_\alpha(0) = r\bigl(-(e^\alpha - 1)u_0\bigr)$ is a $C^\infty$ strictly decreasing bijection from $[0, \infty)$ onto $(0, s]$ satisfying
   $$
   s'(\alpha) = -u_0\,R_\alpha'(0) < 0 \qquad (\forall\ \alpha \ge 0).
   $$
3. *(Exact $C^1$ derivative of $I(R_\alpha)$)* The function $\alpha \mapsto I(R_\alpha)$ belongs to $C^1([0, \infty))$ and satisfies, for every $\alpha \ge 0$,
   $$
   \frac{d}{d\alpha} I(R_\alpha) = \frac{u_0}{s(\alpha)}\left[R_\alpha'(0)\,I(R_\alpha) - \frac{1}{\pi}\int_0^\infty \frac{\Phi_\kappa(u)}{u^2}\,F(R_\alpha(u))\,du\right],
   $$
   where
   $$
   \Phi_\kappa(u) := W(u) - (1 - \kappa u)\,u W'(u).
   $$

*Proof.*
(1) For any $z \in \mathbb{C} \setminus [a_\alpha, b_\alpha]$, substituting $t' = T_\alpha(t) = u_0 + e^{-\alpha}(t - u_0)$ gives
$$
\int \frac{d\nu_\alpha(t')}{t' - z} = \int_a^b \frac{e^{-\alpha}\,d\nu(t)}{u_0 + e^{-\alpha}(t - u_0) - z} = \int_a^b \frac{d\nu(t)}{t - \bigl(u_0 + e^\alpha(z - u_0)\bigr)} = R_\alpha(z).
$$
Since $t' = e^{-\alpha} t + (1 - e^{-\alpha}) u_0$ is a convex combination of $t \in [a, b]$ and $u_0 > 0$, we have $\operatorname{supp}(\nu_\alpha) \subset [\min(a, u_0), \max(b, u_0)] \subset (0, \infty)$ and $\nu_\alpha$ is a finite positive Borel measure. The semigroup identity $(R_\alpha)_\beta(z) = r\bigl(u_0 + e^\alpha(u_0 + e^\beta(z - u_0) - u_0)\bigr) = R_{\alpha + \beta}(z)$ is immediate.

(2) Since $t \ge a > 0$ on $\operatorname{supp}(\nu)$, differentiating $s(\alpha) = \int_a^b \frac{d\nu(t)}{t + (e^\alpha - 1)u_0}$ under the integral sign gives
$$
s'(\alpha) = -\int_a^b \frac{e^\alpha u_0\,d\nu(t)}{\bigl(t + (e^\alpha - 1)u_0\bigr)^2} = -u_0 \int \frac{d\nu_\alpha(t')}{(t')^2} = -u_0\,R_\alpha'(0) < 0,
$$
and $0 < s(\alpha) \le \nu([a, b]) / (a + (e^\alpha - 1)u_0) \to 0$ as $\alpha \to \infty$.

(3) Since $r$ is real-valued outside $[a, b]$ and $F = 0$ on $\mathbb{R}$, we have $F(r(v)) = 0$ for $v \notin [a, b]$. Moreover, $0 \le F(r(v)) \le \frac{\pi}{2}\operatorname{Im} r(v)$ a.e. and $\frac{1}{\pi}\int_a^b \operatorname{Im} r(v)\,dv \le \nu([a, b]) < \infty$ (the absolutely continuous part of $\nu$ has total mass at most $\nu([a, b])$), so $F(r(\cdot)) \in L^1([a, b])$. For almost every $u \in (0, \infty)$, $R_\alpha(u + i0) = r(u_0 + e^\alpha(u - u_0) + i0)$. Substituting $u = u_\alpha(v) := u_0 + e^{-\alpha}(v - u_0)$ ($du = e^{-\alpha}\,dv$, $e^{-\alpha}/u_\alpha(v) = 1/(v + (e^\alpha - 1)u_0)$) yields
$$
I(R_\alpha) = \frac{1}{\pi s(\alpha)}\int_a^b \frac{W(u_\alpha(v))}{v + (e^\alpha - 1)u_0}\,F(r(v))\,dv.
$$
On any compact interval $\alpha \in [0, \alpha_1]$ and $v \in [a, b]$, we have $u_\alpha(v) \in [\min(a, u_0), \max(b, u_0)] \subset (0, \infty)$ and $v + (e^\alpha - 1)u_0 \ge a > 0$, so the smooth kernel $K(\alpha, v) := W(u_\alpha(v)) / (v + (e^\alpha - 1)u_0)$ has continuous and uniformly bounded $\alpha$-derivative on $[0, \alpha_1] \times [a, b]$. Since $F(r(\cdot)) \in L^1([a, b])$, the Dominated Convergence Theorem justifies differentiating under the integral sign and establishes $I(R_\alpha) \in C^1([0, \infty))$. At $\alpha = 0$,
$$
\left.\frac{\partial K}{\partial \alpha}\right|_{\alpha=0} = \frac{-(v - u_0)W'(v)}{v} - \frac{u_0 W(v)}{v^2} = -\frac{u_0}{v^2}\bigl[W(v) - (1 - \kappa v)\,v W'(v)\bigr] = -\frac{u_0 \Phi_\kappa(v)}{v^2},
$$
while $\frac{d}{d\alpha}(s(\alpha)^{-1})|_{\alpha=0} = -s'(0)/s^2 = u_0 r'(0)/s^2$. Therefore
$$
\left.\frac{d}{d\alpha} I(R_\alpha)\right|_{\alpha=0} = \frac{u_0}{s}\left[r'(0)\,I(r) - \frac{1}{\pi}\int_0^\infty \frac{\Phi_\kappa(v)}{v^2}\,F(r(v))\,dv\right].
$$
Applying this identity to $R_\alpha$ and using the semigroup law $(R_\alpha)_h = R_{\alpha + h}$ proves the formula for all $\alpha \ge 0$. $\square$

### 2.3. The Bootstrap Lemma

**Lemma 2.2 (Connectedness Bootstrap).**
*Fix an interval $[s_a, s_b] \subset (0, 1)$, and suppose there exist $\kappa > 0$, $\varepsilon > 0$, and a threshold $I_{\mathrm{th}} \in \mathbb{R}$ such that:*
1. *$I_{\mathrm{th}} < P(s)$ strictly for every $s \in (s_a, s_b]$; and*
2. *for every $s \in [s_a, s_b]$ and every $r \in \mathcal{S}_s$ satisfying $I(r) \ge I_{\mathrm{th}}$,*
   $$
   r'(0)\,I(r) - \frac{1}{\pi}\int_0^\infty \frac{\Phi_\kappa(u)}{u^2}\,F(r(u))\,du \ge \varepsilon\,r'(0).
   $$
*Then for every pair $s_a \le s_1 < s_2 \le s_b$,*
$$
P(s_1) \ge P(s_2) + \varepsilon \log\!\left(\frac{s_2}{s_1}\right) > P(s_2).
$$

*Proof.*
Fix $s_a \le s_1 < s_2 \le s_b$. Since $I_{\mathrm{th}} < P(s_2)$, choose any $r_2 \in \mathcal{S}_{s_2}$ with $I(r_2) \ge I_{\mathrm{th}}$. Let $R_\alpha$ be the contraction semigroup of Lemma 2.1 with $u_0 = 1/\kappa$ starting at $R_0 = r_2$, and let $\alpha_1 > 0$ be the unique solution of $s(\alpha_1) = s_1$.

We first claim that $I(R_\alpha) \ge I(r_2)$ for all $\alpha \in [0, \alpha_1]$. Suppose for contradiction that the set $E := \{\alpha \in [0, \alpha_1] : I(R_\alpha) < I(r_2)\}$ is nonempty, and let $\alpha_* := \inf E \in [0, \alpha_1)$. By continuity of $\alpha \mapsto I(R_\alpha)$ on $[0, \alpha_1]$ and $I(R_0) = I(r_2)$, we have $I(R_{\alpha_*}) = I(r_2) \ge I_{\mathrm{th}}$. Since $s(\alpha_*) \in (s_1, s_2] \subset [s_a, s_b]$, hypothesis (2) applied to $R_{\alpha_*}$ together with Lemma 2.1(3) gives
$$
\left.\frac{d}{d\alpha} I(R_\alpha)\right|_{\alpha = \alpha_*} \ge \varepsilon\,\frac{u_0 R_{\alpha_*}'(0)}{s(\alpha_*)} > 0.
$$
Thus there exists $\delta > 0$ such that $I(R_\alpha) > I(R_{\alpha_*}) = I(r_2)$ for all $\alpha \in (\alpha_*, \alpha_* + \delta)$, contradicting $\alpha_* = \inf E$. Hence $E = \emptyset$ and $I(R_\alpha) \ge I(r_2) \ge I_{\mathrm{th}}$ for every $\alpha \in [0, \alpha_1]$.

Consequently, hypothesis (2) applies at every $\alpha \in [0, \alpha_1]$, and by Lemma 2.1(2)–(3),
$$
\frac{d}{d\alpha} I(R_\alpha) \ge \varepsilon\,\frac{u_0 R_\alpha'(0)}{s(\alpha)} = -\varepsilon\,\frac{s'(\alpha)}{s(\alpha)} = \varepsilon\,\frac{d}{d\alpha}\bigl(-\log s(\alpha)\bigr) \qquad (\forall\ \alpha \in [0, \alpha_1]).
$$
Integrating from $\alpha = 0$ to $\alpha = \alpha_1$ yields
$$
P(s_1) \ge I(R_{\alpha_1}) \ge I(r_2) + \varepsilon \log\!\left(\frac{s_2}{s_1}\right).
$$
Taking the supremum over all $r_2 \in \mathcal{S}_{s_2}$ with $I(r_2) \ge I_{\mathrm{th}}$ gives $P(s_1) \ge P(s_2) + \varepsilon\log(s_2/s_1) > P(s_2)$. $\square$

---

## 3. $u^{-2}$-Weighted Sum Rules and the Coupled Lagrange Dual

### 3.1. Derivative Sum Rules for $H$ and $U$

Let $(t_j, c_j)_{j=0}^{12}$ denote the 13 nonnegative rational nodes and positive weights from Zhang & Cui [4, `atoms.json`] (embedded verbatim in `verify_all.py`, with $0 = t_0 < t_1 < \dots < t_{12} = 0.60$). Define the positive harmonic function $H(r) := Y D(r)$ on $\mathbb{H}$, where
$$
D(r) := \sum_{j=0}^{12} \frac{c_j}{2}\left(\frac{1}{|1 - t_j r|^2} + \frac{1}{|1 + t_j r|^2}\right), \qquad a := D(0) = \sum_{j=0}^{12} c_j = 0.835246652725 < 0.835246653.
$$
For real $s \in [0, 1]$, denote $D(s) := D(s + i0) = \sum_{j=0}^{12} c_j \frac{1 + t_j^2 s^2}{(1 - t_j^2 s^2)^2}$. Note that because $\max_j t_j = 0.60 < 1$, $D(s)$ is smooth, strictly increasing, and **finite on all of $[0, 1]$** ($D(1) < 0.8645$).

Let $U(z) := \lim_{N \to \infty} U_N(z)$ be the least superharmonic majorant of $F$ on $\mathbb{H}$ constructed as the monotone limit of the least continuous superharmonic majorants $U_N$ on $G_N = \{z \in \mathbb{H} : |z| < N\}$ with boundary data $F$ [4, Sections 6 and 8]. By [4, Section 8], $U$ is harmonic on a neighborhood of $0$ (extended oddly across $\mathbb{R}$) and $U_Y(0) = A := \sup_{\mu} \frac{1}{\pi}\int_{\mathbb{R}} F(f_\mu(t))\,dt = P(0+)$. In Section 5 we will enlarge the known harmonicity radius of $U$ from $0.3$ to $R_1 = 1.55 > 1$, so $U_Y(s) := \partial_Y U(s, 0)$ is real-analytic on $(-1.55, 1.55)$.

**Lemma 3.1 ($u^{-2}$-Weighted Sum Rules).**
*For every $s \in (0, 1)$ and every $r \in \mathcal{S}_s$:*
1. *(Harmonic majorant sum rule)*
   $$
   \frac{1}{\pi}\int_0^\infty \frac{H(r(u))}{u^2}\,du \le D(s)\,r'(0).
   $$
2. *(Superharmonic obstacle sum rule)* Whenever $U$ is harmonic on $\{|z| < R_1\} \cap \mathbb{H}$ with $R_1 > s$,
   $$
   \frac{1}{\pi}\int_0^\infty \frac{F(r(u))}{u^2}\,du \le U_Y(s)\,r'(0).
   $$

*Proof.*
(1) Fix $t \in (-1, 1)$ and consider $r_t(z) := r(z)/(1 - t r(z))$. Since $r$ maps $\mathbb{H} \to \mathbb{H}$, is real-analytic and strictly increasing on $(-\infty, a)$ with $r(-\infty) = 0$ and $r(0) = s \in (0, 1)$, we have $1 - t r(x) \ge 1 - |t| s > 0$ for all $x \le 0$. Thus $r_t$ maps $\mathbb{H} \to \mathbb{H}$, is real-analytic on $(-\infty, 0]$ and near $\infty$ with $r_t(z) = -\nu(\mathbb{R})/z + O(z^{-2})$, and therefore admits a Stieltjes representation $r_t(z) = \int \frac{d\nu_t(\xi)}{\xi - z}$ for a finite positive Borel measure $\nu_t$ with compact support in $(0, \infty)$ (any pole of $r_t$ on $(0, a)$ simply contributes a positive point mass to $\nu_t$ in $(0, a)$). By Fatou's theorem and Lebesgue decomposition, $d\nu_t(\xi) = \frac{1}{\pi}\operatorname{Im} r_t(\xi + i0)\,d\xi + d\nu_t^{\mathrm{sing}}(\xi)$ with $\nu_t^{\mathrm{sing}} \ge 0$, so
$$
\frac{1}{\pi}\int_0^\infty \frac{\operatorname{Im} r(u)}{|1 - t r(u)|^2}\,\frac{du}{u^2} = \frac{1}{\pi}\int_0^\infty \frac{\operatorname{Im} r_t(u)}{u^2}\,du \le \int_0^\infty \frac{d\nu_t(\xi)}{\xi^2} = r_t'(0) = \frac{r'(0)}{(1 - t s)^2}.
$$
Averaging $t = +t_j$ and $t = -t_j$ gives $\frac{1}{2}[(1 - t_j s)^{-2} + (1 + t_j s)^{-2}] = \frac{1 + t_j^2 s^2}{(1 - t_j^2 s^2)^2}$; multiplying by $c_j > 0$ and summing over $j = 0, \dots, 12$ yields (1).

(2) By the Poisson comparison in [4, Sections 8 and 10], since $U \circ r$ is positive superharmonic on $\mathbb{H}$ with lower vertical boundary limits $\ge F(r(u))$ a.e. and $U$ is harmonic on $\{|z| < R_1\}$ ($R_1 > s$), for every $\ell > 0$ one has
$$
\frac{1}{\pi}\int_0^\infty \frac{F(r(u))}{(u + \ell)^2}\,du \le U_Y(r(-\ell))\,r'(-\ell).
$$
As $\ell \downarrow 0^+$, the left-hand side converges to $\frac{1}{\pi}\int_0^\infty u^{-2} F(r(u))\,du$ by the Monotone Convergence Theorem, while $r(-\ell) \to s$, $r'(-\ell) \to r'(0)$, and $U_Y(r(-\ell)) \to U_Y(s)$ by real-analyticity of $r$ at $0$ and harmonicity of $U$ near $s$. $\square$

### 3.2. Coupled Lagrange Dual Formulation

In the Bootstrap hypothesis (Lemma 2.2(2)), the quantity $r'(0)$ is **unconstrained** across $r \in \mathcal{S}_s$ (it can be arbitrarily large or small even for near-maximizers). To eliminate $r'(0)$ identically, introduce the rescaled frequency $\hat u := u / p^2 = e^v$ ($v = \log(u/p^2)$) and dimensionless parameters $\hat\kappa := \kappa p^2$, $\alpha_h > 0$, and $\beta > 0$. Define the combined frequency weight
$$
\Psi_h(\hat u) := \frac{\Phi_\kappa(p^2 \hat u)}{\hat u^2} + \alpha_h\,\frac{W(p^2 \hat u)}{\hat u},
$$
so that $\hat u^2 \Psi_h(\hat u) = \Phi_\kappa(p^2 e^v) + \alpha_h e^v W(p^2 e^v)$.

**Lemma 3.2 (Coupled Lagrange Dual Identities).**
*Let $s \in (0, 1)$, $r \in \mathcal{S}_s$, $\kappa = \hat\kappa / p^2 > 0$, and $\alpha_h > 0$.*
1. *(Regime II — $H$-only dual)* For any $\beta > 0$, define the pointwise excess
   $$
   E_h(\hat u) := \sup_{r \in \mathbb{H}}\left[\Psi_h(\hat u)\,F(r) - \frac{\beta}{\hat u^2}\,H(r)\right] \ge 0, \qquad \mathcal{E}_h := \frac{1}{\pi}\int_0^\infty E_h(\hat u)\,d\hat u.
   $$
   Then
   $$
   r'(0)\,I(r) - \frac{1}{\pi}\int_0^\infty \frac{\Phi_\kappa(u)}{u^2}\,F(r(u))\,du \ge \bigl(I(r) - \beta D(s)\bigr)\,r'(0) + \frac{s}{p^2}\left(\alpha_h I(r) - \frac{\mathcal{E}_h}{s}\right).
   $$
2. *(Regime I — mixed $U$ and $H$ dual)* Suppose $U$ is harmonic on $\{|z| < R_1\} \cap \mathbb{H}$ ($R_1 > s$), $F \le H$ on $\mathbb{H}$, and $F \le (1 - \delta_0) H$ on $|r| \ge R_0$ for some $\delta_0 \in (0, 1)$ and $R_0 > 0$. Let $M_0 := \log(1 + R_0^2)$. For any $\beta > 0$ and $\lambda_H \in (0, \beta)$ satisfying
   $$
   \lambda_H \ge \frac{1 - \delta_0}{\delta_0}\sup_{\hat u > 0}\bigl(\hat u^2 \Psi_h(\hat u) - \beta\bigr)_+,
   $$
   define
   $$
   \mathcal{E}_0 := \frac{M_0}{\pi}\int_0^\infty \frac{\bigl(\hat u^2 \Psi_h(\hat u) - \beta\bigr)_+}{\hat u^2}\,d\hat u = \frac{M_0}{\pi}\int_{-\infty}^\infty e^{-v}\bigl(\hat u^2 \Psi_h(e^v) - \beta\bigr)_+\,dv.
   $$
   Then
   $$
   r'(0)\,I(r) - \frac{1}{\pi}\int_0^\infty \frac{\Phi_\kappa(u)}{u^2}\,F(r(u))\,du \ge \bigl[I(r) - (\beta - \lambda_H) U_Y(s) - \lambda_H D(s)\bigr]\,r'(0) + \frac{s}{p^2}\left(\alpha_h I(r) - \frac{\mathcal{E}_0}{s}\right).
   $$

*Proof.*
By definition of $I(r)$ and $\hat u = u/p^2$,
$$
\frac{s}{p^2}\,\alpha_h I(r) = \frac{1}{\pi}\int_0^\infty \alpha_h\,\frac{W(p^2 \hat u)}{\hat u}\,F(r(p^2 \hat u))\,\frac{d\hat u}{p^2},
$$
and changing variables $u = p^2 \hat u$ gives $\frac{1}{\pi}\int_0^\infty \frac{\Phi_\kappa(u)}{u^2} F(r(u))\,du = \frac{1}{\pi p^2}\int_0^\infty \frac{\Phi_\kappa(p^2 \hat u)}{\hat u^2} F(r(p^2 \hat u))\,d\hat u$. Therefore
$$
r'(0)\,I(r) - \frac{1}{\pi}\int_0^\infty \frac{\Phi_\kappa(u)}{u^2}\,F(r(u))\,du = r'(0)\,I(r) + \frac{s}{p^2}\,\alpha_h I(r) - \frac{1}{\pi p^2}\int_0^\infty \Psi_h(\hat u)\,F(r(p^2\hat u))\,d\hat u.
$$
For (1), using $\Psi_h(\hat u) F(r) \le \frac{\beta}{\hat u^2} H(r) + E_h(\hat u)$ pointwise, integrating in $\frac{d\hat u}{\pi p^2}$, and applying Lemma 3.1(1) ($\frac{1}{\pi p^2}\int_0^\infty \hat u^{-2} H(r(p^2 \hat u))\,d\hat u = \frac{1}{\pi}\int_0^\infty u^{-2} H(r(u))\,du \le D(s)\,r'(0)$) immediately yields (1).

For (2), we verify the pointwise bound
$$
\Psi_h(\hat u)\,F(r) \le \frac{\beta - \lambda_H}{\hat u^2}\,F(r) + \frac{\lambda_H}{\hat u^2}\,H(r) + M_0\,\frac{\bigl(\hat u^2 \Psi_h(\hat u) - \beta\bigr)_+}{\hat u^2} \qquad (\forall\ r \in \mathbb{H},\ \hat u > 0).
$$
- If $|r| \ge R_0$, then $H(r) \ge \frac{1}{1 - \delta_0} F(r)$ and $\beta - \lambda_H > 0$, so
  $$
  \frac{\beta - \lambda_H}{\hat u^2} F(r) + \frac{\lambda_H}{\hat u^2} H(r) \ge \frac{\beta + \frac{\delta_0}{1 - \delta_0}\lambda_H}{\hat u^2}\,F(r) \ge \Psi_h(\hat u)\,F(r)
  $$
  by our choice of $\lambda_H$, and the third term is $\ge 0$.
- If $|r| \le R_0$, then $H(r) \ge F(r)$ and $0 \le F(r) \le \log(1 + R_0^2) = M_0$, so
  $$
  \Psi_h(\hat u) F(r) - \frac{\beta - \lambda_H}{\hat u^2} F(r) - \frac{\lambda_H}{\hat u^2} H(r) \le \frac{\hat u^2 \Psi_h(\hat u) - \beta}{\hat u^2}\,F(r) \le M_0\,\frac{\bigl(\hat u^2 \Psi_h(\hat u) - \beta\bigr)_+}{\hat u^2}.
  $$
Integrating the pointwise inequality over $\frac{d\hat u}{\pi p^2}$ and applying Lemma 3.1(1) and (2) (noting $\beta - \lambda_H > 0$ and $\lambda_H > 0$) yields (2). $\square$

---

## 4. Pointwise Plane Certificates `[A1]` and `[A2]`

For any $\eta \in [0, 1)$, define the optimal shifted-majorant excess function
$$
g(\eta) := \sup_{r \in \mathbb{H}} \bigl[F(r) - (1 - \eta) H(r)\bigr].
$$
Because $g(\eta)$ is a pointwise supremum of affine functions of $\eta$, **$g$ is convex on $[0, 1)$**.

**Proposition 4.1 (Certificates `[A1]` and `[A2]`).**
1. *(`[A1]`)* For every $r \in \mathbb{H}$, $F(r) \le H(r)$ (i.e., $g(0) = 0$). Moreover, for every $r \in \mathbb{H}$ with $|r| \ge R_0 := 2.5$,
   $$
   F(r) \le (1 - \delta_0)\,H(r), \qquad \delta_0 := 0.0028.
   $$
2. *(`[A2]`)* For each of the four pairs $(\eta_i, g_i) \in \{(0.01, 0.01820),\; (0.04, 0.07465),\; (0.10, 0.19740),\; (0.20, 0.43500)\}$ and every $r \in \mathbb{H}$,
   $$
   F(r) \le (1 - \eta_i)\,H(r) + g_i.
   $$
   Consequently, by convexity of $g$, $g(\eta) \le \bar g(\eta)$ for all $\eta \in [0, 0.20]$, where $\bar g$ is the piecewise-linear interpolant through the five points $(0, 0)$ and $(\eta_i, g_i)_{i=1}^4$. In particular, for any $\hat u > 0$ with $\hat u^2 \Psi_h(\hat u) > \beta$ and $\eta(\hat u) := 1 - \frac{\beta}{\hat u^2 \Psi_h(\hat u)} \in (0, 0.20]$,
   $$
   E_h(\hat u) = \Psi_h(\hat u)\,\sup_{r \in \mathbb{H}}\bigl[F(r) - (1 - \eta(\hat u)) H(r)\bigr] \le \Psi_h(\hat u)\,\bar g\bigl(\eta(\hat u)\bigr).
   $$

*Verification (Module `[1/5]` of `verify_all.py`).*
By symmetry $X \ge 0, Y \ge 0$. Outside $[0, 32]^2$, $B(r) \le \frac{\pi \log(1025)}{64} \le 0.340296 < 0.80\,c_0 \le 0.379222 \le (1 - \eta_i) D(r)$ for all $\eta_i \le 0.20$. On the branch square $[15/16, 17/16] \times [0, 1/16]$, the analytic integral bound of [4, Section 12] gives $B \le \frac{16}{15}(\frac{\pi}{16} + \frac{1 + \log 16 + \pi}{15}) \le 0.701115 < 0.826105 \le D$ (and for shifted planes `[A2]`, whenever $(1 - \eta_i) Y D \le g_i$ on a cell, `[A1]` immediately implies $F \le H \le (1 - \eta_i) H + g_i$!). On the remaining dyadic partition of $[0, 32]^2$, bilinear interpolation of $l D + g_i/v - B$ (for $X \le 1/2$) or $X(l D + g_i/v) - \operatorname{Im} h$ (for $X \ge 1/2$) is certified using the exact analytic pure second-derivative remainders $M h^2 / 4$ of [4, Sections 12–13], using 25-digit `mpmath.iv` interval arithmetic on all tight cells (`margin <= 1e-7`), all outer-$R$ cells, all `[A1]`-domination cells, and all near-pole cells. Module `[1/5]` completes all five plane covers (`43,255` cells for `[A1]` and `3,421`–`5,140` cells for each `[A2]` plane) in 2.5 seconds. $\square$

---

## 5. Enlarged Harmonicity Domain, Gronwall Area Theorem, and Exact Second-Moment Identity

Let $Q(w) := \sum_{j=0}^{15} p_j w^{2j+1}$ be the odd polynomial of degree 31 with exact rational coefficients from Zhang & Cui [4, `band.json`], and define the explicit 32-term odd harmonic polynomial minorant
$$
\tilde h(w) := \sum_{m=0}^{31} b_{2m+1}\,\operatorname{Im}\bigl(w^{2m+1}\bigr),
$$
with exact rational coefficients $b_{2m+1} = 10^{-9}\cdot\texttt{H\_POLY\_B\_INTS}[m]$ embedded in `verify_all.py`.

### 5.1. Univalence of $Q$ and Certificates `[H1]`–`[H2]`

**Proposition 5.1 (Boundary Minorant `[H1]`, Interior Separation `[H2]`, and Ball Inclusion).**
1. *(Univalence and domain inclusion)* On the closed unit disk $\overline{\mathbb{D}}$,
   $$
   \operatorname{Re} Q'(w) \ge p_0 - \sum_{j=1}^{15}(2j+1)|p_j| \ge 0.269766 > 0, \qquad |Q(w)| \le \sum_{j=0}^{15}|p_j| \le 2.437923 < 3.
   $$
   By the Noshiro–Warschawski theorem, $Q$ is univalent on $\overline{\mathbb{D}}$, maps $\mathbb{D}_+ := \{w \in \mathbb{D} : \operatorname{Im} w > 0\}$ conformally onto $Q(\mathbb{D}_+) \subset G_N$ for every integer $N \ge 3$, and satisfies $X(w) \ge 0.269766\,|w|\cos\theta$ and $Y(w) \ge 0.269766\,|w|\sin\theta$ on $\{w = r e^{i\theta} : r \in [0, 1],\; \theta \in [0, \pi/2]\}$.
2. *(`[H1]` — Boundary minorant)* For every $\theta \in (0, \pi)$,
   $$
   \tilde h(e^{i\theta}) < F\bigl(Q(e^{i\theta})\bigr).
   $$
3. *(`[H2]` — Strict interior separation)* For every $w \in \mathbb{D}_+$ with $0 < |w| \le \rho_0 := 0.90$,
   $$
   \tilde h(w) > F\bigl(Q(w)\bigr).
   $$
4. *(Ball inclusion)* $\min_{|w| = 0.90} |Q(w)| \ge 1.594356 > R_1 := 1.55$, so $D_{R_1} := \{|z| < 1.55\} \subset Q(0.90\,\mathbb{D})$.

*Proof and Verification (Module `[2/5]` of `verify_all.py`).*
(1) Immediate from the triangle inequality on $Q'(w) = p_0 + \sum_{j=1}^{15}(2j+1) p_j w^{2j}$, $|\sin(k\theta)/\sin\theta| \le k$, and $|\cos((2j+1)\theta)/\cos\theta| = |\sin((2j+1)(\pi/2-\theta))/\sin(\pi/2-\theta)| \le 2j+1$.

(2) By even symmetry in $\operatorname{Re} w$, it suffices to prove $G(\theta) := \bigl(F(Q(e^{i\theta})) - \tilde h(e^{i\theta})\bigr)/\sin\theta > 0$ for all $\theta \in [0, \pi/2]$. Set $r(\zeta) := Q(e^{i\zeta})$, $\tilde r(\zeta) := Q(e^{-i\zeta})$, $X(\zeta) = \frac{1}{2}(r(\zeta) + \tilde r(\zeta))$, and $Y(\zeta) = \frac{1}{2i}(r(\zeta) - \tilde r(\zeta))$. On the closed complex rectangle $\mathcal{R} := [-\delta, \pi/2 + \delta] \times [-\delta, \delta]$ ($\delta = 0.05$), Module `[2/5]` certifies in pure 25-digit `mpmath.iv` that $|r(\zeta)|, |\tilde r(\zeta)| > 1.3$, $r(\zeta)$ and $\tilde r(\zeta)$ remain bounded away from $(-\infty, 0]$ (so $\log r$, $\log \tilde r$, $\operatorname{Li}_2(r^{-2})$, $\operatorname{Li}_2(\tilde r^{-2})$ are holomorphic on $\mathcal{R}$), and $X(\zeta)$ has $\zeta = \pi/2$ as its unique zero in $\mathcal{R}$ (since $\operatorname{Re} X > 0.05$ for $\operatorname{Re}\zeta \le \pi/2 - 0.14$ and $\operatorname{Re}(-X'(\zeta)) > 0.5$ on the remaining convex subrectangle, giving injectivity there by Noshiro–Warschawski). Using the analytic continuation
$$
F_{\mathrm{an}}(\zeta) := \frac{Y(\zeta)}{X(\zeta)}\left[\frac{\operatorname{Li}_2(\tilde r(\zeta)^{-2}) - \operatorname{Li}_2(r(\zeta)^{-2})}{4i} + \frac{1}{2}\bigl(\pi + i(\log r(\zeta) - \log \tilde r(\zeta))\bigr)\bigl(\log r(\zeta) + \log \tilde r(\zeta)\bigr)\right],
$$
which equals $F(Q(e^{i\theta}))$ for real $\theta \in (0, \pi/2)$ and has removable singularities at $\zeta = \pi/2$ (where $\tilde r = -r$ makes the bracket vanish) and $\zeta = 0$ (where $Y(0) = 0$ and $\tilde h(1) = 0$), the quotient $G(\zeta) = (F_{\mathrm{an}}(\zeta) - \tilde h(e^{i\zeta}))/\sin\zeta$ is holomorphic on $\mathcal{R}$. By the Maximum Modulus Principle and Cauchy's second-derivative estimate on disks $|\zeta - \theta| \le \delta$,
$$
\sup_{\theta \in [0, \pi/2]} |G''(\theta)| \le \frac{2}{\delta^2}\sup_{\zeta \in \partial\mathcal{R}} |G(\zeta)| \le M_{G''}.
$$
Module `[2/5]` certifies $M_{G''} \le 19.88$ in pure 25-digit `mpmath.iv` over 670 boundary segments of $\partial\mathcal{R}$, and then verifies $G(\theta_k) > \frac{h_k^2}{8} M_{G''}$ across 652 real subintervals covering $[0, \pi/2]$ (with $\min G(\theta_k) \ge 3.951 \times 10^{-6}$), proving $G(\theta) > 0$ everywhere on $[0, \pi/2]$ by the linear interpolation remainder theorem.

(3) By symmetry, consider $w = r e^{i\theta}$ with $r \in (0, 0.90]$ and $\theta \in [0, \pi/2]$, and write $\Delta_1(r, \theta) := (\tilde h(w) - F(Q(w)))/(r\sin\theta) = h_1(r, \theta) - B(Q(w)) Y_1(r, \theta)$ with $Y_1 = Y/(r\sin\theta) \ge 0.269766 > 0$.
- For $r \in (0, 0.20]$, $|Q(w)| \le Q_{\mathrm{sm}} := \sum |p_j| (0.20)^{2j+1} < 1$, so monotonicity of $\frac{\log(1+R^2)}{R}$ on $(0, 1]$ gives $B(Q(w)) \le \frac{\pi\log(1 + Q_{\mathrm{sm}}^2)}{2 Q_{\mathrm{sm}}}$, and `mpmath.iv` certifies $h_1 \ge 1.6956 > 1.2423 \ge B Y_1$.
- For $(r, \theta) \in [0.20, 0.90] \times [0, \pi/2]$, Module `[2/5]` covers the rectangle with 194,464 adaptive boxes (max depth 17), certifying $\Delta_1(r, \theta) > 10^{-5}$ on every box using either the analytic branch-square cap $B \le 0.701115$ (when $[X_{\mathrm{lo}}, X_{\mathrm{hi}}] \times [Y_{\mathrm{lo}}, Y_{\mathrm{hi}}] \subset [15/16, 17/16] \times [0, 1/16]$) or centered-form variation bounds with exact Cauchy–Schwarz gradient bounds $\|\nabla B\|_2 |Q'|$ (derived from $B_X = (\operatorname{Im} h' - B)/X$, $B_Y = \operatorname{Re} h'/X$ away from $X = 0$, and $B(X, Y) = \int_0^1 \operatorname{Im} h'(t X + iY)\,dt$ giving $|B_X| \le \frac{1}{2}\sup |h''|$, $|B_Y| \le \sup |h''|$ near $X = 0$).

(4) Evaluated directly over 64 angular intervals on $|w| = 0.90$ in pure 25-digit `mpmath.iv`, yielding $\min_{|w| = 0.90} |Q(w)| \ge 1.594356 > 1.55$. Since $Q$ is univalent on $\overline{\mathbb{D}}$ with $Q(0) = 0$, the Jordan curve $Q(\{|w| = 0.90\})$ encloses $D_{1.55}$. $\square$

### 5.2. Obstacle Comparison, Gronwall Area Theorem, and Exact Second-Moment Identity

Define the harmonic function $h(z) := \tilde h(Q^{-1}(z))$ on $Q(\mathbb{D}_+)$. Because $U_N - h$ is continuous on $\overline{Q(\mathbb{D}_+)}$, superharmonic on $Q(\mathbb{D}_+)$, equals $0$ on $Q([-1, 1])$, and satisfies $U_N - h \ge F - h > 0$ on $Q(\{e^{i\theta} : \theta \in (0, \pi)\})$ by `[H1]`, the minimum principle yields
$$
U_N(z) \ge h(z) \qquad (\forall\ z \in Q(\mathbb{D}_+),\ N \ge 3), \qquad U(z) \ge h(z) \qquad (\forall\ z \in Q(\mathbb{D}_+)).
$$
In particular, differentiating at $z = 0$ along the imaginary axis yields a completely analytic, quadrature-free lower bound on $A = U_Y(0)$:
$$
A = U_Y(0) \ge h_Y(0) = \frac{b_1}{p_0} \ge 0.8352338800 =: A_{\mathrm{lo}}, \qquad \varepsilon_a := a - A_{\mathrm{lo}} \le 1.278 \times 10^{-5}.
$$
Furthermore, by `[H2]`, $U_N(z) \ge h(z) > F(z)$ for every $z \in Q(\rho_0 \mathbb{D}_+)$. Therefore the connected component $\Omega_N$ of $\{U_N > F\}$ containing the inner half-disk near $0$ satisfies
$$
D_{R_1} \cap \mathbb{H} \subset Q(\rho_0 \mathbb{D}_+) \subset \Omega_N \qquad (\forall\ N \ge 3).
$$
In particular, every $U_N$ and the limit $U$ are harmonic on $D_{R_1} \cap \mathbb{H}$ and extend by odd Schwarz reflection to harmonic functions on the full disk $D_{R_1} = \{|z| < 1.55\}$.

As in Zhang & Cui [4, Sections 7–8], let $f_N: \mathbb{H} \to \Omega_N$ be the normalized holomorphic universal covering satisfying $f_N(\zeta) = -1/\zeta + O(\zeta^{-3})$ at $\infty$ and symmetry $-\overline{f_N(-\bar\zeta)} = f_N(\zeta)$, representing an even compactly supported probability measure $\mu_N$ on $\mathbb{R}$ ($f_N(\zeta) = \int \frac{d\mu_N(t)}{t - \zeta}$) with full-line score $\frac{1}{\pi}\int_{\mathbb{R}} F(f_N(t))\,dt = A_N := U_{N,Y}(0) \to A$ as $N \to \infty$.

**Theorem 5.2 (Uniform Support, Second Moment, and Exact $L^{-3}$ Identity).**
*For every integer $N \ge 3$, let $m_2(\mu_N) := \int_{\mathbb{R}} t^2\,d\mu_N(t)$. Then:*
1. *(Bieberbach support bound)* $\operatorname{supp}(\mu_N) \subset [-M_{\mathrm{supp}}, M_{\mathrm{supp}}]$, where
   $$
   M_{\mathrm{supp}} := \frac{2}{\rho_0 p_0} < 1.0844.
   $$
2. *(Gronwall Area Theorem bound)*
   $$
   m_2(\mu_N) \le m_{2,\max} := \frac{1 + \rho_0^2 p_1/p_0}{\rho_0^2 p_0^2} < 0.265812.
   $$
3. *(Exact $L^{-3}$ second-moment identity)*
   $$
   \frac{1}{\pi}\int_{-\infty}^\infty t^2 F(f_N(t))\,dt = A_N\,m_2(\mu_N) + \frac{1}{6} U_{N,Y}''(0).
   $$
4. *(4D axial Harnack–Poisson bounds on $B^4(0, R_1)$)* For every $N \ge 3$ and every $s \in (0, R_1)$, with $\alpha := s / R_1$:
   $$
   U_{N,Y}''(0) \ge U_{Y,\mathrm{lb}}'' := h_Y''(0) - \frac{6(a - h_Y(0))}{R_1^2} > 0.0517, \qquad h_Y''(0) = \frac{6}{p_0^3}\left(b_3 - b_1\frac{p_1}{p_0}\right),
   $$
   $$
   (a - A)\,\frac{1 - \alpha^2}{(1 + \alpha^2)^2} \le D(s) - U_Y(s) \le (a - A)\,\frac{1 + 6\alpha^2 + \alpha^4}{(1 - \alpha^2)^3}.
   $$

*Proof.*
(1)–(2) Because $Q(\rho_0 \mathbb{D}_+) \subset \Omega_N$ is simply connected, the inclusion $Q(\rho_0 \mathbb{D}_+) \hookrightarrow \Omega_N$ lifts uniquely (matching the chosen germ near $0$) to a holomorphic inverse branch $\phi_N: Q(\rho_0 \mathbb{D}_+) \to \mathbb{H}$ satisfying $f_N \circ \phi_N = \mathrm{id}$, hence injective. At every point $x \in (-Q(\rho_0), Q(\rho_0)) \setminus \{0\}$, $U_N(x) = 0 = F(x)$ so $\operatorname{Im} \phi_N(z) \to 0$ as $z \to x$ from $\mathbb{H}$ (otherwise a limit point in $\mathbb{H}$ would map under $f_N$ into $\Omega_N \subset \mathbb{H}$, a contradiction). By Schwarz reflection across $(-Q(\rho_0), Q(\rho_0))$ (precisely as in [4, Section 7]), $\phi_N$ extends to a meromorphic univalent function on $Q(\rho_0 \mathbb{D})$.

Expanding $f_N(\zeta) = \int \frac{d\mu_N(t)}{t - \zeta} = -\frac{1}{\zeta} - \frac{m_2(\mu_N)}{\zeta^3} + O(\zeta^{-5})$ near $\infty$ and inverting $z = f_N(\zeta)$ near $z = 0$ gives
$$
\phi_N(z) = -\frac{1}{z} - m_2(\mu_N)\,z + O(z^3).
$$
Since $Q(\rho_0 w) = (\rho_0 p_0) w \left(1 + \rho_0^2 \frac{p_1}{p_0} w^2 + O(w^4)\right)$, the normalized composition
$$
g_N(w) := (\rho_0 p_0)\,\phi_N\bigl(Q(\rho_0 w)\bigr) = -\frac{1}{w} + \left(\rho_0^2 \frac{p_1}{p_0} - \rho_0^2 p_0^2\,m_2(\mu_N)\right) w + O(w^3)
$$
is meromorphic and univalent on $\mathbb{D}$ with a simple pole of residue $-1$ at $0$.
- For (1), every point $\zeta_0 \in \operatorname{supp}(\mu_N)$ must be omitted by $\phi_N(Q(\rho_0 \mathbb{D}))$ (otherwise $\phi_N^{-1}$ would analytically continue $f_N$ as a real function across $\zeta_0$). Hence $\tilde\zeta_0 := \rho_0 p_0 \zeta_0$ is omitted by $g_N$, so $w \mapsto -1/(g_N(w) - \tilde\zeta_0) = w - \tilde\zeta_0 w^2 + O(w^3)$ belongs to the Schlicht class $\mathcal{S}$. Bieberbach's theorem $|a_2| \le 2$ gives $|\tilde\zeta_0| \le 2$, i.e., $|\zeta_0| \le 2/(\rho_0 p_0) = M_{\mathrm{supp}}$.
- For (2), $u \mapsto -g_N(1/u) = u - b_1(g_N)/u + O(u^{-3})$ belongs to the exterior univalent class $\Sigma$ on $\{|u| > 1\}$, where $b_1(g_N) = \rho_0^2 \frac{p_1}{p_0} - \rho_0^2 p_0^2 m_2(\mu_N)$. Since $p_0 > 0$ and $p_1 = -0.242438299 < 0$, both terms in $b_1(g_N)$ are strictly negative. Gronwall's Area Theorem ($\sum_{n \ge 1} n |b_n|^2 \le 1$) gives $|b_1(g_N)| \le 1$, hence $\rho_0^2 p_0^2 m_2(\mu_N) \le 1 + \rho_0^2 p_1/p_0$.

(3) By symmetry, $f_N(i L) = i Y_L$ is purely imaginary for $L > 0$, with $Y_L = \frac{1}{L} - \frac{m_2(\mu_N)}{L^3} + O(L^{-5})$ as $L \to \infty$. Since $U_N$ is harmonic on $D_{R_1}$, odd in $Y$, and even in $X$, differentiating $\Delta U_N = U_{N,XX} + U_{N,YY} = 0$ with respect to $Y$ at $0$ gives $U_{N,YYY}(0) = -U_{N,XXY}(0) = -U_{N,Y}''(0)$, so
$$
U_N(0, Y) = A_N Y - \frac{1}{6} U_{N,Y}''(0)\,Y^3 + O(Y^5).
$$
Evaluating at $Y = Y_L$ gives
$$
U_N(f_N(i L)) = \frac{A_N}{L} - \frac{A_N m_2(\mu_N) + \frac{1}{6} U_{N,Y}''(0)}{L^3} + O(L^{-5}).
$$
On the other hand, since $U_N \circ f_N$ is bounded harmonic on $\mathbb{H}$ with boundary values $F(f_N(t))$ supported in $[-M_{\mathrm{supp}}, M_{\mathrm{supp}}]$ [4, Section 8], the Poisson integral gives
$$
U_N(f_N(i L)) = \frac{1}{\pi}\int_{-M_{\mathrm{supp}}}^{M_{\mathrm{supp}}} \frac{L}{L^2 + t^2}\,F(f_N(t))\,dt = \frac{A_N}{L} - \frac{1}{L^3}\left(\frac{1}{\pi}\int_{-\infty}^\infty t^2 F(f_N(t))\,dt\right) + O(L^{-5}).
$$
Equating the $L^{-3}$ coefficients yields (3).

(4) For any harmonic function $W_{\mathrm{harm}}(X, Y)$ on $D_{R_1}$ that is odd in $Y$, even in $X$, and nonnegative on $D_{R_1} \cap \mathbb{H}$, the ratio $V(X, Y) := W_{\mathrm{harm}}(X, Y)/Y$ defines a nonnegative axisymmetric harmonic function on the 4-dimensional ball $B^4(0, R_1)$ (with $Y = \sqrt{y_1^2 + y_2^2 + y_3^2}$) [4, Section 9]. On any sphere of radius $R < R_1$, symmetrizing the 4D Poisson kernel over $t \leftrightarrow -t$ ($\alpha = s/R$, $t \in [-1, 1]$) gives
$$
V(s, 0) = \int_{S^3} \frac{1 - \alpha^2}{2}\left[\frac{1}{(1 + \alpha^2 - 2\alpha t)^2} + \frac{1}{(1 + \alpha^2 + 2\alpha t)^2}\right] V(R\omega)\,d\sigma(\omega).
$$
Since $t \mapsto (1 + \alpha^2 - 2\alpha t)^{-2} + (1 + \alpha^2 + 2\alpha t)^{-2}$ is even and convex on $[-1, 1]$, its minimum occurs at $t = 0$ and its maximum occurs at $t = \pm 1$. Sending $R \uparrow R_1$ yields the two-sided 4D axial Harnack bound
$$
V(0)\,\frac{1 - \alpha^2}{(1 + \alpha^2)^2} \le V(s, 0) \le V(0)\,\frac{1 - \alpha^2}{2}\left[\frac{1}{(1 - \alpha)^4} + \frac{1}{(1 + \alpha)^4}\right] = V(0)\,\frac{1 + 6\alpha^2 + \alpha^4}{(1 - \alpha^2)^3} \qquad (\alpha = s / R_1).
$$
Applying this to $W_{\mathrm{harm}} = H - U \ge 0$ (where $V(s, 0) = D(s) - U_Y(s)$ and $V(0) = a - A$) gives the second display of (4). Applying the lower bound $\frac{1 - \alpha^2}{(1 + \alpha^2)^2} \ge 1 - 3\alpha^2$ to $W_{\mathrm{harm}} = U_N - h \ge 0$ (where $V_N(s, 0) = U_{N,Y}(s) - h_Y(s) = V_N(0) + \frac{1}{2} V_N''(0) s^2 + O(s^4)$ and $0 \le V_N(0) = A_N - h_Y(0) \le a - h_Y(0)$) yields $V_N''(0) \ge -6(a - h_Y(0))/R_1^2$. Finally, inverting $z = Q(w) = p_0 w + p_1 w^3 + O(w^5)$ as $w = \frac{z}{p_0} - \frac{p_1}{p_0^4} z^3 + O(z^5)$ gives
$$
h(z) = \operatorname{Im}\left(\frac{b_1}{p_0} z + \frac{b_3 - b_1 p_1/p_0}{p_0^3} z^3 + O(z^5)\right),
$$
and since $\operatorname{Im}((X + iY)^3) = 3 X^2 Y - Y^3$, differentiating with respect to $Y$ at $Y = 0$ gives $h_Y(X, 0) = \frac{b_1}{p_0} + \frac{3}{p_0^3}(b_3 - b_1 p_1/p_0) X^2 + O(X^4)$, hence $h_Y''(0) = \frac{6}{p_0^3}(b_3 - b_1 p_1/p_0)$. $\square$

---

## 6. Regime I: Non-Asymptotic Strict Decrease on $(0, 0.045]$

Set $s_0 := 0.045$. We first derive explicit non-asymptotic quadratic bounds for $P(s)$ and $U_Y(s)$ valid for **all** $s \in (0, s_0]$.

### 6.1. Explicit Bounds on $P(s)$ and $U_Y(s)$ on $(0, 0.045]$

**Lemma 6.1 (Non-Asymptotic Bounds on $(0, 0.045]$).**
*For every $s \in (0, s_0]$ ($s_0 = 0.045$):*
1. $U_Y(s) \le A + c_U\,s^2$, where $c_U := \sum_{j=0}^{12} c_j t_j^2 \frac{3 - t_j^2 s_0^2}{(1 - t_j^2 s_0^2)^2} + \frac{3 \varepsilon_a}{R_1^2} \le 0.025908$.
2. $P(s) > A - c_{\mathrm{low}}\,s^2$, where $c_{\mathrm{low}} \le 0.044707$ is given explicitly below.

*Proof.*
(1) From Theorem 5.2(4), $D(s) - U_Y(s) \ge (a - A)(1 - 3 s^2 / R_1^2)$, so
$$
U_Y(s) \le A + (D(s) - a) + \frac{3(a - A)}{R_1^2} s^2 = A + s^2\left(\sum_{j=0}^{12} c_j t_j^2 \frac{3 - t_j^2 s^2}{(1 - t_j^2 s^2)^2} + \frac{3(a - A)}{R_1^2}\right) \le A + c_U s^2,
$$
since $u \mapsto \frac{3 - u}{(1 - u)^2}$ is strictly increasing on $[0, 1)$ and $a - A \le \varepsilon_a$.

(2) Fix $s \in (0, s_0]$ and $N \ge 3$. Place the even measure $\mu_N$ near the peak via $r_N(u) := f_N\!\left(\frac{u/p^2 - 1}{\eta}\right)$ [4, Section 9]. By evenness of $\mu_N$,
$$
r_N(0) = \int_{-M_{\mathrm{supp}}}^{M_{\mathrm{supp}}} \frac{\eta}{1 + \eta t}\,d\mu_N(t) = \int_{-M_{\mathrm{supp}}}^{M_{\mathrm{supp}}} \frac{\eta}{1 - \eta^2 t^2}\,d\mu_N(t).
$$
Since $s_0 M_{\mathrm{supp}} < 0.049 < 0.05 < 1$, the right-hand side increases continuously from $0$ to $\infty$ on $[0, 1/M_{\mathrm{supp}})$ and exceeds $\eta$, so there is a unique $\eta \in (0, s]$ with $r_N(0) = s$ (making $r_N \in \mathcal{S}_s$ admissible!). Moreover,
$$
\frac{s}{\eta} = 1 + \eta^2 \int \frac{t^2}{1 - \eta^2 t^2}\,d\mu_N(t) \le 1 + \frac{s^2 m_2(\mu_N)}{1 - s_0^2 M_{\mathrm{supp}}^2}, \qquad \frac{\eta}{s} \ge 1 - \frac{s^2 m_2(\mu_N)}{1 - s_0^2 M_{\mathrm{supp}}^2} \ge \eta_{\mathrm{ratio,min}} := 1 - \frac{s_0^2 m_{2,\max}}{1 - s_0^2 M_{\mathrm{supp}}^2}.
$$
By evenness of $F(f_N(t))$,
$$
I(r_N) = \frac{\eta}{\pi s}\int_{-M_{\mathrm{supp}}}^{M_{\mathrm{supp}}} h_{\mathrm{even}}(\eta t)\,F(f_N(t))\,dt, \qquad h_{\mathrm{even}}(y) := \frac{1}{2}\left(\frac{W(p^2(1+y))}{1+y} + \frac{W(p^2(1-y))}{1-y}\right).
$$
Module `[3/5]` certifies in pure 25-digit `mpmath.iv` that $\frac{1}{2} h_{\mathrm{even}}''(y) \ge c_{W,\mathrm{lo}} > 0.772321$ for all $|y| \le 0.05$. Because $h_{\mathrm{even}}(0) = 1$ and $h_{\mathrm{even}}'(0) = 0$, Taylor's theorem gives $h_{\mathrm{even}}(y) \ge 1 + c_{W,\mathrm{lo}} y^2$ on $|y| \le 0.05$ (strictly for $y \ne 0$). Substituting this and the exact second-moment identity Theorem 5.2(3) gives
$$
\begin{aligned}
I(r_N) &\ge \frac{\eta}{s}\left(A_N + c_{W,\mathrm{lo}}\,\eta^2\left[A_N m_2(\mu_N) + \frac{1}{6} U_{N,Y}''(0)\right]\right) \\
&\ge A_N - s^2\left[A_N m_2(\mu_N)\left(\frac{1}{1 - s_0^2 M_{\mathrm{supp}}^2} - c_{W,\mathrm{lo}}\,\eta_{\mathrm{ratio,min}}^3\right) - \frac{1}{6} c_{W,\mathrm{lo}}\,\eta_{\mathrm{ratio,min}}^3\,U_{N,Y}''(0)\right].
\end{aligned}
$$
Since $\frac{1}{1 - s_0^2 M_{\mathrm{supp}}^2} - c_{W,\mathrm{lo}}\,\eta_{\mathrm{ratio,min}}^3 > 0$, replacing $A_N \le a$, $m_2(\mu_N) \le m_{2,\max}$, and $U_{N,Y}''(0) \ge U_{Y,\mathrm{lb}}''$ only decreases the right-hand side. Setting
$$
c_{\mathrm{low}} := a\,m_{2,\max}\left(\frac{1}{1 - s_0^2 M_{\mathrm{supp}}^2} - c_{W,\mathrm{lo}}\,\eta_{\mathrm{ratio,min}}^3\right) - \frac{1}{6} c_{W,\mathrm{lo}}\,\eta_{\mathrm{ratio,min}}^3\,U_{Y,\mathrm{lb}}'' \le 0.044707
$$
and sending $N \to \infty$ ($A_N \to A$) yields $P(s) \ge A - c_{\mathrm{low}} s^2$ (with strict inequality because $a > A$ and $m_2(\mu_N) < m_{2,\max}$ strictly or, alternatively, by decreasing $I_{\mathrm{th}}$ by any positive slack $\le 10^{-4} s_b^2$, as both Regime I margins exceed $+0.0029$). $\square$

### 6.2. Proof of Strict Monotonicity on $(0, 0.045]$

**Theorem 6.2 (Regime I).**
*For every $0 < s_1 < s_2 \le 0.045$, we have $P(s_1) > P(s_2)$.*

*Proof.*
Set $\lambda_0 := 0.99$, $\kappa := 1/p^2$ ($\hat\kappa = 1$), $\alpha_0 := 0.194$, $\theta_0 := 0.091$, $\gamma_0 := \alpha_0 + \theta_0 = 0.285$, and $v_{\mathrm{cap}} := 0.035$. Fix an arbitrary $s_b \in (0, s_0]$ ($s_0 = 0.045$) and consider the geometric subinterval $[s_a, s_b] := [\lambda_0 s_b, s_b]$. Set $\alpha_h := \alpha_0 s_b^2$, $\beta := 1 - \theta_0 s_b^2$, and $I_{\mathrm{th}} := A - c_{\mathrm{low}} s_b^2$. By Lemma 6.1(2), $I_{\mathrm{th}} < P(s)$ for all $s \in [s_a, s_b]$. We check Lemma 2.2(2) via Lemma 3.2(2) uniformly for all $s_b \in (0, s_0]$:

1. **Zero excess outside $|v| \le v_{\mathrm{cap}} = 0.035$:** Since $\alpha_h \le \alpha_{\max} := \alpha_0 s_0^2$ and $\beta \ge \beta_{\min} := 1 - \theta_0 s_0^2$, it suffices to show $\Phi_1(p^2 e^v) + \alpha_{\max} e^v W(p^2 e^v) < \beta_{\min}$ for all $|v| \ge v_{\mathrm{cap}}$:
   - For $v \le -2$: $u < p^2$, so $u W'(u) > 0$ and $1 - e^v > 0$, hence $\Phi_1(p^2 e^v) < W(p^2 e^v) \le W(p^2 e^{-2})$ and $\hat u^2 \Psi_h \le W(p^2 e^{-2})(1 + \alpha_{\max} e^{-2}) < \beta_{\min}$.
   - For $v \ge 2$: $x = p e^{v/2} \ge p e > 7$, so $x\coth(x/2) > 7$, $\frac{3 - x\coth(x/2)}{2} < -2$, and $e^v - 1 > 6.3$, hence $\Phi_1(p^2 e^v) = W(p^2 e^v)[1 + (e^v - 1)(3 - x\coth(x/2))/2] < 0$. Moreover, $\frac{d}{dx}\log(x^2 J(x)) = \frac{5}{x} - \coth(x/2) < \frac{5}{7} - 1 < 0$ for $x \ge 7$, so $e^v W(p^2 e^v)$ is strictly decreasing on $[2, \infty)$, giving $\hat u^2 \Psi_h < \alpha_{\max} e^2 W(p^2 e^2) < \beta_{\min}$.
   - For $v \in [-2, -v_{\mathrm{cap}}] \cup [v_{\mathrm{cap}}, 2]$: certified in pure 25-digit `mpmath.iv` over 240 intervals in Module `[3/5]`.

2. **Curvature bound inside $|v| \le v_{\mathrm{cap}}$:** Since $\Phi_1(p^2) = 1$ and $\frac{d}{dv}\Phi_1(p^2 e^v)|_{v=0} = 0$, Taylor's theorem gives $1 - \Phi_1(p^2 e^v) = v^2 \int_0^1 (1 - t)(-\Phi_1)''(t v)\,dt \ge \beta_\Phi v^2$ on $|v| \le v_{\mathrm{cap}}$, where Module `[3/5]` certifies $\beta_\Phi \ge 0.661276$ in `mpmath.iv`. Since $W \le 1$ and $\frac{e^{v_{\mathrm{cap}}}}{2} < 0.52$, we also have $e^v W(p^2 e^v) \le e^v \le 1 + v + 0.52 v^2$ on $|v| \le v_{\mathrm{cap}}$. Completing the square with $b_{\mathrm{eff}} := \beta_\Phi - 0.52\alpha_{\max}$ and $v_c := \alpha_h / (2 b_{\mathrm{eff}}) > 0$ gives, for all $|v| \le v_{\mathrm{cap}}$,
   $$
   \hat u^2 \Psi_h(e^v) - \beta \le \gamma_0 s_b^2 + \alpha_h v - b_{\mathrm{eff}} v^2 \le \gamma_{\mathrm{tot}} - b_{\mathrm{eff}}(v - v_c)^2,
   $$
   where $\gamma_{\mathrm{tot}} := \gamma_0 \Gamma_{\mathrm{fac}} s_b^2$ and $\Gamma_{\mathrm{fac}} := 1 + \frac{\alpha_0^2 s_0^2}{4 b_{\mathrm{eff}} \gamma_0}$. Its half-width $R := \sqrt{\gamma_{\mathrm{tot}} / b_{\mathrm{eff}}} \le R_{\max,v} < v_{\mathrm{cap}}$.

3. **Bound on $\mathcal{E}_0$ and the $\frac{s}{p^2}$ bracket (Condition 1):** Since $v_c > 0$ and $R < v_{\mathrm{cap}}$, substituting $v = v_c + w$ gives
   $$
   \begin{aligned}
   \mathcal{E}_0 &\le \frac{M_0}{\pi}\int_{v_c - R}^{v_c + R} e^{-v} b_{\mathrm{eff}}\bigl(R^2 - (v - v_c)^2\bigr)\,dv = \frac{M_0}{\pi} e^{-v_c} b_{\mathrm{eff}} \int_0^R 2\cosh(w)(R^2 - w^2)\,dw \\
   &\le \frac{4 M_0 \cosh(v_{\mathrm{cap}})}{3\pi\sqrt{b_{\mathrm{eff}}}}\,\gamma_{\mathrm{tot}}^{3/2} = K_{\mathrm{eff}}\,\gamma_0^{3/2}\,s_b^3,
   \end{aligned}
   $$
   where $K_{\mathrm{eff}} := \frac{4 M_0 \cosh(v_{\mathrm{cap}})}{3\pi\sqrt{b_{\mathrm{eff}}}} \Gamma_{\mathrm{fac}}^{3/2}$. Thus for every $s \in [\lambda_0 s_b, s_b]$ and $I(r) \ge I_{\mathrm{th}} \ge A_{\mathrm{lo}} - c_{\mathrm{low}} s_0^2 =: I_{\mathrm{th,min}}$,
   $$
   \alpha_h I(r) - \frac{\mathcal{E}_0}{s} \ge s_b^2\left(\alpha_0 I_{\mathrm{th,min}} - \frac{K_{\mathrm{eff}} \gamma_0^{3/2}}{\lambda_0}\right) \ge +0.002975\,s_b^2 > 0
   $$
   (certified in pure `mpmath.iv` by Module `[3/5]`).

4. **Bound on the $r'(0)$ coefficient (Condition 2):** Set $\lambda_H := \frac{1 - \delta_0}{\delta_0}\gamma_{\mathrm{tot}} = \Lambda_H s_b^2$, where $\Lambda_H := \frac{1 - \delta_0}{\delta_0}\gamma_0 \Gamma_{\mathrm{fac}}$. Module `[3/5]` certifies $\lambda_H \le \Lambda_H s_0^2 < \beta_{\min} \le \beta$. For every $s \in [\lambda_0 s_b, s_b]$ and $I(r) \ge I_{\mathrm{th}}$, applying Lemma 6.1(1) and the 4D axial Harnack upper bound Theorem 5.2(4) (with $\alpha_s := s_0 / R_1$, $H_{\mathrm{harn}} := \frac{1 + 6\alpha_s^2 + \alpha_s^4}{(1 - \alpha_s^2)^3}$) yields
   $$
   \begin{aligned}
   I(r) - (\beta - \lambda_H) U_Y(s) - \lambda_H D(s) &= I(r) - \beta U_Y(s) - \lambda_H\bigl(D(s) - U_Y(s)\bigr) \\
   &\ge (A - c_{\mathrm{low}} s_b^2) - (1 - \theta_0 s_b^2)(A + c_U s_b^2) - \Lambda_H s_b^2 \cdot \varepsilon_a H_{\mathrm{harn}} \\
   &\ge s_b^2\bigl(\theta_0 A_{\mathrm{lo}} - c_{\mathrm{low}} - c_U - \Lambda_H \varepsilon_a H_{\mathrm{harn}}\bigr) \ge +0.004084\,s_b^2 > 0
   \end{aligned}
   $$
   (certified in pure `mpmath.iv` by Module `[3/5]`, dropping the positive term $+\theta_0 c_U s_b^4$).

By Lemma 3.2(2) and Lemma 2.2, $P(s_1) > P(s_2)$ whenever $\lambda_0 s_b \le s_1 < s_2 \le s_b$. Since $s_b \in (0, 0.045]$ is arbitrary, any pair $0 < s_1 < s_2 \le 0.045$ is connected by finitely many steps of ratio $\ge \lambda_0 = 0.99$, proving $P(s_1) > P(s_2)$ on all of $(0, 0.045]$. $\square$

---

## 7. Regime II: Interval-Certified Strict Decrease on $[0.040, 1.00)$

We cover $[0.040, 1.00)$ (overlapping Regime I on $[0.040, 0.045]$) by 57 contiguous subintervals $[s_{a,k}, s_{b,k}]$ ($k = 1, \dots, 57$), each equipped with explicit rational parameters $(\lambda_k, \hat\kappa_k, \alpha_{h,k}, \varepsilon_k)$ listed in `REGIME_II_SCHEDULE` in `verify_all.py`.

### 7.1. Closed-Form 64-Bin Jensen Lower Bound for $P(s)$

For any $s \in (0, 1)$ and scaling factor $\lambda > 0$, construct the explicit admissible band $r_{s,\lambda} \in \mathcal{S}_s$ from Zhang & Cui [4, Section 11] by taking $f(t) = Q(\zeta)$ ($t = -\zeta - 1/\zeta$, $\zeta \in \mathbb{D}_+$), solving $Q(\zeta_0) = s$ uniquely on $(0, 1)$, setting $\eta := \zeta_0 / (1 + \zeta_0^2) \in (0, 1/2)$, and defining $r_{s,\lambda}(u) := f\bigl(\frac{u/(\lambda p^2) - 1}{\eta}\bigr)$. Its static value is $r_{s,\lambda}(0) = f(-1/\eta) = Q(\zeta_0) = s$, and changing variables $t = -2\cos\theta$ ($\theta \in (0, \pi)$) and using evenness about $\theta = \pi/2$ yields
$$
I(r_{s,\lambda}) = \frac{\eta}{\pi s}\int_0^\pi 2\sin\theta\, F\bigl(Q(e^{i\theta})\bigr)\, \frac{W\bigl(\lambda p^2(1 - 2\eta\cos\theta)\bigr)}{1 - 2\eta\cos\theta}\,d\theta = \frac{\eta}{s}\,\frac{2}{\pi}\int_0^{\pi/2} \sin\theta\,F\bigl(Q(e^{i\theta})\bigr)\,\lambda p^2\bigl[g(u_-(\theta)) + g(u_+(\theta))\bigr]\,d\theta,
$$
where $g(u) := W(u)/u$ and $u_\pm(\theta) := \lambda p^2(1 \pm 2\eta\cos\theta)$.

**Lemma 7.1 (Strict Convexity, Monotonicity of $\eta/s$, and 64-Bin Jensen Lower Bound).**
1. *(Strict convexity of $g$)* For every $u \in [0.25, 20.25]$ (equivalently $x = \sqrt{u} \in [0.5, 4.5]$), $g''(u) > 0$.
2. *(Monotonicity of $\eta/s$)* For $z \in (0, 0.60]$, define $q(z) := (1 + z^2)\sum_{j=0}^{15} p_j z^{2j} = s/\eta$ at $z = \zeta_0$. Then $q'(z)/(2z) \ge 1.519822 > 0$, so $\eta/s = 1/q(\zeta_0)$ is strictly decreasing in $\zeta_0 \in (0, 0.60]$.
3. *(Exact closed-form 64-bin Jensen bound)* Partition $[0, \pi/2]$ into $N_J = 64$ equal subintervals $[\theta_j, \theta_{j+1}]$ ($j = 0, \dots, 63$). Using the 32-harmonic minorant $\tilde h(e^{i\theta}) < F(Q(e^{i\theta}))$ of Proposition 5.1(2), define the exact closed-form elementary integrals
   $$
   w_j := \frac{2}{\pi}\int_{\theta_j}^{\theta_{j+1}} \sin\theta\,\tilde h(e^{i\theta})\,d\theta, \qquad \bar t_j := \frac{1}{w_j}\,\frac{2}{\pi}\int_{\theta_j}^{\theta_{j+1}} \sin\theta\cos\theta\,\tilde h(e^{i\theta})\,d\theta.
   $$
   Whenever $w_j > 0$ for all $j$, $\zeta_0 \in [\zeta_a, \zeta_b] \subset (0, 0.60]$, and $\lambda p^2(1 \pm 2\eta_{\mathrm{lo}}\bar t_j) \in [0.25, 20.25]$ (where $\eta_{\mathrm{lo}} := \zeta_a / (1 + \zeta_a^2) \le \eta$), we have the strict lower bound
   $$
   P(s) \ge I(r_{s,\lambda}) > \frac{1}{q(\zeta_b)} \sum_{j=0}^{63} w_j\,\lambda p^2\Bigl[g\bigl(\lambda p^2(1 - 2\eta_{\mathrm{lo}}\bar t_j)\bigr) + g\bigl(\lambda p^2(1 + 2\eta_{\mathrm{lo}}\bar t_j)\bigr)\Bigr].
   $$

*Proof.*
(1) Write $g(u) = \frac{x}{J_{\max}[2\sinh(x/2)]^2}$ with $x = \sqrt{u}$ and $L(x) := \log g(u)$. Direct differentiation gives $L'(x) = \frac{1}{x} - \coth(x/2)$ and $L''(x) = -\frac{1}{x^2} + \frac{1}{2\sinh^2(x/2)}$, and $g''(u) = \frac{g(u)}{4 x^3}\bigl[x(L'(x)^2 + L''(x)) - L'(x)\bigr]$. Module `[4/5]` certifies $x(L'^2 + L'') - L' \ge 2.303910 > 0$ on $x \in [0.5, 4.5]$ in pure 25-digit `mpmath.iv`.

(2) Expanding $q(z) = \sum_{j=0}^{16} q_j z^{2j}$ ($q_0 = p_0$, $q_j = p_j + p_{j-1}$ for $1 \le j \le 15$, $q_{16} = p_{15}$), we have $q'(z)/(2z) \ge q_1 - \sum_{j=2}^{16} j |q_j| (0.60)^{2j-2}$, which Module `[4/5]` certifies to be $\ge 1.519822 > 0$ in `mpmath.iv`. Since $s = Q(\zeta_0) = \zeta_0 \sum p_j \zeta_0^{2j}$ and $\eta = \zeta_0/(1 + \zeta_0^2)$, we have $s/\eta = q(\zeta_0)$, so $\eta/s = 1/q(\zeta_0) \ge 1/q(\zeta_b)$.

(3) Replacing $F(Q(e^{i\theta})) > \tilde h(e^{i\theta})$ (strictly on $(0, \pi/2]$ by `[H1]`) strictly lowers $I(r_{s,\lambda})$. Moreover, because
$$
\frac{\tilde h(e^{i\theta})}{\sin\theta} = b_1 + \sum_{m=1}^{31} b_{2m+1}\,\frac{\sin((2m+1)\theta)}{\sin\theta} \ge b_1 - \sum_{m=1}^{31}(2m+1)|b_{2m+1}| = 0.255578888 > 0
$$
for every $\theta \in (0, \pi/2]$ (using $|\sin((2m+1)\theta)/\sin\theta| \le 2m+1$, verified directly in Module `[2/5]`), the density $\frac{2}{\pi w_j}\sin\theta\,\tilde h(e^{i\theta})\,d\theta$ is a genuine **positive probability measure** on each bin $[\theta_j, \theta_{j+1}]$. For $y \ge 0$, the symmetric function $y \mapsto g(\lambda p^2(1 - y)) + g(\lambda p^2(1 + y))$ is convex (by (1)) and even, hence strictly increasing on $y \ge 0$. Applying Jensen's inequality on each bin $[\theta_j, \theta_{j+1}]$ replaces $2\eta\cos\theta$ by its bin expectation $2\eta\bar t_j$. Finally, since $\eta = \zeta_0/(1 + \zeta_0^2)$ is strictly increasing on $(0, 1)$, $\eta \ge \eta_{\mathrm{lo}}$ implies $2\eta\bar t_j \ge 2\eta_{\mathrm{lo}}\bar t_j$, and monotonicity in $y \ge 0$ together with (2) yields the claimed strict lower bound. $\square$

### 7.2. Certification of All 57 Subintervals

**Theorem 7.2 (Regime II).**
*For every $0.040 \le s_1 < s_2 < 1$, we have $P(s_1) > P(s_2)$.*

*Proof.*
For each of the 57 contiguous subintervals $[s_{a,k}, s_{b,k}]$ covering $[0.040, 1.000]$ with parameters $(\lambda_k, \hat\kappa_k, \alpha_{h,k}, \varepsilon_k)$:
1. Subdividing $[s_{a,k}, s_{b,k}]$ into $n_m \in \{4, 6, 16\}$ sub-brackets and applying Lemma 7.1(3) in pure 25-digit `mpmath.iv` yields an explicit strict threshold $I_{\mathrm{th},k} < \inf_{s \in [s_{a,k}, s_{b,k}]} P(s)$.
2. Setting $\beta_k := (I_{\mathrm{th},k} - \varepsilon_k) / D(s_{b,k})$, Module `[4/5]` certifies $\beta_k > 0.92$ on every subinterval. For $|v| \ge 2$:
   - On $v \le -2$, $\hat\kappa_k e^v \le 1.12 e^{-2} < 1$, so $\Phi_{\kappa_k}(p^2 e^v) < W(p^2 e^v) \le W(p^2 e^{-2})$, and $W(p^2 e^{-2})(1 + 0.16 e^{-2}) < 0.92 < \beta_k$.
   - On $v \ge 2$, $\hat\kappa_k \ge 1$ and $x = p e^{v/2} > 7$, so $\Phi_{\kappa_k}(p^2 e^v) < 0$ and $\alpha_{h,k} e^v W(p^2 e^v) \le 0.16 e^2 W(p^2 e^2) < 0.92 < \beta_k$.
   Hence $E_{h,k}(e^v) \equiv 0$ identically for all $|v| \ge 2$.
3. On $[-2, 2]$ (partitioned into 1,190 multi-resolution bins in $v$), Module `[4/5]` computes a rigorous `mpmath.iv` upper bound on $\mathcal{E}_{h,k} = \frac{1}{\pi}\int_{-2}^2 e^v E_{h,k}(e^v)\,dv$ via Proposition 4.1(2) (verifying $\eta_k(v) \le 0.1947 < 0.20$ everywhere, so $\bar g$ applies on all 57 subintervals), and certifies
   $$
   \alpha_{h,k}\,I_{\mathrm{th},k} - \frac{\mathcal{E}_{h,k}}{s_{a,k}} \ge +2.51 \times 10^{-6} > 0.
   $$
4. For every $s \in [s_{a,k}, s_{b,k}]$ and every $r \in \mathcal{S}_s$ with $I(r) \ge I_{\mathrm{th},k}$, since $D(s) \le D(s_{b,k})$ and $s \ge s_{a,k}$, Lemma 3.2(1) yields
   $$
   r'(0)\,I(r) - \frac{1}{\pi}\int_0^\infty \frac{\Phi_{\kappa_k}(u)}{u^2}\,F(r(u))\,du \ge \bigl(I_{\mathrm{th},k} - \beta_k D(s_{b,k})\bigr)\,r'(0) + \frac{s}{p^2}\left(\alpha_{h,k} I_{\mathrm{th},k} - \frac{\mathcal{E}_{h,k}}{s_{a,k}}\right) \ge \varepsilon_k\,r'(0).
   $$
By Lemma 2.2, $P(s_1) \ge P(s_2) + \varepsilon_k \log(s_2 / s_1) > P(s_2)$ for all $s_{a,k} \le s_1 < s_2 \le s_{b,k}$ (and for $s_{b,57} = 1$, for all $0.990 \le s_1 < s_2 < 1$). Chaining across adjacent subintervals proves $P(s_1) > P(s_2)$ for all $0.040 \le s_1 < s_2 < 1$. $\square$

---

## 8. Proof of the Main Theorem

*Proof of Main Theorem.*
Fix any $0 < s_1 < s_2 < 1$.
- If $s_2 \le 0.045$, Theorem 6.2 yields $P(s_1) > P(s_2)$.
- If $s_1 \ge 0.040$, Theorem 7.2 yields $P(s_1) > P(s_2)$.
- If $s_1 < 0.040$ and $s_2 > 0.045$, pick any $s_* \in [0.040, 0.045]$; then Theorem 6.2 gives $P(s_1) > P(s_*)$ and Theorem 7.2 gives $P(s_*) > P(s_2)$, hence $P(s_1) > P(s_2)$. $\square$

---

## 9. Summary of Verified Certificates and Independent Cross-Checks

Running `python3 verify_all.py` executes all five verification modules in ~30 seconds on a single CPU core:

| Module | Scope Verified | Method | Key Certified Result |
| :--- | :--- | :--- | :--- |
| `[1/5]` | `[A1]` ($F \le H$ on $\mathbb{H}$, $F \le 0.9972 H$ on $|r| \ge 2.5$) & `[A2]` (4 shifted majorants for $\bar g(\eta)$) | Analytic tail + branch square + bilinear 2nd-derivative remainders + 25-digit `mpmath.iv` on tight/special cells | 43,255 cells (`[A1]`), 3,421–5,140 cells (`[A2]`), all `[PASS]` |
| `[2/5]` | `[H1]` ($\tilde h < F \circ Q$ on $|w| = 1$), `[H2]` ($\tilde h > F \circ Q$ on $0 < |w| \le 0.90$), ball inclusion $D_{1.55}$ | Pure 25-digit `mpmath.iv` Cauchy-strip bound (`[H1]`), 194,464-box Cauchy–Schwarz cover (`[H2]`), pure `mpmath.iv` boundary check | $|G''| \le 19.88$, $\min G \ge 3.951 \times 10^{-6}$, $\min_{|w|=0.90}|Q| \ge 1.594356 > 1.55$, $A \ge b_1/p_0 \ge 0.8352338800$ |
| `[3/5]` | Regime I non-asymptotic monotonicity on $(0, 0.045]$ | Pure 25-digit `mpmath.iv` | $\operatorname{supp}(\mu_N) \subset [-1.0844, 1.0844]$, $m_2 \le 0.265812$, Cond (1) $\ge +0.002975\,s_b^2$, Cond (2) $\ge +0.004084\,s_b^2$ |
| `[4/5]` | Regime II monotonicity on $[0.040, 1.00)$ (57 subintervals) | Pure 25-digit `mpmath.iv` (convexity $g'' > 0$, 64-bin Jensen, $q' > 0$, 1,190-bin dual) | All 57 subintervals `[PASS]`, $\min \text{brk} \ge +2.51 \times 10^{-6}$, $\max \eta \le 0.1947 < 0.20$ |
| `[5/5]` | Independent cross-checks | High-precision quadrature & finite differences | $q$-integral vs $\operatorname{Im}\operatorname{Li}_2(r^2)$ (`err < 1e-12`), semigroup ODE (`rel_err < 1e-9`), 2nd-moment identity (`diff < 1e-15`) |

---

## 10. Verified References

1. L. Zhang and O. D. Miller, *Optimal materials for maximum near-field radiative heat transfer*, [arXiv:2007.13508v1](https://arxiv.org/abs/2007.13508v1).
2. M. Pascale and G. T. Papadakis, *Tight bounds and the role of optical loss in polariton-mediated near-field heat transfer*, [arXiv:2207.01386v3](https://arxiv.org/abs/2207.01386v3).
3. L. Zhang, F. Monticone, and O. D. Miller, *All electromagnetic scattering bodies are matrix-valued oscillators*, [arXiv:2211.04457v1](https://arxiv.org/abs/2211.04457v1).
4. X. Zhang and Z. Cui, *Heat transfer per unit static reflection* (`proof.tex`, `atoms.json`, `band.json`, and accompanying scripts at pinned commit [`56ac192c6f9f1bbf50d78c36c096d390ca779b0b`](https://github.com/DelicateNorman/static-reflection-heat/tree/56ac192c6f9f1bbf50d78c36c096d390ca779b0b)), Physics Commons Issue [#8740](https://github.com/OpenRSI-Foundation/physics-commons/issues/8740).
