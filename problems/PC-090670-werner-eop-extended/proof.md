# Extended Bell-Side Exact Optimality on $[69/100, 1]$, Canonical Optimality on $`[f_{\mathrm{low}}, 2/5]`$, and Narrowed Transition Bounds for Two-Qubit Werner Entanglement of Purification (`PC-090670`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## 1. Setup, Context, Prior Submissions, and Main Results

For $f \in [0, 1]$, the two-qubit Werner state on $A \otimes B = \mathbb{C}^2 \otimes \mathbb{C}^2$ is

$$
W(f) = f |\Psi^-\rangle\langle\Psi^-| + \frac{1-f}{3} P_{\mathrm{sym}}, \qquad |\Psi^-\rangle = \frac{|01\rangle - |10\rangle}{\sqrt{2}}, \quad P_{\mathrm{sym}} = I_4 - |\Psi^-\rangle\langle\Psi^-|.
$$

Its one-copy von Neumann entanglement of purification (in bits, $`\log_2`$, with $`0 \log_2 0 = 0`$) is

$$
F(f) := E_P(W(f)) = \inf_{\psi : \operatorname{Tr}_{A'B'} |\psi\rangle\langle\psi| = W(f)} S\big(\operatorname{Tr}_{BB'} |\psi\rangle\langle\psi|\big),
$$

over all pure states $`|\psi\rangle_{AA'BB'}`$ with arbitrary finite ancillary dimensions $`d_{A'}, d_{B'} < \infty`$ (attained with $`d_{A'} \le 4, d_{B'} \le 16`$, or vice versa, by Terhal et al. [1, Lemma 1]).

Set $v := \sqrt{f}$ and $u := \sqrt{(1-f)/3}$, so $v^2 + 3u^2 = 1$. The **canonical purification** $`|\sqrt{W(f)}\rangle_{AA'BB'}`$ has Schmidt amplitudes $`(a_f, b_f, b_f, b_f)`$ across $AA' : BB'$, where

$$
a_f := \frac{v + 3u}{2} = \frac{\sqrt{f} + \sqrt{3(1-f)}}{2}, \qquad b_f := \frac{|u - v|}{2} = \frac{|\sqrt{(1-f)/3} - \sqrt{f}|}{2},
$$

with squared probabilities $`q_f := a_f^2`$, $`t_f := b_f^2`$, $`q_f + 3t_f = 1`$, and canonical entropy

$$
C(f) := H(q_f, t_f, t_f, t_f) = -q_f \log_2 q_f - 3 t_f \log_2 t_f.
$$

On the Bell side ($f \ge 1/4$), define also

$$
p := \frac{4f - 1}{3}, \qquad a := \frac{1 + p}{4} = \frac{1 + 2f}{6}, \qquad b := \frac{1 - p}{4} = \frac{1 - f}{3}, \qquad L := \frac{1}{4a} = \frac{3}{2(1 + 2f)},
$$

$$
U_f(s) := \left(\sqrt{a} + \frac{b}{\sqrt{a} - s}\right)^2, \qquad T_f(s) := H\big(U_f(s),\, 1 - U_f(s) - s^2,\, s^2\big), \qquad B(f) := \min_{0 \le s \le \sqrt{b}/8} T_f(s).
$$

### Relationship to Prior Submissions (`#5032`, `#5588`, `#5605`, `#5930`)

This work addresses problem `PC-090670` ([`#5032`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5032)) and builds explicitly on the earlier accepted submissions [`#5588`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5588), [`#5605`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5605), and [`#5930`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5930):

| Domain / Result | Literature baseline [1–4] | `#5588` & `#5605` (prior, Qian) | `#5930` (prior, accepted) | **This submission (new / refined)** |
|---|---|---|---|---|
| Bell-side exact 1-variable formula $F(f) = B(f)$ | Open on $(1/4, 1)$ | Asymptotic $f \to 1^-$ upper/lower (`#5588`) | **Proved on $[29/40, 1] = [0.725, 1]$** | **NEW: Extended to $[69/100, 1] = [0.69, 1]$** (+0.035 wider; Theorem 5) |
| Minimal ancilla & analyticity on Bell side | Open | — | $(2,3)/(3,2)$ & analytic on $(0.725, 1)$ | **NEW: $(2,3)/(3,2)$ on $[0.69, 1)$ & analytic on $(0.69, 1)$** (Theorem 5) |
| 4th non-analytic transition bracket | Not established | Numerical $`f_3 \approx 0.680703`$ (`#5605`) | Proved in $(0.68070326288, 0.725)$ | **NEW: Narrowed to $(0.68070326288, 69/100)$** (**79.01%** smaller width: $0.044297 \to 0.009297$) |
| Small-$f$ exact 2-variable formula & $f \downarrow 0$ | $F(0)=1$ [2] | Rank-2 bound & 2-var upper bound (`#5605`) | **Proved on $`(0, f_0)`$ (non-explicit $`f_0`$)** & $f \downarrow 0$ expansion | Not re-claimed (credited to `#5930`) |
| Finiteness of transition set | Open | — | **Proved via $`\mathbb{R}_{\mathrm{an},\exp}`$** | Not re-claimed (credited to `#5930`) |
| Canonical optimality $F(f) = C(f)$ | $[1/64, 1/4]$ [4] | Proved on $`[f_{\mathrm{low}}, 2/5]`$ (`#5605`) | Local near $1/4$ | Reproduced cleanly with reviewer fixes applied (Theorems 1 & 2) |
| Exact canonical-failure threshold $`f_2`$ | Open | Proved $F < C$ on $`(f_2, 1)`$ (`#5605`) | — | Reproduced with `IV(13)` fix; `f_rank2` rational check (Theorems 3 & 4) |

We clearly state our **honest scope: `partial result`** on $\mathcal{I} = (0, 1/64) \cup (1/4, 1)$. Combining this submission with `#5930` leaves global lower bounds open only on $`[f_0, f_{\mathrm{low}}) \cup (2/5, 69/100)`$ (where $`f_0 > 0`$ is the non-explicit threshold of `#5930`).

---

### Summary of Main Theorems

- **Theorem 5 (NEW — Extended Exact 1-Variable Bell-Side Optimality on $[69/100, 1]$):** For every $f \in [69/100, 1]$, optimizing over all finite-dimensional complex purifications gives the exact 1-variable formula
  

$$
F(f) = B(f) = \min_{0 \le s \le \sqrt{b}/8} H\!\left(\left(\sqrt{a} + \frac{b}{\sqrt{a}-s}\right)^2,\; 1 - \left(\sqrt{a} + \frac{b}{\sqrt{a}-s}\right)^2 - s^2,\; s^2\right). \tag{1.1}
$$

  For every $f \in [69/100, 1)$, the minimum is unique and attained at a simple interior stationary point $s(f) \in (0, \sqrt{b}/8)$; every optimal purification has exactly three nonzero Schmidt probabilities given by (1.1) at $s(f)$ and minimal ancillary dimensions $(2, 3)$ or $(3, 2)$. The function $F$ is real analytic on $(69/100, 1)$ (no transitions inside this open interval). Furthermore, combining with the test point $`f_* = 0.68070326288`$ of `#5930` (independently certified via 50-digit outward-rounded intervals in `verify.py`, Suite 5C) narrows the location of the fourth non-analytic transition to
  

$$
\big(0.68070326288,\; 69/100\big),
$$

  reducing the open bracket width from $0.044297$ (`#5930`) to $0.009297$ (**$79.01\%$** reduction).

  The proof extends `#5930` from $29/40 = 0.725$ down to $69/100 = 0.69$ by combining five ingredients: (i) the $2\times 2$ compression bound $`\lambda_1 \le U_f(\sqrt{\lambda_3})`$ of `#5930`, (ii) our Global Quadratic Uhlmann bound (Lemma 2.1), (iii) a new **Marginal Schmidt-Gap Bound** $`x = \kappa_1 - \kappa_2 \le (1 - p_1)/p_1`$ (Lemma 2.1b), (iv) our variance-penalized singlet projection & tail split (Lemmas 2.2–2.3) together with a **Lagrangian Cauchy–Schwarz dual** and exact monotonicity eliminations of $(\eta, x, \rho)$, and (v) a **100% pure-integer outward-rounded branch-and-bound certificate** at scale $S = 10^{15}$ (`verify.py`, Suite 5B: $14$ slices covering $[69/100, 29/40]$, $821{,}088$ certified nodes, zero floats and zero trig calls inside the B&B loop, zero surviving boxes).

- **Theorem 1 (Refined — Sharp Lower Extension Below $1/64$ to $`[f_{\mathrm{low}}, 1/4]`$):** Let $`t_{\mathrm{low}} = 5.016283414574904304637067695652\ldots`$ and $`u_{\mathrm{low}} = 9.306088629908916408155333130979\ldots`$ be the unique solution with $1.90 \le t \le 5.10$ of
  

$$
\frac{u \ln u}{u + 1} = \frac{t \ln t}{t - 1}, \qquad H\!\left(\frac{u^2}{N}, \frac{t^2}{N}, \frac{1}{N}, \frac{1}{N}\right) = C\!\left(\frac{(u-t-2)^2}{4N}\right), \qquad N := u^2 + t^2 + 2,
$$

  and set $`c_{\mathrm{low}} := (u_{\mathrm{low}} - t_{\mathrm{low}} - 2)/\sqrt{N_{\mathrm{low}}} = 0.214679987467606705317567819541\ldots`$ and $`f_{\mathrm{low}} := c_{\mathrm{low}}^2/4 = 0.011521874254772943014008152899\ldots < 1/64`$. Then $F(f) = C(f)$ for all $`f \in [f_{\mathrm{low}}, 1/4]`$, widening the proved von Neumann nonadditivity interval $`[1/64, f_*)`$ of [4] by $3.808522\times$ ($3.81\times$) to $`[f_{\mathrm{low}}, f_*)`$ ($`f_* = 0.017085955590703439\ldots`$). (Uniqueness of $`(t_{\mathrm{low}}, u_{\mathrm{low}})`$ is restricted strictly to the certified interval $[1.90, 5.10]$; outside $[1.90, 5.10]$ Suite 2 certifies $`c_{112}(t) < c_{\mathrm{low}}`$.)

- **Theorem 2 (Refined — Canonical Optimality on $[1/4, 2/5]$):** For every $f \in [1/4, 2/5]$, $F(f) = C(f)$ over all finite-dimensional complex purifications (verified by 1,000 outward-rounded 50-digit interval slices, 1,800 exact rational `fractions.Fraction` Bernstein–SOS coefficients $\le 0$, and Generalized Lemma IV.2 with $\gamma = 2/25$ in which $H(\hat{s}^2) \le C(f) < 1$ is used *first* to prove $`\hat{s}_1^2 > 1/2 > \hat{s}_2^2`$ and hence that the linear constraint is active before deducing $`\hat{s}_1 \ge c`$).

- **Theorem 3 (Refined — Classification of Non-Analytic Transition Points):**
  1. $f = 1/4$ is a non-analytic transition of $F$: $F$ is $C^1$ at $1/4$ with $F(1/4) = F'(1/4) = 0$ and $`F(f) = -\frac{4}{3}(f - \frac{1}{4})^2 \log_2\!\big(\frac{4}{9}(f - \frac{1}{4})^2\big) + O\big((f - \frac{1}{4})^2\big)`$, so $F''(f) \to +\infty$ logarithmically as $f \to 1/4$.
  2. $F$ is real analytic on $`(f_{\mathrm{low}}, 1/4) \cup (1/4, 2/5) \cup (69/100, 1)`$ (in particular, $f = 1/64$ is not a transition).
  3. At least three additional interior transitions exist: $`f_{\mathrm{tr},1} \in [0.00542736130, f_{\mathrm{low}}]`$ (certified using the explicit rational input $`f_0 = 542736130/10^{11}`$ in Theorem 4(1)), $`f_{\mathrm{tr},2} \in [2/5, f_2]`$ with $`f_2 = 0.598831007668955240\ldots`$, and $`f_{\mathrm{tr},4} \in (0.68070326288, 69/100)`$ (Theorem 5).

- **Theorem 4 (Refined — Explicit Low-Parameter $\mathrm{U}(1)$-Covariant Upper Bounds, Closed-Form Rank-2 Bounds $F < 1$, and Exact Bifurcation $`f_2`$):**
  1. Explicit $(2, 3)$ purifications establish the closed-form rank-2 upper bounds
     

$$
F(f) \le \begin{cases} h_2\!\left(\dfrac{1 + 8f}{2(1 + 2f)}\right) < 1, & 0 < f < \dfrac{1}{4}, \\[10pt] h_2\!\left(\dfrac{3}{2(1 + 2f)}\right) < 1, & \dfrac{1}{4} < f < 1, \end{cases}
$$

  where $`h_2(x) = -x\log_2 x - (1-x)\log_2(1-x)`$. As $f \to 0^+$, $`1 - h_2\!\big(\frac{1+8f}{2(1+2f)}\big) = \frac{18}{\ln 2} f^2 + O(f^3)`$. In particular, $`F(0.004) \le h_2(1.032/2.016) = 0.999591034189\ldots < 1`$, answering in the negative the numerical question raised in Terhal et al. [1] and Chen–Winter [3] of whether $F(f) = 1$ on $[0, 0.004]$.
  2. Letting $`r_2 = 2.116162863259898034954321502266\ldots`$ be the unique root on $(1, \infty)$ of $\varphi(r) := \frac{(r+3)(1 + 4r - r^2)}{4}\ln\!\big(\frac{r+3}{r-1}\big) - (r+1)^2 = 0$ and $`f_2 := \frac{r_2^2}{3+r_2^2} = 0.598831007668955240330326849600\ldots`$ (certified via the corrected derivative $\varphi'(r) \le -8.876079 < -8.876$ on $[2, 4.25]$), the 1-parameter $\mathrm{U}(1)$-covariant family (Regime IIIb) satisfies $F(f) < C(f)$ for all $`f \in (f_2, 1)`$.
  3. Across all of $(0, 1)$, explicit $\mathrm{U}(1)$-covariant $(2,2)$ and $(2,3)$ families ($\le 2$ real variables per branch) match 800 unrestricted complex $(4,4)$ Stiefel-manifold L-BFGS runs to within $2.0 \times 10^{-15}$ (floating-point precision). This numerical agreement is reported strictly as evidence, not as a lower-bound proof on the remaining open gaps.

---

## 2. Matrix Representation and Structural Lemmas

Let $`|\psi\rangle_{AA'BB'}`$ be any purification of $W(f)$ with arbitrary finite ancillary dimensions $`d_{A'}, d_{B'} \ge 1`$. Using the Bell basis of $A \otimes B$, there exist four orthonormal unit vectors $`|\chi_\mu\rangle_{A'B'}`$ ($\mu = 0, x, y, z$) such that

$$
|\psi\rangle_{AA'BB'} = \sqrt{f}\,|\Psi^-\rangle_{AB}|\chi_0\rangle_{A'B'} + \sqrt{\frac{1-f}{3}}\Big(|\Phi^-\rangle_{AB}|\chi_x\rangle_{A'B'} + i|\Phi^+\rangle_{AB}|\chi_y\rangle_{A'B'} + |\Psi^+\rangle_{AB}|\chi_z\rangle_{A'B'}\Big).
$$

Reshaping $`|\chi_\mu\rangle`$ into $`d_{A'} \times d_{B'}`$ matrices $`M_\mu`$ ($`\operatorname{Tr}(M_\mu^\dagger M_\nu) = \delta_{\mu\nu}`$) and applying the local unitary $`I_{AA'} \otimes (-i\sigma_y)_B \otimes I_{B'}`$ produces the $`(2 d_{A'}) \times (2 d_{B'})`$ matrix across $AA' : BB'$:

$$
X = \frac{1}{\sqrt{2}}\left(v\, I_2 \otimes M_0 - u \sum_{k \in \{x,y,z\}} \sigma_k \otimes M_k\right), \qquad \operatorname{Tr}(M_\mu^\dagger M_\nu) = \delta_{\mu\nu}. \tag{2.1}
$$

Let $`X = \sum_{i=1}^r s_i |u_i\rangle\langle v_i^*|`$ be an SVD with $`s_1 \ge s_2 \ge \cdots \ge s_r > 0`$, $`p_i = s_i^2`$, $`\sum_i p_i = 1`$, and $`Q := \sum_{i \ge 4} p_i`$.

### Lemma 2.1 (Global Quadratic Uhlmann Bound)

Let $`\tau_1 := \operatorname{Tr}_{A'}(|u_1\rangle\langle u_1|) = \frac{1}{2}(I_2 + \vec{u}_1 \cdot \vec{\sigma})`$ and $`\omega_1 := \operatorname{Tr}_{B'}(|v_1\rangle\langle v_1|) = \frac{1}{2}(I_2 + \vec{v}_1 \cdot \vec{\sigma})`$ be the qubit marginals of the leading Schmidt vectors of $|\psi\rangle$, with $`u_a = \|\vec{u}_1\|, u_b = \|\vec{v}_1\| \in [0, 1]`$ and $`\vec{u}_1 \cdot \vec{v}_1 = u_a u_b d_c`$ ($`d_c \in [-1, 1]`$). Let $`K_1 := \operatorname{Tr}_A(|v_1^*\rangle\langle u_1|)`$ (rank $\le 2$) have singular values $`\kappa_1 \ge \kappa_2 \ge 0`$, and put $`x := \kappa_1 - \kappa_2`$ and $`z := 1 - (\kappa_1 + \kappa_2)^2`$. Then:
1. $`\kappa_1^2 + \kappa_2^2 = \frac{1 - u_a u_b d_c}{2}`$, $`\kappa_1 \kappa_2 = \frac{1}{4}\sqrt{(1 - u_a^2)(1 - u_b^2)}`$, and $`\kappa_1 + \kappa_2 \le 1`$ (so $z \ge 0$). Moreover,
   

$$
x^2 = \frac{1 - u_a u_b d_c - P}{2}, \qquad z = \frac{1 + u_a u_b d_c - P}{2}, \qquad x^2 + z = 1 - P, \qquad P := \sqrt{(1 - u_a^2)(1 - u_b^2)}. \tag{2.2}
$$

2. For every $f \in \big[1/4, \frac{9+4\sqrt{5}}{12+4\sqrt{5}}\big)$ ($\approx [0.25, 0.8588)$), setting
   

$$
c_X(f) := \frac{u^2 + 4uv - v^2}{16(u + v)} > 0, \qquad c_Y(f) := \frac{u + v}{16} > 0, \qquad K_0(f) := 8\sqrt{c_Y(f)}\Big(\sqrt{c_X(f) + c_Y(f)} - \sqrt{c_Y(f)}\Big) > 0,
$$

   we have
   

$$
s_1 \le a_f - K_0(f)\,x^2. \tag{2.3}
$$

**Proof.** *Part 1:* Since $`|v_1^*\rangle`$ includes the local unitary $`(-i\sigma_y)`$ on $B$, its qubit marginal is $`\sigma_y \omega_1^* \sigma_y = \frac{1}{2}(I_2 - \vec{v}_1\cdot\vec{\sigma})`$. The nonzero eigenvalues $`\kappa_1^2, \kappa_2^2`$ of $`K_1^\dagger K_1`$ equal those of $`\tau_1^T (\sigma_y \omega_1^* \sigma_y)^T`$, giving $`\kappa_1^2 + \kappa_2^2 = \operatorname{Tr}(\tau_1 \sigma_y \omega_1^* \sigma_y) = (1 - u_a u_b d_c)/2`$ and $`\kappa_1^2 \kappa_2^2 = \det(\tau_1)\det(\omega_1) = P^2/16`$. Cauchy–Schwarz gives $`(\kappa_1 + \kappa_2)^2 = \frac{1}{2}(1 - u_a u_b d_c + P) \le \frac{1}{2}(1 + u_a u_b + \sqrt{1-u_a^2}\sqrt{1-u_b^2}) \le 1`$. Solving for $`x^2 = (\kappa_1 - \kappa_2)^2`$ and $`z = 1 - (\kappa_1+\kappa_2)^2`$ gives (2.2).

*Part 2:* By $A \leftrightarrow B$ symmetry assume $`u_a \le u_b`$. By Uhlmann's theorem, $`s_1 \le F(W(f), \tau_1 \otimes \omega_1)`$. Rotating via $U \otimes U$ ($U \in \mathrm{SU}(2)$) sets $`\vec{v}_1 = (0, 0, u_b)`$ and $`(\vec{u}_1)_z = v_{zb} := u_a d_c`$; dephasing $`\tau_1`$ under $`e^{i\theta\sigma_z} \otimes e^{i\theta\sigma_z}`$ preserves $W(f)$ and $`\omega_1`$ and increases fidelity by concavity. Block-diagonal evaluation gives

$$
F(W(f), D(\tau_1)\otimes \omega_1) = u X_b + \frac{1}{2}\sqrt{(u+v)^2 Y_b^2 + (v-u)^2(1-X_b^2)},
$$

with $`X_b = \frac{1}{2}\big(\sqrt{(1+u_b)(1+v_{zb})} + \sqrt{(1-u_b)(1-v_{zb})}\big)`$ and $`Y_b = \frac{1}{2}\big(\sqrt{(1+u_b)(1-v_{zb})} + \sqrt{(1-u_b)(1+v_{zb})}\big)`$. Writing $`\delta_X := 1 - X_b^2`$, $`\delta_Y := 1 - Y_b^2`$, and applying $\sqrt{1+t} \le 1 + t/2$ gives

$$
F(W(f), D(\tau_1)\otimes \omega_1) \le a_f - 4 c_X(f)\delta_X - 4 c_Y(f)\delta_Y.
$$

Here $`c_X(f) > 0 \iff v/u < 2 + \sqrt{5} \iff f < \frac{9+4\sqrt{5}}{12+4\sqrt{5}}`$. Direct expansion yields $`\delta_X = x^2 - \Delta_b`$, $`\delta_Y = z - \Delta_b`$, with $`2\Delta_b = AC - AB \ge 0`$, where $`A := \sqrt{1-u_b^2}`$, $`B := \sqrt{1-u_a^2}`$, $`C := \sqrt{1-u_a^2 d_c^2}`$ satisfy $0 \le A \le B \le C \le 1$. The exact identity

$$
4(x^2 + z)\left(\frac{x^2 z}{x^2 + z} - \Delta_b\right) = (1 - AB)^2 - (1 - A^2)(1 - C^2) - 2(1 - AB)(AC - AB) = (C - A)^2 - A^2(C - B)^2 \ge 0
$$

implies $`\Delta_b \le \frac{x^2 z}{x^2 + z} \le s^2 x^2 + (1-s)^2 z`$ for any $s \in (0, 1)$. Choosing $`1 - s = \sqrt{c_Y/(c_X + c_Y)}`$ cancels the $z$-term and gives $`4 c_X \delta_X + 4 c_Y \delta_Y \ge K_0(f) x^2`$, proving (2.3). $\square$

### Lemma 2.1b (NEW — Marginal Bloch and Schmidt-Gap Bound)

For every $f \in [0, 1]$ and every purification of $W(f)$ with leading Schmidt probability $`p_1 = s_1^2 > 0`$,

$$
u_a \le \frac{1 - p_1}{p_1}, \qquad u_b \le \frac{1 - p_1}{p_1}, \qquad 0 \le x = \kappa_1 - \kappa_2 \le \min\!\left(1,\; \frac{1 - p_1}{p_1}\right). \tag{2.4}
$$

**Proof.** Since $`\operatorname{Tr}_{BB'}|\psi\rangle\langle\psi| \ge p_1 |u_1\rangle\langle u_1|`$, taking the partial trace over $A'$ and using $`\operatorname{Tr}_{B} W(f) = \frac{1}{2} I_2`$ gives $`p_1 \tau_1 \le \frac{1}{2} I_2`$. Comparing largest eigenvalues gives $`p_1 \frac{1 + u_a}{2} \le \frac{1}{2}`$, i.e., $`u_a \le \frac{1 - p_1}{p_1}`$. By $A \leftrightarrow B$ symmetry, $`u_b \le \frac{1 - p_1}{p_1}`$. Put $`u_{\max} := \min(1, (1 - p_1)/p_1)`$. Then $`1 - u_a^2 \ge 1 - u_{\max}^2 \ge 0`$ and $`1 - u_b^2 \ge 1 - u_{\max}^2 \ge 0`$, so $`P = \sqrt{(1-u_a^2)(1-u_b^2)} \ge 1 - u_{\max}^2`$. By (2.2) and $z \ge 0$,

$$
x^2 \le x^2 + z = 1 - P \le u_{\max}^2,
$$

yielding (2.4). $\square$

### Lemma 2.2 (Singlet Projection and Variance-Penalized Ky Fan Interlacing)

Let $`\hat{Z} := \frac{1}{\sqrt{2}} I_2 \otimes M_0`$, with singular values $`\sigma_1 \ge \sigma_2 \ge \sigma_3 \ge \cdots \ge 0`$ of $`M_0`$ ($`\sum_j \sigma_j^2 = 1`$). Set $`\rho := \sqrt{\sigma_1^2 + \sigma_2^2} \in [0, 1]`$, $\delta := 1 - \rho \in [0, 1]$, $`\sigma_1 = \rho\cos(\frac{\pi}{4} - \epsilon)`$, $`\sigma_2 = \rho\sin(\frac{\pi}{4} - \epsilon)`$ ($\epsilon \in [0, \pi/4]$). Put $`P_\perp := I - |u_1\rangle\langle u_1|`$, $`Q_\perp := I - |v_1^*\rangle\langle v_1^*|`$, $`\tilde{Z} := P_\perp \hat{Z} Q_\perp`$ with singular values $`\tilde{z}_1 \ge \tilde{z}_2 \ge \cdots \ge 0`$, and $`\eta := |\langle u_1|\hat{Z}|v_1^*\rangle|`$. Then:
1. $`\sqrt{f} \le s_1 \eta + \sum_{k \ge 1} s_{k+1} \tilde{z}_k`$.
2. $`\eta \le \frac{\kappa_1 \sigma_1 + \kappa_2 \sigma_2}{\sqrt{2}} \le \frac{\rho}{2}(\cos\epsilon + x\sin\epsilon)`$.
3. $`\|\tilde{Z}\|_F^2 \le 1 + \eta^2 - \sqrt{2}(\sigma_1 + \sigma_2)\eta + \sigma_1\sigma_2 = 1 - \frac{1}{2}\rho^2 + (\rho\cos\epsilon - \eta)^2 =: R^2`$.
4. $`\tilde{z}_1 \le \frac{\sigma_1}{\sqrt{2}}`$ and $`\tilde{z}_1 + \tilde{z}_2 \le \sqrt{2}\sigma_1 + \frac{\sigma_2}{\sqrt{2}} - \eta =: L_{12}`$.

**Proof.** (1) Follows from $`\langle \hat{Z}, X \rangle_F = \sqrt{f}`$, triangle, and von Neumann trace inequalities. (2) Follows from $`\langle u_1|\hat{Z}|v_1^*\rangle = \frac{1}{\sqrt{2}}\operatorname{Tr}(M_0 K_1)`$, von Neumann's trace inequality, and $`\kappa_1 + \kappa_2 \le 1`$. (3) Let $`M_0 = \sum_j \sigma_j |p_j\rangle\langle q_j|`$. Expanding $`\|\tilde{Z}\|_F^2 = 1 + \eta^2 - \frac{1}{2}\sum_j \sigma_j^2(x_j + y_j)`$ with $`x_j = \langle p_j|\rho_{A'}^{(1)}|p_j\rangle`$, $`y_j = \langle q_j|\rho_{B'}^{(1)}|q_j\rangle`$, Cauchy–Schwarz yields $`|\langle u_1|(I_2 \otimes |p_j\rangle\langle q_j|)|v_1^*\rangle| \le \sqrt{x_j y_j} =: w_j`$, so $`\sum_j \sigma_j w_j \ge \sqrt{2}\eta`$ and $`\frac{x_j+y_j}{2} \ge w_j`$. Since $`(\sigma_j - \sigma_1)(\sigma_j - \sigma_2) \ge 0`$ for every $j \ge 1$, summing gives $`\frac{1}{2}\sum_j \sigma_j^2(x_j+y_j) \ge \sum_j \sigma_j^2 w_j \ge (\sigma_1+\sigma_2)\sqrt{2}\eta - \sigma_1\sigma_2`$, which completes the square to $R^2$. (4) Since $\hat{Z}$ has singular values $`(\frac{\sigma_1}{\sqrt{2}}, \frac{\sigma_1}{\sqrt{2}}, \frac{\sigma_2}{\sqrt{2}}, \frac{\sigma_2}{\sqrt{2}}, \dots)`$, $`\tilde{z}_1 \le \frac{\sigma_1}{\sqrt{2}}`$. Compressing $\hat{Z}$ to $`\operatorname{span}(u_1, \tilde{u}_1, \tilde{u}_2)`$ and $`\operatorname{span}(v_1^*, \tilde{v}_1, \tilde{v}_2)`$, phase-rotating the first row so its diagonal entry equals $\eta$, and applying Ky Fan's trace-norm inequality gives $`\eta + \tilde{z}_1 + \tilde{z}_2 \le \sqrt{2}\sigma_1 + \frac{\sigma_2}{\sqrt{2}}`$. $\square$

### Lemma 2.3 (Arbitrary-Dimension Tail Majorization Split)

For any purification with $`p_1 > 1/2`$ and $`Q = \sum_{i \ge 4} p_i`$, one of three exhaustive cases holds:
- **Subcase 2a ($`Q > p_3`$ and $`p_2 \le \frac{1-p_1}{3}`$):** $`(p_1, \frac{1-p_1}{3}, \frac{1-p_1}{3}, \frac{1-p_1}{3}) \succ p`$. By Lemma 2.1, $`p_1 \le a_f^2`$, so $H(p) \ge C(f)$ (since $q \mapsto h(q) + 3h((1-q)/3)$ strictly decreases on $[1/4, 1]$).
- **Branch 1 ($`Q \le p_3`$):** Set $`\hat{s} := (s_1, s_2, s_3, \sqrt{Q})`$. Then $`\hat{s}_1 \ge \hat{s}_2 \ge \hat{s}_3 \ge \hat{s}_4 \ge 0`$, $`\|\hat{s}\|_2 = 1`$, $`\hat{s}_3 = s_3`$, $\hat{s}^2 \succ p$ (hence $H(p) \ge H(\hat{s}^2)$), and Cauchy–Schwarz on $k \ge 3$ gives $`\sqrt{f} \le \hat{s}_1 \eta + \hat{s}_2 w_1 + \hat{s}_3 w_2 + \hat{s}_4 w_3`$ with $`w_1 = \tilde{z}_1 \le \frac{\sigma_1}{\sqrt{2}}`$, $`w_1 + w_2 = \tilde{z}_1 + \tilde{z}_2 \le L_{12}`$, and $`w_1^2 + w_2^2 + w_3^2 = \|\tilde{Z}\|_F^2 \le R^2`$.
- **Branch 2 ($`Q > p_3`$ and $`p_2 > \frac{1-p_1}{3}`$):** Set $`\tilde{p}_3 := \frac{p_3+Q}{2} = \frac{1-p_1-p_2}{2}`$ and $`\hat{s} := (s_1, s_2, \sqrt{\tilde{p}_3}, \sqrt{\tilde{p}_3})`$. Then $`\hat{s}_1 \ge \hat{s}_2 > \hat{s}_3 = \hat{s}_4 > 0`$, $`\|\hat{s}\|_2 = 1`$, $`\hat{s}_3 > s_3`$, $\hat{s}^2 \succ p$ (hence $H(p) \ge H(\hat{s}^2)$), and Cauchy–Schwarz on $k \ge 2$ gives $`\sqrt{f} \le \hat{s}_1 \eta + \hat{s}_2 w_1 + \hat{s}_3(w_2 + w_3)`$ with $`w_1 = \tilde{z}_1 \le \frac{\sigma_1}{\sqrt{2}}`$ and $`w_1^2 + w_2^2 + w_3^2 \le R^2`$ (with $`w_2 = w_3 = \sqrt{(\|\tilde{Z}\|_F^2 - \tilde{z}_1^2)/2}`$).

In Theorem 2 we use the polynomial partial-sum relaxations $`W_{123} := \frac{3}{2} + (R^2 - \frac{3}{4}) \ge \sqrt{3} R`$, $`W_1^{(1)} := \frac{\sigma_1}{\sqrt{2}} + \frac{\delta}{2}`$, $`W_{12}^{(1)} := L_{12} + \delta`$, and $`W_1^{(2)} := \frac{\sigma_1}{\sqrt{2}}`$, $`W_{12}^{(2)} := \frac{1}{4} + \frac{1}{2} R^2 + W_1^{(2)} - \frac{1}{2}(W_1^{(2)})^2`$ (valid because $\sqrt{t/2} \le \frac{1}{4} + \frac{t}{2}$ for $t \ge 0$, and $s \mapsto s - s^2/2$ increases on $[0, 1]$). In Theorem 5 we retain the exact constraints $`w_1 \le \frac{\sigma_1}{\sqrt{2}}`$, $`w_1 + w_2 \le L_{12}`$, and $`w_1^2 + w_2^2 + w_3^2 \le R^2`$ directly via a Lagrangian Cauchy–Schwarz dual. $\square$

---

## 3. Proof of Theorem 5 (NEW): Exact 1-Variable Bell-Side Optimality on $[69/100, 1]$

For $f \in [29/40, 1]$, Theorem 5 was established in [`#5930`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5930) (whose $2\times 2$ compression bound $`\lambda_1 \le U_f(\sqrt{\lambda_3})`$ for all $`f \ge 1/4, \sqrt{\lambda_3} < \sqrt{a}`$, and $(2,3)$ construction for all $f \in (1/4, 1)$ with $w^2 \le a - (a-b)^2/a$, we invoke directly). Now fix $f \in [69/100, 29/40]$.

### Step 3.1. Achievability, Uniqueness, and Behavior of $`T_f(s)`$ on $[0, 1/5]$

Set $r := \sqrt{b/a}$ and $`x_r := r^2 = b/a`$. Across $f \in [69/100, 29/40]$, Suite 5A of `verify.py` (100 outward-rounded 50-digit interval slices) certifies:
1. $r \le 0.510396 < 0.521$, and for all $z = s/\sqrt{a} \in [0, r/8]$,
   

$$
\frac{w}{\sqrt{a}} = z + \frac{r^2}{1 - z} \le \frac{r}{8} + \frac{r^2}{1 - r/8} < r \le r\sqrt{2 - r^2},
$$

   so $w^2 \le a - (a-b)^2/a$ holds and the $(2, 3)$ construction of `#5588`/`#5930` achieves $`T_f(s)`$ for every $s \in [0, \sqrt{b}/8]$.
2. Set $`s_{\mathrm{cut}} := 1/5 = 0.20`$. Everywhere on $[69/100, 29/40]$, $1/5 < \sqrt{a}$, $`U_f(1/5) > 1 - U_f(1/5) - 1/25 > 1/25 > 0`$ (with margin $\ge 0.162541$), $H(L, 1-L) < 1$ (with margin $\ge 0.036651$), $`T_f(1/5) > H(L, 1-L)`$ (with margin $\ge 5.288659 \times 10^{-3}$), and $C(f) > H(L, 1-L)$ (with margin $\ge 6.811761 \times 10^{-2}$).
3. Put $`V(z) := (1 + x_r/(1-z))^2`$ and $`W(z) := 2(1+x_r) - V(z) - z^2`$, so $`T_f(\sqrt{a}z) = H(aV, aW, az^2)`$. Because $V(z) > W(z) > z^2 > 0$ on $(0, 1/(5\sqrt{a})]$ (since $`U_f(s)`$ increases and $`1 - U_f(s) - s^2`$ decreases in $s$), the scaled derivative
   

$$
D(z) := \frac{\ln 2}{2a}\frac{d}{dz}T_f(\sqrt{a}z) = z\ln\!\left(\frac{W}{z^2}\right) - \left(\frac{x_r}{(1-z)^2} + \frac{x_r^2}{(1-z)^3}\right)\ln\!\left(\frac{V}{W}\right)
$$

   is **strictly concave** on $(0, 1/(5\sqrt{a})]$: the first term has second derivative $2(\ln W)' + z(\ln W)'' - 2/z < 0$ (as $W' < 0, W'' < 0$), and the subtracted term is a product of two strictly positive, strictly increasing, strictly convex functions (using $`(\ln V)' = \frac{2x_r}{(1-z)(1-z+x_r)}`$, increasing for $z < 1$, and $-(\ln W)'' > 0$).
4. Since $`D(0^+) = -x_r(1+x_r)\ln(V(0)/W(0)) < 0`$ and Suite 5A certifies $D(r/8) \ge 0.108774 > 0$ throughout $[69/100, 29/40]$, $D$ has a **unique simple zero** $`z^*(f) \in (0, r/8)`$ with $`D'(z^*(f)) > 0`$, giving $`B(f) = T_f(s(f)) < T_f(0) = H(L, 1-L)`$ for $`s(f) = \sqrt{a}z^*(f)`$, and real analyticity of $B(f)$ on $(69/100, 29/40]$ by the implicit function theorem. Moreover, on $(r/8, 1/(5\sqrt{a})]$, $D$ changes sign at most once (from positive to negative), so
   

$$
\min_{s \in [0, 1/5]} T_f(s) = \min\big(B(f),\, T_f(1/5)\big) = B(f),
$$

   with strict inequality $`T_f(s) > B(f)`$ for all $s \in [0, 1/5] \setminus \{s(f)\}$ (since $`T_f(1/5) > H(L, 1-L) > B(f)`$).

Therefore, for any purification with $H(p) \le B(f)$ and $`s = \sqrt{p_3} \le 1/5`$: the $2\times 2$ compression bound $`p_1 \le U_f(s)`$ of `#5930` §2 together with $`p_1 + p_2 \le 1 - s^2`$ and $`U_f(s) > 1 - U_f(s) - s^2 > s^2`$ implies $`(U_f(s), 1 - U_f(s) - s^2, s^2) \succ p`$, so $`H(p) \ge T_f(s) \ge B(f)`$, with equality iff $s = s(f)$ and $`p = (U_f(s(f)), 1 - U_f(s(f)) - s(f)^2, s(f)^2, 0, \dots)`$ by strict Schur concavity.

### Step 3.2. Excluding $`s = \sqrt{p_3} \ge 1/5`$ via Lagrangian Duality and Exact Integer B&B

Assume for contradiction that a purification of $W(f)$ ($f \in [69/100, 29/40]$) satisfies $H(p) \le B(f)$ and $`s_3 = \sqrt{p_3} \ge 1/5`$. Because $B(f) < H(L, 1-L) < 1$ and $`h_2(3/5) > H(L, 1-L)`$ for all $f \in [69/100, 29/40]$ (Suite 5A), we have $`p_1 \ge 3/5 > 1/2`$, and hence $`3 p_3 \le 1 - p_1`$ gives $`p_3 \le 1/5`$, so $`s_3 \in [1/5, 0.45]`$ (as $\sqrt{1/5} < 0.4473 < 0.45$).

Apply Lemma 2.3:
- **Subcase 2a** gives $H(p) \ge C(f) > H(L, 1-L) > B(f)$, contradiction.
- **Branch 1 ($`Q \le p_3`$)** gives $`\hat{s} = (s_1, s_2, s_3, \sqrt{Q})`$ with $`\hat{s}_1 \ge \hat{s}_2 \ge \hat{s}_3 \ge \hat{s}_4 \ge 0`$, $`\|\hat{s}\|_2 = 1`$, $H(\hat{s}^2) \le B(f)$, $`\hat{s}_3 = s_3 \in [1/5, 0.45]`$, and $`\hat{s}_1^2 = p_1 \le \min(a_f^2, U_f(\hat{s}_3))`$.
- **Branch 2 ($`Q > p_3, p_2 > (1-p_1)/3`$)** gives $`\hat{s} = (s_1, s_2, \sqrt{\tilde{p}_3}, \sqrt{\tilde{p}_3})`$ with $`\hat{s}_1 \ge \hat{s}_2 > \hat{s}_3 = \hat{s}_4 > 0`$, $`\|\hat{s}\|_2 = 1`$, $H(\hat{s}^2) \le B(f)$, $`\hat{s}_3 \in (s_3, 0.45] \subset [1/5, 0.45]`$ (since $`2\hat{s}_3^2 \le 1 - \hat{s}_1^2 \le 2/5`$), and $`\hat{s}_1^2 = p_1 \le \min(a_f^2, U_f(s_3)) < \min(a_f^2, U_f(\hat{s}_3))`$ (since $`U_f`$ strictly increases on $[0, \sqrt{a})$ and $`\hat{s}_3 \le 0.45 < \sqrt{a}`$).

By Lemmas 2.1, 2.1b, and 2.2, there exist $(\rho, \epsilon, x, \eta)$ with $\rho \in [0, 1]$, $\epsilon \in [0, \pi/4]$,

$$
0 \le x \le x_{\mathrm{cap}}(f, p_1) := \min\!\left(1,\; \frac{1 - p_1}{p_1},\; \sqrt{\frac{a_f - \sqrt{p_1}}{K_0(f)}}\right), \qquad 0 \le \eta \le \eta_{\max}(\rho, \epsilon, x) := \frac{\rho}{2}(\cos\epsilon + x\sin\epsilon),
$$

and $`(w_1, w_2, w_3)`$ with $`w_1 \le \sigma_1/\sqrt{2}`$, $`w_1 + w_2 \le L_{12}`$ (in Branch 1), $`w_1^2 + w_2^2 + w_3^2 \le R^2 = 1 - \frac{1}{2}\rho^2 + (\rho\cos\epsilon - \eta)^2`$, such that

$$
\sqrt{f} \le \hat{s}_1 \eta + \hat{s}_2 w_1 + \hat{s}_3 w_2 + \hat{s}_4 w_3.
$$

**Lagrangian Cauchy–Schwarz dual.** For **any** choice of $\alpha, \beta \ge 0$ (taking $\beta = 0$ in Branch 2), plain 3D Cauchy–Schwarz gives

$$
\hat{s}_2 w_1 + \hat{s}_3 w_2 + \hat{s}_4 w_3 = \alpha w_1 + \beta(w_1 + w_2) + \big((\hat{s}_2 - \alpha - \beta)w_1 + (\hat{s}_3 - \beta)w_2 + \hat{s}_4 w_3\big)
$$

$$
\le \alpha\frac{\sigma_1}{\sqrt{2}} + \beta L_{12} + R(\rho, \epsilon, \eta)\, N_{\alpha,\beta}(\hat{s}), \qquad N_{\alpha,\beta}(\hat{s}) := \sqrt{(\hat{s}_2 - \alpha - \beta)^2 + (\hat{s}_3 - \beta)^2 + \hat{s}_4^2}. \tag{3.1}
$$

Let $`\Psi_{\alpha,\beta}(\hat{s}, \rho, \epsilon, x, \eta) := \hat{s}_1\eta + \alpha\frac{\sigma_1}{\sqrt{2}} + \beta L_{12} + R(\rho, \epsilon, \eta) N_{\alpha,\beta}(\hat{s})`$. We record three exact elementary facts:
1. **Exact monotonicity in $\eta$ and $x$:** Using $`\frac{\sigma_1}{\sqrt{2}} = \frac{\rho}{2}(\cos\epsilon + \sin\epsilon)`$ and $`L_{12} = \rho(\cos\epsilon + \frac{1}{2}\sin\epsilon) - \eta`$,
   

$$
\frac{\partial \Psi_{\alpha,\beta}}{\partial \eta} = \hat{s}_1 - \beta - N_{\alpha,\beta}\frac{\rho\cos\epsilon - \eta}{R(\rho, \epsilon, \eta)}.
$$

   Since $\eta \ge 0$, we have $\rho\cos\epsilon - \eta \le \rho\cos\epsilon$; whenever $\rho\cos\epsilon - \eta < 0$ the last term is positive, and when $\rho\cos\epsilon - \eta \ge 0$, monotonicity of $t \mapsto t/\sqrt{1 - \rho^2/2 + t^2}$ gives
   

$$
\frac{\rho\cos\epsilon - \eta}{R(\rho, \epsilon, \eta)} \le \frac{\rho\cos\epsilon}{\sqrt{1 - \frac{1}{2}\rho^2 + \rho^2\cos^2\epsilon}} \le \sqrt{\frac{2}{3}}.
$$

   Thus whenever $`\hat{s}_1 \ge \beta + \sqrt{2/3}\,N_{\alpha,\beta}`$ holds on a box (verified explicitly in code), $`\Psi_{\alpha,\beta}`$ is nondecreasing in $`\eta \in [0, \eta_{\max}(x)]`$, and by the chain rule ($`\eta_{\max}'(x) = \frac{\rho}{2}\sin\epsilon \ge 0`$) $`\Psi_{\alpha,\beta}(\cdot, \eta_{\max}(x))`$ is also nondecreasing in $`x \in [0, x_{\mathrm{cap}}(f, p_1)]`$, reducing $(\eta, x)$ to $`(\eta_{\max}(x_{\mathrm{cap}}), x_{\mathrm{cap}})`$ identically. (On any box where this check does not hold, the verifier drops the monotonicity claim and bounds $`\eta \in [0, \eta_{\max}]`$ and $`L_{12} \le \rho(\cos\epsilon + \frac{1}{2}\sin\epsilon)`$ and $R \le 1$ conservatively.)
2. **Exact monotonicity in $\rho$:** At $`\eta = \eta_{\max}(\rho, \epsilon, x)`$, $`R^2 = 1 - c_r \rho^2`$ with $`c_r := \frac{1}{2} - \frac{1}{4}(\cos\epsilon - x\sin\epsilon)^2 \in [\frac{1}{4}, \frac{1}{2}]`$, so $`R \ge \sqrt{1 - c_r}`$. Thus
   

$$
\frac{\partial \Psi_{\alpha,\beta}}{\partial \rho} = \left[\hat{s}_1\frac{\cos\epsilon + x\sin\epsilon}{2} + \alpha\frac{\cos\epsilon + \sin\epsilon}{2} + \beta\left(\cos\epsilon + \frac{1-x}{2}\sin\epsilon\right)\right] - N_{\alpha,\beta}\frac{c_r \rho}{R}.
$$

   Whenever the lower bound on the bracketed positive term dominates the upper bound on $`N_{\alpha,\beta} c_r / \sqrt{1 - c_r}`$ (verified explicitly in code), $\rho = 1$ maximizes $`\Psi_{\alpha,\beta}`$; otherwise $\rho \in [0, 1]$ is split into $[0, 0.85], [0.85, 0.96], [0.96, 1]$.
3. **Exact box majorization entropy lower bound:** On any box $`p_1 \in [p_{1,l}, p_{1,h}]`$, $`p_3 \in [p_{3,l}, p_{3,h}]`$, $`p_4 \in [p_{4,l}, p_{4,h}]`$ (after clamping $`p_{3,l} \leftarrow \max(p_{3,l}, p_{4,l})`$ and setting $`p_4 = p_3`$ in Branch 2), put $`p_1^* := \min(p_{1,h}, 1 - 2 p_{3,l} - p_{4,l})`$ and $`p_2^* := 1 - p_1^* - p_{3,l} - p_{4,l}`$ (replacing both by $`(1 - p_{3,l} - p_{4,l})/2`$ if $`p_1^* < p_2^*`$). Then $`(p_1^*, p_2^*, p_{3,l}, p_{4,l})`$ is ordered, sums to $1$, and majorizes every feasible $`(p_1, p_2, p_3, p_4)`$ in the box (since $`p_1 \le 1 - p_2 - p_3 - p_4 \le 1 - 2 p_{3,l} - p_{4,l}`$, $`p_1 + p_2 = 1 - p_3 - p_4 \le 1 - p_{3,l} - p_{4,l}`$, and $`p_1 + p_2 + p_3 = 1 - p_4 \le 1 - p_{4,l}`$). By Schur-concavity of $H$, $`H(p) \ge H(p_1^*, p_2^*, p_{3,l}, p_{4,l})`$ with zero rounding loss.

**Exact integer outward-rounded certificate (`verify.py`, Suite 5B).** Partition $[69/100, 29/40] = [1380/2000, 1450/2000]$ into 14 subintervals $`[f_{\mathrm{lo}}, f_{\mathrm{hi}}]`$. On each slice:
- An explicit rational sample $`s_{\mathrm{samp}} \in [0, \sqrt{b(f_{\mathrm{hi}})}/8]`$ provides the rigorous upper bound $`B(f) \le T_f(s_{\mathrm{samp}}) \le T_{f_{\mathrm{hi}}}(s_{\mathrm{samp}})`$ (since $`\sqrt{U_f(s)} = \frac{1/2 - s\sqrt{a}}{\sqrt{a}-s}`$ strictly decreases in $\sqrt{a}$, so $`U_f(s)`$ strictly decreases and $`T_f(s)`$ strictly increases in $f$ for $`U_f(s) > 1 - U_f(s) - s^2`$).
- Substituting $t := \tan(\epsilon/2) \in [0, 5/12]$ (note $(1+5/12)^2 = 289/144 > 2$, so $5/12 > \tan(\pi/8)$ covers all $\epsilon \in [0, \pi/4]$) gives rational Weierstrass bounds $\cos\epsilon = \frac{1-t^2}{1+t^2}$ and $\sin\epsilon = \frac{2t}{1+t^2}$ with ULP-exact integer denominators (handling the slight overhang $\cos\epsilon - x\sin\epsilon \in [-0.006, 1]$ at $t = 5/12$ via $`|d| \le \max(|d_{\mathrm{raw,hi}}|, |d_{\mathrm{raw,lo}}|)`$).
- All arithmetic inside the B&B loop runs in **exact arbitrary-precision Python integers at scale $S = 10^{15}$** using `//`, exact ceiling division `-((-a)//b)`, `math.isqrt` / `isqrt(a-1)+1`, and an exact `atanh`-series upper bound on $\ln(p/S)$ (rescaling $y = (p/S)2^k \in [2/3, 4/3]$ so $|z| = |(y-1)/(y+1)| \le 1/5$, 10 terms $j = 0, \dots, 9$ with tail $< \frac{2}{21 \cdot \frac{24}{25} \cdot 5^{21}} < 2.1 \times 10^{-16} < 1/S$, independently cross-checked on 1,003 points against 50-digit `Decimal` intervals in Suite 5A).

All 14 slices terminate with **zero surviving boxes** across **$821{,}088$ certified nodes** (19.64s wall time, worst leaf upper bound $\le -10^{-15} < 0$), proving $H(p) > B(f)$ for every purification with $`s_3 \ge 1/5`$.

### Step 3.3. Minimal Ancillary Dimensions and Narrowed Fourth Transition

Since every optimizer on $[69/100, 1)$ satisfies $s = s(f) \in (0, \sqrt{b}/8)$, saturates $`\lambda_1 \le U_f(s(f))`$, and obeys $w^2 \le b < a - (a-b)^2/a$, the exact argument of `#5930` §7 applies verbatim to prove that ancillary dimensions $(2, 3)$ or $(3, 2)$ are achievable and $(2, 2)$ is impossible throughout $[69/100, 1)$.

Finally, at the test point $`f_* = 0.68070326288`$ and $`t_* = 0.386427312`$ of `#5930`, Suite 5C independently certifies via 50-digit outward-rounded intervals that $`s(f_*) \in (0.02050567305675, 0.02050567305677)`$ and

$$
(\ln 2)\big(B(f_*) - J(f_*, t_*)\big) \ge 3.955222 \times 10^{-12} > 3 \times 10^{-12},
$$

where $J(f, t)$ is the entropy (in bits) of the Regime IIIb trial family (Section 6). Thus $`F(f_*) \le J(f_*, t_*) < B(f_*)`$. Since $F = B$ on $(69/100, 1)$ with $B$ real analytic on $(0.68, 1)$, and $F$ is continuous on $(0, 1)$ (`#5930`, `transitions.md` §1), the identity theorem implies $F$ cannot be real analytic everywhere on $(0.68070326288, 69/100)$. This narrows the fourth-transition bracket from $(0.68070326288, 29/40)$ (`#5930`, width $0.044297$) to $(0.68070326288, 69/100)$ (width $0.009297$, a **$79.01\%$** reduction). $\square$

---

## 4. Proof of Theorem 1: Sharp Lower Extension to $`[f_{\mathrm{low}}, 1/4]`$

By [4, Lemma IV.1], any purification of $W(f)$ ($f \in [0, 1/4]$) with $`p_1 > 1/2`$ obeys $`\sqrt{p_1} - \sqrt{p_2} - \sqrt{p_3} - \sqrt{Q} \le 2\sqrt{f} =: c`$ (while $`p_1 \le 1/2`$ implies $H(p) \ge 1$). For $`c \in [c_{\mathrm{low}}, 1)`$, since $`C(f_{\mathrm{low}}) = 0.9011236323\ldots < 1`$, any global minimizer $`s = (s_1, s_2, s_3, s_4)`$ of

$$
m(c) := \min\left\{ H(s_1^2, s_2^2, s_3^2, s_4^2) \;:\; s_1 \ge s_2 \ge s_3 \ge s_4 \ge 0,\; \sum_{i=1}^4 s_i^2 = 1,\; s_1 - s_2 - s_3 - s_4 \le c \right\}
$$

satisfies $H(s^2) \le C(f) < 1$, forcing $`s_1^2 > 1/2 > s_2^2`$ (hence $`s_1 > s_2`$). Thus the constraint is active ($`s_1 - s_2 - s_3 - s_4 = c`$; otherwise transferring $\delta > 0$ from a positive $`s_j^2`$, $j \ge 2$, to $`s_1^2`$ strictly decreases $H$), and $`s_4 > 0`$ (otherwise perturbing $`s_4(\epsilon) = \epsilon > 0`$ and adjusting $`(s_1, s_2)`$ gives $`\frac{d}{d\epsilon}\big|_{0^+} H_{\mathrm{nats}} = -\frac{4 s_1 s_2}{s_1 + s_2}\ln(s_1/s_2) < 0`$).

The KKT stationarity equations give $`\psi(s_1) = \nu`$ and $`\psi(s_j) = -\nu`$ ($j = 2, 3, 4$) for the strictly convex function $\psi(x) = 4x\ln x + (2 - 2\lambda)x$ ($\psi''(x) = 4/x > 0$). Thus $\psi(x) = -\nu$ has at most two positive roots, limiting unequal-tail stationary points to Cases $(1,1,2)$ and $(1,2,1)$, both obeying (with $u = a/d > t = b/d > 1$):

$$
\frac{u \ln u}{u + 1} = \frac{t \ln t}{t - 1}, \qquad c_{121}(t) := \frac{u - 2t - 1}{\sqrt{u^2 + 2t^2 + 1}}, \qquad c_{112}(t) := \frac{u - t - 2}{\sqrt{u^2 + t^2 + 2}}.
$$

Setting $`D(t) := H_{112}(t) - C(c_{112}(t)^2/4)`$, the Envelope Theorem gives $`D'(t) = -\frac{c_{112}'(t)}{\ln 2}\big(\nu_{112}(t) - \nu_{\mathrm{can}}(c_{112}(t))\big)`$. Suite 2 of `verify.py` (50-digit outward-rounded intervals + elementary tail bounds) certifies:
- **Case $(1, 2, 1)$:** $`c_{121}(t) \le 0.166922 < c_{\mathrm{low}}`$ on $(1, 6]$ (120 slices) and $`c_{121}(t) < 0 < c_{\mathrm{low}}`$ on $[6, \infty)$ (margin $\ge 0.151585$).
- **Case $(1, 1, 2)$:**
  - Zone 1 ($t \in (1, 1.90]$): $`c_{112}(t) \le 0.212131 < c_{\mathrm{low}}`$ (60 slices);
  - Zone 2 ($t \in [1.90, 4.95]$): $D(t) \ge 1.344247 \times 10^{-4} > 0$ (80 MVT IV boxes);
  - Zone 3 ($t \in [4.95, 5.10]$): $`c_{112}'(t) \le -0.005739 < 0`$ and $D'(t) \le -0.002091 < 0$ (15 slices), with $D(4.95) > 0 > D(5.10)$, establishing a **unique root** $`t_{\mathrm{low}} = 5.0162834145749043\ldots`$ of $D(t) = 0$ on **$[1.90, 5.10]$** (uniqueness is asserted strictly on $[1.90, 5.10]$; outside this interval Zones 1, 4, and 5 exclude $`c_{112}(t) \ge c_{\mathrm{low}}`$ directly);
  - Zone 4 ($t \in [5.10, 30]$): $`c_{112}(t) \le 0.214088 < c_{\mathrm{low}}`$ (150 slices);
  - Zone 5 ($t \in [30, \infty)$): for $`c_0 = 214/1000 < c_{\mathrm{low}}`$, the slope bound $\ge 1.361508 > 1.32$ and tail margin $\ge 0.069738 > 0$ certify $`c_{112}(t) < c_0 < c_{\mathrm{low}}`$.

Hence $F(f) = C(f)$ on $`[f_{\mathrm{low}}, 1/4]`$. Intersecting with the nonadditivity threshold $`f_* = 0.017085955590703439\ldots`$ of [4, Prop. III.1] expands the proved nonadditivity interval $`[1/64, f_*)`$ by $3.808522\times$ ($3.81\times$). $\square$

---

## 5. Proof of Theorem 2: Canonical Optimality on $[1/4, 2/5]$ (Revised Generalized Lemma IV.2)

Fix $f \in (1/4, 2/5]$ (at $f = 1/4$, $F(1/4) = 0 = C(1/4)$). If $`p_1 \le 1/2`$, then $H(p) \ge 1 > C(2/5) = 0.213325\ldots \ge C(f)$. Assume $`p_1 > 1/2`$. Applying Lemma 2.3: Subcase 2a gives $H(p) \ge C(f)$ immediately; in Branches 1 and 2 we obtain the ordered unit 4-vector $\hat{s}$ with $H(p) \ge H(\hat{s}^2)$ and partial-sum bounds $`(W_1, W_{12}, W_{123})`$.

### Lemma 2.4 ($\mu$-Uhlmann Dual + Exact Rational Bernstein–SOS Certificate)

Set $\gamma := 2/25$, $\kappa := 2/5$, $`\lambda(f) := 2\gamma + 2\kappa b_f > 0`$, and $`\mu(f) := 1 + \gamma - \kappa(a_f - b_f) > 0`$. In both Branch 1 and Branch 2 on $f \in [1/4, 2/5]$,

$$
\hat{s}_1 - \gamma(\hat{s}_2 + \hat{s}_3 + \hat{s}_4) \le a_f - 3\gamma b_f. \tag{5.1}
$$

**Proof.** Using $`(a_f - 3\gamma b_f) + \lambda\sqrt{f} = \mu a_f + \kappa`$, Lemma 2.3, Abel summation $`\sum_{j=1}^3 w_j \hat{s}_{j+1} \le \sum_{j=1}^3 w_{\mathrm{eff},j} \hat{s}_{j+1}`$, plain 4-term Cauchy–Schwarz, $\sqrt{\kappa^2 + \Delta} \le \kappa + \Delta/(2\kappa)$, and Lemma 2.1 reduces (5.1) to

$$
-C_1(f) x^2 + \Delta\eta + \beta(f)\Delta R^2 + C_3(f)\big((\Delta\eta)^2 + d_1^2 + d_2^2 + d_3^2\big) \le 0, \tag{5.2}
$$

where $`\beta = b_f/a_f`$, $`C_1 = \mu K_0 / (\lambda a_f)`$, $`C_3 = \lambda / (2\kappa a_f)`$, $\Delta\eta = \eta - 1/2$, $\Delta R^2 = R^2 - 3/4$, and $`(d_1, d_2, d_3) = w_{\mathrm{eff}} - (1/2, 1/2, 1/2)`$. Split into Mode A ($\eta > \frac{\rho}{2}\cos\epsilon$, setting $\eta = \frac{\rho}{2}(\cos\epsilon + \tilde{x}\sin\epsilon)$ with $0 < \tilde{x} \le x \le 1$) and Mode B ($0 \le \eta \le \frac{\rho}{2}\cos\epsilon$, setting $\eta = \frac{\rho}{2}(1-\alpha)\cos\epsilon$ with $\alpha \in [0, 1]$ and dropping $`-C_1 x^2 \le 0`$). Across 1,000 outward-rounded 50-digit interval slices on $[1/4, 2/5]$ (Suite 3A), $\beta \in [0, 47/500]$, $`C_1 \ge \ell_1(\beta)`$ (margin $\ge 4.026853 \times 10^{-3}$), and $`C_3 \le \ell_3(\beta)`$ (margin $\ge 3.044684 \times 10^{-3}$), where $`\ell_1, \ell_3`$ are the affine interpolants between $(0, \frac{4}{5}, \frac{21}{100})$ and $(\frac{47}{500}, \frac{57}{100}, \frac{3}{10})$. By affinity in $\beta$, (5.2) reduces to these two rational endpoints. Applying the exact rational Weierstrass substitution $t = \frac{5}{12} u$ ($u \in [0, 1]$, covering $\epsilon \in [0, \pi/4]$ since $(1+5/12)^2 = 289/144 > 2$), clearing $D(u)^4 = (1+t^2)^4$, and adding the manifestly nonnegative square $`\alpha_e(\tilde{x} - \lambda_s u)^2 D(u)^2`$ in Mode A ($`\alpha_e = \frac{3}{5}`$ at Endpoint 0, $\frac{11}{20}$ at Endpoint 1, $`\lambda_s = \frac{(1-\beta)t_{\max}}{2\alpha_e}`$) yields 8 exact polynomials in $\mathbb{Q}[d, u, \tilde{x}]$ of multi-degree $(4, 8, 4)$ ($8 \times 225 = 1{,}800$ exact rational Bernstein coefficients). Suite 3B verifies in pure `fractions.Fraction` arithmetic that **all 1,800 coefficients are $\le 0$** (zero positive coefficients, maximum $= 0$ at $(0,0,0)$), proving (5.2) and hence (5.1). $\square$

### Lemma 2.5 (Generalized Lemma IV.2 for $\gamma = 2/25$ — Corrected Ordering)

For $\gamma = 2/25$ and every $`c \in [a_{2/5} - 3\gamma b_{2/5}, 1]`$ (with $`a_{2/5} - 3\gamma b_{2/5} = 0.9648191269\ldots`$), every ordered unit vector $`\hat{s} = (\hat{s}_1, \hat{s}_2, \hat{s}_3, \hat{s}_4)`$ ($`\hat{s}_1 \ge \hat{s}_2 \ge \hat{s}_3 \ge \hat{s}_4 \ge 0`$, $`\|\hat{s}\|_2 = 1`$) satisfying $`\hat{s}_1 - \gamma(\hat{s}_2 + \hat{s}_3 + \hat{s}_4) \le c`$ satisfies

$$
H(\hat{s}_1^2, \hat{s}_2^2, \hat{s}_3^2, \hat{s}_4^2) \ge H(a^2, b^2, b^2, b^2),
$$

where $a > b \ge 0$ solve $a^2 + 3b^2 = 1$ and $a - 3\gamma b = c$.

**Proof.** For $c = 1$ ($f = 1/4$), $(1, 0, 0, 0)$ attains $0$. Assume $c < 1$, and let $\hat{s}$ be a global minimizer of $H(\hat{s}^2)$ over the compact feasible set. Because $(a, b, b, b)$ is feasible and $`c \ge a_{2/5} - 3\gamma b_{2/5}`$ implies $H(a^2, b^2, b^2, b^2) \le C(2/5) = 0.213325\ldots < 1$ (verified in Suite 3C), we have

$$
H(\hat{s}^2) \le C(2/5) < 1,
$$

which forces **$`\hat{s}_1^2 > 1/2 > \hat{s}_2^2`$** (and hence $`\hat{s}_1 > \hat{s}_2`$). *Only now* do we prove the constraint is active: if $`\hat{s}_1 - \gamma(\hat{s}_2 + \hat{s}_3 + \hat{s}_4) < c`$, then since $c < 1$ we have $`\hat{s}_1 < 1`$, so $`\hat{s}_2 > 0`$; transferring sufficiently small probability $\delta > 0$ from $`\hat{s}_2^2`$ to $`\hat{s}_1^2`$ preserves feasibility and ordering and strictly decreases $H$ (since $`\hat{s}_1^2 > \hat{s}_2^2`$), contradicting minimality. Therefore the constraint is active:

$$
\hat{s}_1 - \gamma(\hat{s}_2 + \hat{s}_3 + \hat{s}_4) = c,
$$

which in particular yields $`\hat{s}_1 = c + \gamma(\hat{s}_2 + \hat{s}_3 + \hat{s}_4) \ge c`$.

If $`\hat{s}_4 = 0`$, perturbing $`\hat{s}_4(\epsilon) = \epsilon > 0`$ while maintaining both constraints gives $`\hat{s}_1'(0) = \frac{\gamma\hat{s}_2}{\gamma\hat{s}_1 + \hat{s}_2}`$, $`\hat{s}_2'(0) = -\frac{\gamma\hat{s}_1}{\gamma\hat{s}_1 + \hat{s}_2}`$, and $`\frac{d}{d\epsilon}\big|_{0^+} H_{\mathrm{nats}} = -\frac{4\gamma\hat{s}_1\hat{s}_2}{\gamma\hat{s}_1 + \hat{s}_2}\ln(\hat{s}_1/\hat{s}_2) < 0`$, contradiction. Hence $`\hat{s}_1 > \hat{s}_2 \ge \hat{s}_3 \ge \hat{s}_4 > 0`$. By KKT stationarity and strict convexity of $\psi(x) = 4x\ln x + (2 - 2\lambda)x$, any unequal-tail stationary point is of type $(1,1,2)$ or $(1,2,1)$ and obeys $\frac{\gamma u\ln u}{\gamma u + 1} = \frac{t\ln t}{t - 1}$ ($u = a/d > t = b/d > 1$), with $`c_{121,\gamma}(t) < c_{112,\gamma}(t) := \frac{u - \gamma(t+2)}{\sqrt{u^2 + t^2 + 2}}`$. Putting $`c_0 := 964/1000 < a_{2/5} - 3\gamma b_{2/5}`$, Suite 3C certifies $`\frac{\gamma U_0(t)\ln U_0(t)}{\gamma U_0(t) + 1} - \frac{t\ln t}{t - 1} \ge 2.422453 \times 10^{-2} > 0`$ on $(1, 10]$ (400 IV slices) and tail margin $\ge 0.542372 > 0$ on $[10, \infty)$, proving $`c_{112,\gamma}(t) < c_0 < c`$ for all $t > 1$. Thus no unequal-tail stationary point exists, and $H(\hat{s}^2) \ge H(a^2, b^2, b^2, b^2)$. $\square$

Since $`a_f - 3\gamma b_f = \frac{19}{50}\sqrt{f} + \frac{27}{50}\sqrt{3(1-f)}`$ strictly decreases on $[1/4, 2/5]$, Lemmas 2.3, 2.4, and 2.5 yield $F(f) = C(f)$ throughout $[1/4, 2/5]$. $\square$

> **Remark (Observed Barriers to Extending Canonical Optimality Past $2/5$).** We also investigated extending Theorem 2 toward $`f_2 = 0.598831\ldots`$ via three approaches: (i) the linear $\gamma$-dual (Eq. 5.2) with $z$ retained, exact Uhlmann fidelity, and non-linearized 4D Cauchy–Schwarz becomes positive past $f \approx 0.43$–$0.44$ (and Generalized Lemma IV.2 itself requires $\gamma \ge 0.20$ at $f = 0.50$, $\gamma \ge 0.50$ at $f = 0.59825$); (ii) local 2nd-order expansion of Lemmas 2.1–2.3 around $`(a_f, b_f, b_f, b_f)`$ develops a positive $(x, \epsilon)$ cross-term $`\frac{1}{2}(a_f - b_f)x\epsilon`$ giving positive `slack/t^2` by $f = 0.430$ with $`K_0 x^2`$ and by $f = 0.445$ with $z$-retained $`4 c_X x^2`$ (while remaining $\le 0$ at $f = 0.440$ with $`4 c_X x^2`$); and (iii) combining Lemmas 2.1, 2.1b, 2.2, 2.3 with `#5930`'s $`U_f(s_3)`$ eliminates all far-from-canonical points up to $f \approx 0.48$, but does not remove the local $(x, \epsilon)$ cross-term around canonical above $f \approx 0.440$. Pushing canonical optimality cleanly to $`f_2`$ therefore appears to require a coupling constraint between the singlet matrix $`M_0`$ and the triplet matrices $`(M_x, M_y, M_z)`$.

---

## 6. Proof of Theorems 3 and 4: Achievable Families, Rank-2 Bounds, Bifurcation $`f_2`$, and Transitions

Four explicit $\mathrm{U}(1)$-covariant orthonormal 4-tuples $`(M_0, M_x, M_y, M_z)`$ in (2.1) ($`M_\pm = M_x \pm i M_y`$) give the upper bounds (verified via direct partial trace $`\operatorname{Tr}_{A'B'}|\psi\rangle\langle\psi| = W(f)`$ to $2.22 \times 10^{-16}$ in Suite 4A–4B):

1. **Regime I — 2-parameter $(2, 3)$ family (`Type I`):**
   

$$
M_0 = \begin{pmatrix} \cos\theta & 0 & 0 \\ 0 & \sin\theta & 0 \end{pmatrix}, \quad M_z = \begin{pmatrix} -\sin\theta & 0 & 0 \\ 0 & \cos\theta & 0 \end{pmatrix}, \quad M_+ = \begin{pmatrix} 0 & 0 & 0 \\ \sqrt{2} & 0 & 0 \end{pmatrix}, \quad M_- = \begin{pmatrix} 0 & \sqrt{2}\cos\phi & 0 \\ 0 & 0 & \sqrt{2}\sin\phi \end{pmatrix}.
$$

   Its spectrum comprises $`p_a = \frac{1}{2}(v\cos\theta - u\sin\theta)^2`$, $`p_b = \frac{1}{2}(v\sin\theta - u\cos\theta)^2 + u^2\sin^2\phi`$, and the squared singular values of $\big(\begin{smallmatrix}(v\cos\theta+u\sin\theta)/\sqrt{2} & -u\cos\phi \\ -u & (v\sin\theta+u\cos\theta)/\sqrt{2}\end{smallmatrix}\big)$. Setting $\tan\theta = v/u$ and $\cos\phi = v/u$ on $(0, 1/4)$ gives $`p_a = 0`$ and zero determinant, proving $`F(f) \le h_2\!\big(\frac{1+8f}{2(1+2f)}\big) < 1`$ for all $f \in (0, 1/4)$ (in particular $`F(0.004) \le h_2(1.032/2.016) = 0.999591034189\ldots < 1`$).

2. **Regime II/IIIa — Canonical ($\phi = 0, \theta = \pi/4$):** Recovers $C(f)$.

3. **Regime IIIb — 1-parameter $(2, 2)$ family ($\epsilon \in [0, \pi/4]$, $\theta = \pi/4 - \epsilon$):**
   

$$
M_0 = \operatorname{diag}(\cos\theta, \sin\theta), \quad M_z = \operatorname{diag}(\sin\theta, -\cos\theta), \quad M_x = \sigma_x/\sqrt{2}, \quad M_y = \sigma_y/\sqrt{2},
$$

   with Schmidt amplitudes $`s_{1,3}(\epsilon) = \frac{v+u}{2}\cos\epsilon \pm \sqrt{u^2 + \frac{(v-u)^2}{4}\sin^2\epsilon}`$ and $`s_{2,4}(\epsilon) = \frac{(v-u)\cos\epsilon \pm (v+u)\sin\epsilon}{2}`$. Writing $r := v/u = \sqrt{3f/(1-f)} > 1$ for $f \in (1/4, 1)$, Taylor expansion gives $`H_{\mathrm{nats}}''(0) = 2u^2 \varphi(r)`$, where $\varphi(r) = \frac{(r+3)(1+4r-r^2)}{4}\ln\!\big(\frac{r+3}{r-1}\big) - (r+1)^2$. Differentiating gives
   

$$
\varphi'(r) = \frac{13 + 2r - 3r^2}{4}\ln\!\left(\frac{r+3}{r-1}\right) - \frac{1 + 4r - r^2}{r - 1} - 2(r + 1).
$$

   Suite 4C certifies $\varphi(r) \ge 0.947296 > 0$ on $[1.01, 2]$ (and analytically on $(1, 1.01]$, $\varphi > 4\ln 400 - 4.05 > 19$), $\varphi'(r) \le -8.876079 < -8.876 < 0$ on $[2, 4.25]$ (using the corrected coefficient $(13 + 2r - 3r^2)/4$, matching `IV(13)` in `verify.py`), and $\varphi(r) < 0$ trivially for $r \ge 2 + \sqrt{5} \approx 4.2361$. Hence $\varphi$ has a unique root $`r_2 = 2.116162863259898034954321502266\ldots`$ on $(1, \infty)$ ($`f_2 = \frac{r_2^2}{3+r_2^2} = 0.598831007668955240330326849600\ldots`$), and $F(f) < C(f)$ strictly for all $`f \in (f_2, 1)`$.

4. **Regime IV — 1-parameter $(2, 3)$ family (`Type IV`):** With $s = \sqrt{2f}|\sin\theta| \in [0, \sqrt{2f(1-f)/(1+2f)}]$, the exact rank-3 spectrum is $`p_b(s) = \frac{1+2f}{6} - s^2`$ and the eigenvalues of $\big(\begin{smallmatrix}1/2 & u(\sqrt{(1+2f)/6}+s) \\ u(\sqrt{(1+2f)/6}+s) & (1-f)/3 + s^2\end{smallmatrix}\big)$. Setting $s = \frac{(1-f)/3}{\sqrt{(1+2f)/6}}$ on $(1/4, 1)$ gives the exact rank-2 bound $`F(f) \le h_2\!\big(\frac{3}{2(1+2f)}\big) < 1`$ (matching `#5930` §3).

5. **Non-analytic transitions (Theorem 3):**
   - At $f = 1/4$: Theorems 1 and 2 give $F(f) = C(f)$ on $`[f_{\mathrm{low}}, 2/5]`$, and expanding $`t_f = \frac{4}{9}(f - \frac{1}{4})^2 + O((f - \frac{1}{4})^3)`$ gives $F'(1/4) = 0$ and $F''(f) \to +\infty$ logarithmically.
   - Real analyticity holds on $`(f_{\mathrm{low}}, 1/4) \cup (1/4, 2/5)`$ (Theorems 1–2) and on $(69/100, 1)$ (Theorem 5).
   - Putting $`f_0 = 542736130/10^{11}`$, Suite 4C certifies $`(\ln 2)\big[C(f_0) - h_2\!\big(\frac{1+8f_0}{2(1+2f_0)}\big)\big] \ge 1.082455 \times 10^{-10} > 10^{-12}`$. By the real-analytic identity theorem and Theorem 1, $`f_{\mathrm{tr},1} := \inf\{f' \in (0, 1/4) : F = C \text{ on } [f', 1/4]\} \in [0.00542736130, f_{\mathrm{low}}]`$ is a non-analytic transition (independent of the numerical Type I crossover $`f_1 \approx 0.005428015`$). Symmetrically, Theorem 2 and Theorem 4(2) yield a transition $`f_{\mathrm{tr},2} \in [2/5, f_2]`$, and Theorem 5 narrows the fourth transition to $(0.68070326288, 69/100)$. $\square$

---

## References

1. B. M. Terhal, M. Horodecki, D. W. Leung, and D. P. DiVincenzo, *The entanglement of purification*, J. Math. Phys. **43**, 4286–4298 (2002), `arXiv:quant-ph/0202044v3`.
2. M. Christandl and A. Winter, *Uncertainty, monogamy, and locking of quantum correlations*, IEEE Trans. Inf. Theory **51**(9), 3159–3165 (2005), `arXiv:quant-ph/0501090v2`.
3. J. Chen and A. Winter, *Non-additivity of the entanglement of purification (beyond reasonable doubt)*, `arXiv:1206.1307v1` (2012).
4. Z. Baghali Khanian and A. Negari, *Entanglement of purification for Werner states: canonical purification and nonadditivity*, `arXiv:2610.03630v1` (2026).
5. Physics Commons `PC-90670` problem statement: [`#5032`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5032).
6. Prior accepted submissions on `PC-90670`: [`#5588`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5588) (Qian, asymptotic Bell-side correction), [`#5605`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5605) (Qian, canonical optimality on $`[f_{\mathrm{low}}, 2/5]`$ and $`f_2`$), and [`#5930`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5930) (exactness on $[29/40, 1]$ and $`(0, f_0)`$, fourth transition in $(0.68070326288, 29/40)$, finiteness of transitions).
