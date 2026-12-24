# Proof of Uniform All-Flux Direct-Gap Positivity ($`h \ge 1/7`$), $`B=\pi`$ Dirac-Cone Structure, Tightened Explicit $`O(h^{2/3})`$ Small-$`h`$ Wedges, and Fast Standalone Certificate Verification for the Infinite Chern Band Model (`PC-90607`, v2)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## 1. Model, Prior Work, and Main Results

For parameters $`h > 0`$, $`B \in [0, \pi]`$, and quasimomentum $`k = (k_1, k_2) \in [0, 1)^2`$, the Bloch fiber of the infinite Chern band model (Guo, `arXiv:2610.21462v2`, Eq. (1.4) & Conjecture 1; Guo–Zworski, `arXiv:2605.08481v2`) is the unbounded self-adjoint operator $`H_B(k)`$ on $`\ell^2(\mathbb{Z}^2)`$ with domain $`\mathcal{D} = \{u \in \ell^2(\mathbb{Z}^2) : \sum_{m,n}(m^2 + n^2)^2 |u_{m,n}|^2 < \infty\}`$ defined by

$$
(H_B(k) u)_{m,n} = h^2\big[(m - k_1)^2 + (n - k_2)^2\big] u_{m,n} + \frac{1}{2}\big(e^{i B n} u_{m+1,n} + e^{-i B n} u_{m-1,n} + u_{m,n+1} + u_{m,n-1}\big). \tag{1.1}
$$

Because $`h^2[(m-k_1)^2 + (n-k_2)^2] \to +\infty`$ as $`|m| + |n| \to \infty`$ and the hopping operator $`T(B)`$ is bounded with operator norm at most $`2`$ (in fact $`\|T(B)\|_{\mathrm{op}} \le 2\cos(B/4)`$ for all $`B \in [0, \pi]`$, Lemma 2.5 below), $`H_B(k)`$ has compact resolvent and purely discrete spectrum $`-2 \le E_1(k; B, h) \le E_2(k; B, h) \le E_3(k; B, h) \le \cdots \to +\infty`$, counted with multiplicity.

Problem `PC-90607` ([proposal #4485](https://github.com/OpenRSI-Foundation/physics-commons/issues/4485)) asks whether $`E_2(k; B, h) - E_1(k; B, h) > 0`$ holds for every $`h > 0`$, $`B \in [0, \pi)`$, and $`k \in [0, 1)^2`$, together with the companion "cone going up" question of Guo–Zworski (`arXiv:2605.08481v2`, p. 6) concerning the Kramers-type twofold degeneracy at $`(k_0, B) = ((1/2, 1/2), \pi)`$.

### Relation to Earlier Accepted Submissions
- **[Titov #5234](https://github.com/OpenRSI-Foundation/physics-commons/issues/5234):** Proves $`E_2 - E_1 \ge \cos(B/2)/400000`$ for $`h \ge 1, B \in [0, \pi)`$, $`E_2 - E_1 \ge h/32`$ for $`0 < h \le 1, 0 \le B \le h/2`$, and simplicity on the momentum circles $`k_1 \in \mathbb{Z}`$ or $`k_2 \in \mathbb{Z}`$.
- **[Damböck #5852](https://github.com/OpenRSI-Foundation/physics-commons/issues/5852):** Establishes the non-explicit asymptotic expansion $`E_2 - E_1 = \Delta + o(\Delta) + O(\sqrt{B}\exp(-2A/B))`$ as $`h + B \to 0`$ (where $`A = 4G`$ with Catalan's constant $`G`$, and $`\Delta = \sqrt{2h^2 + B^2/4} - B/2`$), proving positivity for sufficiently small $`h + B`$ whenever $`h \ge C B^{3/4}\exp(-A/B)`$ for a sufficiently large (non-explicit) absolute constant $`C`$.
- **[Qian #5854](https://github.com/OpenRSI-Foundation/physics-commons/issues/5854):** Proves explicit uniform all-flux positivity and $`B = \pi`$ Dirac-cone resolution for all $`h \ge 1/5`$ ($`\gamma = h^{-2} \le 25`$, $`\ge 5.615863 \times 10^{-5}\cos(B/2)`$ on $`[1/5, 4]`$, $`\ge 2.047858 \times 10^{-2}\cos(B/2)`$ on $`[1, 4]`$), plus explicit pure-analytic $`O(h^{2/3})`$ wedges on $`0 < h \le 1/5`$ ($`B \le \frac{6}{5}h^{2/3} \implies \ge \frac{1}{40}h^{4/3}`$).

This v2 submission advances `#5854` on **four** concrete fronts:
1. **Deeper Uniform All-Flux & Dirac-Cone Certification ($`h \ge 1/7`$, $`\gamma = h^{-2} \le 49`$):** Extends uniform positivity across all $`B \in [0, \pi)`$ (including all irrational fluxes) and full $`B = \pi`$ Dirac-cone resolution by a factor of $`1.96\times`$ in coupling $`\gamma = h^{-2}`$ over `#5854` ($`49\times`$ over `#5234`), and sharpens the $`[1, 4]`$ bound from $`2.047858\times 10^{-2}\cos(B/2)`$ to $`2.376460\times 10^{-2}\cos(B/2)`$ ($`> \frac{1}{43}\cos(B/2)`$, $`9{,}300\times`$ sharper than `#5234`).
2. **Compact Standalone Certificate & Fast 4-Core Independent Verifier:** Replaces from-scratch branch-and-bound replay with **741.0 KiB** of binary certificates (`certs/stage1_slices.bin`: 22,304 B; `certs/stage2_tree.bin`: 736,504 B) independently verified by the standalone, zero-discovery verifier `verify_cert.cpp` in **49.95 s on 4 unloaded CPU cores** (71.09 s under heavy shared load during `verify_all.py`) with **0 failed leaves** and strict `FE_UPWARD` directed rounding (plus `--full` reproduction via `certify_cap_affine.cpp`).
3. **Complete Audit & Soundness Hardening Relative to `#5854`:** Enforces strict Stage 1 contiguity over **both** $`h`$ and $`p_0 = h^2`$; replaces the cone-membership loop with an explicit non-vacuous interval coverage tracker `cov` (1D over `kind` $`\in \{0, 1\}`$, 2D `(cov_p, cov_d)` over `kind` $`= 1`$ union `kind` $`= 2`$); eliminates circularity in 2D-Schur via the min-max upper bound $`U_0`$ on $`E_2(u) - E_{\mathrm{mid}}`$ and restores the missing $`(1 - \theta_W)`$ factor in the 2D-Schur Lipschitz constant $`M_S`$; verifies both endpoints $`\delta \in \{0, r_B\}`$ in `certify_q_lam_ldl`; and adds an explicit `k = (k_1, k_2)` column to every row of the Part 4 cross-check table.
4. **Tightened Explicit Analytic Small-$`h`$ Wedges ($`0 < h \le 1/7`$):** Unlike `#5852`'s non-explicit asymptotic $`h + B \to 0`$ regime, Theorem 3 provides completely explicit rational constants for all $`0 < h \le 1/7`$, extending the uniform monomial wedge to $`0 \le B \le \frac{7}{5}h^{2/3}`$ ($`E_2 - E_1 \ge \frac{1}{68}h^{4/3}`$), sharpening $`B \le \frac{6}{5}h^{2/3}`$ by $`8.8\times`$ to $`\frac{15}{68}h^{4/3}`$, sharpening $`B \le h^{2/3}`$ by $`2.8\times`$ to $`\frac{15}{34}h^{4/3}`$, and sharpening the $`h \le 1/100`$, $`B \le \frac{9}{5}h^{2/3}`$ wedge by $`2.56\times`$ to $`\frac{2}{25}h^{4/3}`$.

### Main Theorem A (Uniform All-Flux Positivity and $`B = \pi`$ Dirac Cone for All $`h \ge 1/7`$)
Combining **Theorem 1** (pure analytic, $`h \ge 4`$) and **Theorem 2** (directed-rounding CAP with standalone certificate verification, $`1/7 \le h \le 4`$):

1. **Uniform Direct Gap ($`0 \le B < \pi`$, including all irrational fluxes):** For every $`h \ge 1/7`$, $`B \in [0, \pi)`$, and $`k \in [0, 1)^2`$,

$$
E_2(k; B, h) - E_1(k; B, h) \ge \begin{cases} \dfrac{9}{100}\cos\!\left(\dfrac{B}{2}\right), & h \ge 4, \\[8pt] 2.376460 \times 10^{-2}\cos\!\left(\dfrac{B}{2}\right) > \dfrac{1}{43}\cos\!\left(\dfrac{B}{2}\right), & 1 \le h \le 4, \\[6pt] 3.280264 \times 10^{-5}\cos\!\left(\dfrac{B}{2}\right), & \dfrac{1}{5} \le h \le 4, \\[6pt] 2.169000 \times 10^{-7}\cos\!\left(\dfrac{B}{2}\right), & \dfrac{1}{6} \le h \le 4, \\[6pt] 4.185431 \times 10^{-8}\cos\!\left(\dfrac{B}{2}\right) > \dfrac{1}{24{,}000{,}000}\cos\!\left(\dfrac{B}{2}\right), & \dfrac{1}{7} \le h \le 4. \end{cases} \tag{1.2}
$$

2. **Complete Resolution of the $`B = \pi`$ Dirac Cone for All $`h \ge 1/7`$:** At $`B = \pi`$ and every $`h \ge 1/7`$:
   - $`E_1(k; \pi, h) = E_2(k; \pi, h) \iff k = k_0 := (1/2, 1/2)`$;
   - the doublet is uniformly isolated from the third band: $`E_3(k_0; \pi, h) - E_1(k_0; \pi, h) \ge \frac{13}{10}`$ ($`h \ge 4`$) and $`\ge 7.610588 \times 10^{-2}`$ ($`1/7 \le h \le 4`$; $`\ge 1.008678 \times 10^{-1}`$ on $`1/5 \le h \le 4`$);
   - in local coordinates $`\kappa = k - k_0`$ and $`\delta = \pi - B \ge 0`$,

$$
E_2(k_0 + \kappa; \pi - \delta, h) - E_1(k_0 + \kappa; \pi - \delta, h) \ge c_{\mathrm{cone}}(h)\sqrt{v(h)^2 |\kappa|^2 + b(h)^2 \delta^2}
$$

     for all $`|\kappa_1|, |\kappa_2| \le r_k(h)`$ ($`\ge 9.5362 \times 10^{-3}`$) and $`0 \le \delta \le r_B(h)`$ ($`\ge 1.1212 \times 10^{-2}`$), with certified global bounds $`v(h) \ge 2.733357 \times 10^{-4}`$, $`b(h) \ge 2.943809 \times 10^{-6}`$, $`c_{\mathrm{cone}}(h) \ge 1.044969 \times 10^{-1}`$ on $`[1/7, 4]`$ (and $`v(h) \ge \frac{1}{2} h^2`$, $`b(h) \ge \frac{1}{8}`$ on $`[4, \infty)`$).
   (Note: `#5854` achieved tighter global constants on the narrower range $`[1/5, 4]`$ because it used higher-order cubic Weyl-cone radii on $`[1/5, 0.36]`$ rather than Taylor radii up to $`0.36`$.)
3. **Benchmark Enclosure:** At $`(h, B, k) = (3/10, \pi/2, (1/2, 1/2))`$,

$$
0.097652551222 \le E_2 - E_1 \le 0.097652551223 \subset (0.09765253, 0.09765256).
$$

### Main Theorem B (Tightened Explicit Pure-Analytic $`O(h^{2/3})`$ Small-$`h`$ Wedges on $`0 < h \le 1/7`$)
Let $`\omega := \sqrt{2 h^2 + B^2/4}`$ and $`\Omega_- := \omega - B/2 = \frac{2 h^2}{\omega + B/2}`$. For every $`0 < h \le 1/7`$, $`B \in [0, 3/5]`$, and $`k \in [0, 1)^2`$,

$$
E_2(k; B, h) - E_1(k; B, h) \ge \frac{25}{38}\left[\Omega_- - \left(\frac{B}{3} + \frac{B^2}{10}\right)\omega - \left(\frac{1}{3} + \frac{B}{12}\right)\omega(\omega + \Omega_-) - \frac{h^2}{3}\right], \tag{1.3}
$$

with the sharper prefactor $`\frac{25}{34}`$ on $`B \in [0, 2/5]`$ (and $`\frac{2}{3}`$ on $`0 < h \le 1/100, B \in [0, 3/5]`$). Exact rational subinterval proofs in `verify_all.py` (Part 3) yield:
- $`0 < h \le 1/7,\ 0 \le B \le \frac{7}{5} h^{2/3} \implies E_2 - E_1 \ge \frac{1}{68} h^{4/3} > 0`$;
- $`0 < h \le 1/7,\ 0 \le B \le \frac{13}{10} h^{2/3} \implies E_2 - E_1 \ge \frac{2}{17} h^{4/3} > 0`$;
- $`0 < h \le 1/7,\ 0 \le B \le \frac{6}{5} h^{2/3} \implies E_2 - E_1 \ge \frac{15}{68} h^{4/3} > 0`$;
- $`0 < h \le 1/7,\ 0 \le B \le h^{2/3} \implies E_2 - E_1 \ge \frac{15}{34} h^{4/3} > 0`$;
- $`0 < h \le 1/100,\ 0 \le B \le \frac{9}{5} h^{2/3} \implies E_2 - E_1 \ge \frac{2}{25} h^{4/3} > 0`$.

### Remaining Open Regime
Combining Main Theorems A and B with `#5852` leaves open for an explicit rigorous bound the intermediate semiclassical strong-flux region $`0 < h < 1/7`$ with $`B_{\max}(h) < B < \pi`$ (outside the non-explicit asymptotic $`h + B \to 0`$, $`h \ge C B^{3/4}\exp(-4G/B)`$ regime of `#5852`).

---

## 2. Symmetries, Anti-Unitary Involution $`\mathcal{T}`$, and Exact Kinetic Norm Bound

### Lemma 2.1 (Symmetry Reduction to $`\Delta_{\mathrm{fund}}`$)
By periodicity ($`k \mapsto k + (1,0), k + (0,1)`$), reflections ($`k_j \mapsto 1 - k_j`$), diagonal exchange ($`(k_1, k_2) \mapsto (k_2, k_1)`$ via $`(m,n) \mapsto (n,m)`$ and $`e_{m,n} \mapsto e^{-iBmn}e_{m,n}`$ plus complex conjugation), and the bipartite sign-flip unitary $`(U_{\mathrm{bip}} u)_{m,n} = (-1)^{m+n} u_{m,n}`$, it suffices to prove all spectral bounds on

$$
\Delta_{\mathrm{fund}} := \left\{k = (k_1, k_2) \in \mathbb{R}^2 : 0 \le k_2 \le k_1 \le \frac{1}{2}\right\}. \tag{2.1}
$$

### Lemma 2.2 (Centered Symmetric Gauge, $`C_4`$, and $`\mathcal{T}`$)
Relabel sites by half-integers $`(x, y) := (m - \frac{1}{2}, n - \frac{1}{2}) \in (\mathbb{Z} + \frac{1}{2})^2`$ and set $`\kappa := (k_1 - \frac{1}{2}, k_2 - \frac{1}{2}) \in [-\frac{1}{2}, 0]^2`$ (with $`-\frac{1}{2} \le \kappa_2 \le \kappa_1 \le 0`$ on $`\Delta_{\mathrm{fund}}`$). Applying $`U_{\mathrm{bip}}`$, complex conjugation, and $`u_{m,n} \mapsto e^{-i\frac{B}{2}mn + i\frac{B}{4}(m-n)}u_{m,n}`$ transforms $`H_B(k)`$ unitarily to

$$
H^{\mathrm{ctr}}(\kappa, B, h) = h^2\big[(X - \kappa_1)^2 + (Y - \kappa_2)^2\big] + T(B), \tag{2.2}
$$

$$
(T(B) u)(x, y) = -\frac{1}{2}\Big(e^{-i\frac{B}{2}y} u(x+1, y) + e^{+i\frac{B}{2}y} u(x-1, y) + e^{+i\frac{B}{2}x} u(x, y+1) + e^{-i\frac{B}{2}x} u(x, y-1)\Big). \tag{2.3}
$$

With $`(C_4 u)(x, y) := u(y, -x)`$ and $`(\mathcal{T} u)(x, y) := e^{i\pi(xy+y)}\overline{u(x, y)}`$:
1. $`C_4^4 = I`$, $`C_4 R^2 C_4^{-1} = R^2`$ ($`R^2 = X^2 + Y^2`$), $`C_4 T(B) C_4^{-1} = T(B)`$ for all $`B \in \mathbb{R}`$, $`C_4 X C_4^{-1} = -Y`$, $`C_4 Y C_4^{-1} = X`$.
2. $`\mathcal{T}`$ is an anti-unitary involution ($`\mathcal{T}^2 = +I`$).
3. Writing $`H_0 := H^{\mathrm{ctr}}(0, \pi, h_0)`$ and $`Q := \partial_\delta T(\pi - \delta)|_{\delta=0} = -\partial_B T(B)|_{B=\pi}`$,

$$
\mathcal{T} H_0 \mathcal{T}^{-1} = H_0, \quad \mathcal{T} (R^2, X, Y) \mathcal{T}^{-1} = (R^2, X, Y), \quad \mathcal{T} T(\pi - \delta)\mathcal{T}^{-1} = T(\pi + \delta), \quad \mathcal{T} Q \mathcal{T}^{-1} = -Q, \quad \mathcal{T} C_4 \mathcal{T}^{-1} = -i C_4.
$$

The proof is identical to `#5854` Lemma 2.2 (direct phase check on half-integers: $`\phi(x,y)-\phi(x+1,y) = -\pi y`$, $`\phi(x,y)-\phi(x,y+1) = -\pi x - \pi \equiv +\pi x \pmod{2\pi}`$, and $`2xy+x+y = 2mn - \frac{1}{2}`$).

### Corollary 2.3 ($`C_4`$-Sector Isospectrality at $`B = \pi`$)
Decompose $`\ell^2((\mathbb{Z}+\frac{1}{2})^2) = \bigoplus_{q=0}^3 \mathcal{H}_q`$ with $`C_4|_{\mathcal{H}_q} = i^q I`$. Since $`C_4 \mathcal{T} = i \mathcal{T} C_4`$, $`\mathcal{T}`$ maps $`\mathcal{H}_0 \to \mathcal{H}_1`$ and $`\mathcal{H}_2 \to \mathcal{H}_3`$ anti-unitarily, so $`H_0|_{\mathcal{H}_0} \cong H_0|_{\mathcal{H}_1}`$ and $`H_0|_{\mathcal{H}_2} \cong H_0|_{\mathcal{H}_3}`$. If $`\psi^{(0)} \in \mathcal{H}_0`$ is a simple ground state of $`H_0|_{\mathcal{H}_0}`$, then $`\psi^{(1)} := \mathcal{T}\psi^{(0)} \in \mathcal{H}_1`$ is an orthonormal ground state of $`H_0|_{\mathcal{H}_1}`$ at the same energy $`E_0`$.

### Lemma 2.4 (Traceless Cancellation on the $`B = \pi`$ Doublet)
For $`P_0 = |\psi^{(0)}\rangle\langle\psi^{(0)}| + |\psi^{(1)}\rangle\langle\psi^{(1)}|`$ with $`\psi^{(1)} = \mathcal{T}\psi^{(0)}`$ and any self-adjoint $`A`$ bounded on $`\operatorname{Ran} P_0`$:
1. If $`C_4^2 A C_4^{-2} = A`$ and $`\mathcal{T} A \mathcal{T}^{-1} = A`$, then $`P_0 A P_0 = \alpha I_2`$.
2. If $`C_4^2 A C_4^{-2} = -A`$ and $`\mathcal{T} A \mathcal{T}^{-1} = -A`$, then $`P_0 A P_0 = 0`$.

### Lemma 2.5 (Exact Operator-Norm Bound on the Magnetic Hopping Operator)
For every $`B \in [0, \pi]`$,

$$
\|T(B)\|_{\mathrm{op}} \le 2\cos\!\left(\frac{B}{4}\right). \tag{2.4}
$$

*Proof.* Write $`T(B) = S_x + S_y`$ with $`S_x = -\frac{1}{2}(U_x + U_x^*)`$, $`S_y = -\frac{1}{2}(U_y + U_y^*)`$, where the unitary magnetic translations $`(U_x u)(x, y) = e^{-i\frac{B}{2}y} u(x+1, y)`$ and $`(U_y u)(x, y) = e^{+i\frac{B}{2}x} u(x, y+1)`$ obey the Weyl commutation relation $`U_x U_y = e^{i B} U_y U_x`$ (and hence $`U_x^* U_y = e^{-iB} U_y U_x^*`$). Expanding $`T(B)^2 = S_x^2 + S_y^2 + \frac{1}{4}\big[(U_x U_y + U_y U_x) + (U_x^* U_y^* + U_y^* U_x^*) + (U_x^* U_y + U_y U_x^*) + (U_x U_y^* + U_y^* U_x)\big]`$ and noting $`\|S_x^2\|, \|S_y^2\| \le 1`$ and $`\|1 + e^{\pm iB}\| = 2\cos(B/2)`$ for $`B \in [0, \pi]`$,

$$
\|T(B)\|_{\mathrm{op}}^2 \le 1 + 1 + \frac{1}{4} \cdot 4 \cdot 2\cos\!\left(\frac{B}{2}\right) = 2 + 2\cos\!\left(\frac{B}{2}\right) = 4\cos^2\!\left(\frac{B}{4}\right).
$$

Taking square roots ($`\cos(B/4) > 0`$ on $`[0, \pi]`$) gives (2.4). $`\square`$

At $`B = \pi`$, (2.4) is exact ($`\|T(\pi)\|_{\mathrm{op}} = \sqrt{2}`$), replacing the crude bound $`2`$ and cutting the Kato form-bound factor $`1 + (E_{\mathrm{mid}} + \|T(B)\|)/g_3`$ by more than a factor of $`2`$ near $`B = \pi`$.

---

## 3. Theorem 1: Pure Analytic Proof for All $`h \ge 4`$ ($`H := h^2 \ge 16`$)

### Theorem 1
For every $`h \ge 4`$ ($`H = h^2 \ge 16`$), $`B \in [0, \pi]`$, and $`k \in [0, 1)^2`$:
1. $`E_2(k; B, h) - E_1(k; B, h) \ge \frac{9}{100}\cos(B/2)`$ for all $`B \in [0, \pi)`$;
2. At $`B = \pi`$, $`E_1(k; \pi, h) = E_2(k; \pi, h) \iff k = (1/2, 1/2)`$, $`E_3((1/2,1/2); \pi, h) - E_1((1/2,1/2); \pi, h) \ge \frac{13}{10}`$, and for $`H|k - k_0| \le \frac{1}{10}`$, $`B \in [\frac{3\pi}{4}, \pi]`$,

$$
E_2(k; B, h) - E_1(k; B, h) \ge \frac{1}{4}\sqrt{(\pi - B)^2 + 16 H^2 |k - k_0|^2}.
$$

The proof is identical to Theorem 1 of `#5854` and every rational inequality is re-verified in exact `fractions.Fraction` arithmetic by Part 1 of `verify_all.py`:
- **Case 1 ($`0 \le k_2 \le k_1 \le \frac{1}{4}`$):** Weyl gives $`E_2 - E_1 \ge H/2 - 4 \ge 4`$.
- **Case 2a ($`\frac{1}{4} \le k_1 \le \frac{1}{2}`$, $`0 \le k_2 \le \frac{3}{8}`$):** 4-site core $`Q = \{(0,0),(1,0),(0,1),(1,1)\}`$ with exact biquadratic $`\det(\lambda I_4 - H_Q) = \lambda^4 - (2A^2 + 2C^2 + 1)\lambda^2 + (A^2 - C^2)^2 + \frac{1-\cos B}{8}`$ ($`A = H|\kappa_1|, C = H|\kappa_2|`$), exterior gap $`\gamma_O \ge (H-5)/2 \ge \frac{11}{2}`$, $`M_S \le \frac{123}{121}`$, yielding $`E_2 - E_1 > 0.745 > \frac{7}{10}`$.
- **Case 2b-i ($`|\kappa_j| \le \frac{1}{8}`$, $`H|\kappa| \ge \frac{1}{10}`$):** $`\gamma_O \ge \frac{3}{2}H - 2 \ge 22`$, $`M_S \le \frac{969}{968}`$, yielding $`E_2 - E_1 > 0.094 > \frac{9}{100}`$.
- **Case 2b-ii ($`H|\kappa| \le \frac{1}{10}`$, $`0 \le B \le \frac{3\pi}{4}`$):** $`\cos(B/2) \ge \cos(3\pi/8) > \frac{38}{100}`$, yielding $`E_2 - E_1 > 0.220 > \frac{21}{100}`$.
- **Case 2b-iii ($`H|\kappa| \le \frac{1}{10}`$, $`\frac{3\pi}{4} \le B \le \pi`$):** $`\gamma_{O,\mathrm{in}} = \frac{742}{25}`$, $`\|R_O(H_{OO}-z)^{-1}\| < \frac{1}{18}`$, 4-point DFT diagonalization at $`\kappa = 0`$ giving $`s_1(z, B) - s_0(z, B) \ge \frac{29}{100}(\pi - B)`$, and $`2 \times 2`$ Schur reduction from $`\{u_2, u_3\}`$ onto $`\{u_0, u_1\}`$ ($`\gamma_{23} > \frac{95}{100}`$, $`M_{S,\mathrm{in}} < \frac{101}{100}`$), yielding $`B`$-slope $`\ge 0.2660 > \frac{1}{4}`$ and $`k`$-slope $`\ge 1.2972 > 1`$.
- **Spectral isolation at $`(k_0, \pi)`$:** $`E_3 - E_1 \ge \sqrt{2} - \frac{2}{117} > \frac{13}{10}`$. $`\square`$

---

## 4. Theorem 2: Directed-Rounding CAP & Fast Standalone Verification on $`h \in [1/7, 4]`$

### Theorem 2
For every $`h \in [1/7, 4]`$ (strictly enclosed by IEEE-754 interval $`[0.1428571428571428, 4]`$ with `Fraction(h_min) <= 1/7`), every $`B \in [0, \pi]`$, and every $`k \in [0, 1)^2`$, all bounds of Main Theorem A hold, verified by the standalone zero-discovery verifier `verify_cert.cpp` against the 741.0 KiB binary certificates `certs/stage1_slices.bin` and `certs/stage2_tree.bin` with **0 failed leaves** and strict `FE_UPWARD` directed rounding.

All trigonometric evaluations use a self-contained degree-21 Horner Taylor evaluation of $`\sin/\cos`$ with rigorous Lagrange remainder (`iv_sincos`), with `iv_div` aborting on any zero-containing interval, and explicit `FE_UPWARD` and `iv_sincos` self-tests plus a 2×2 Rump–Weyl–Sylvester inertia self-test at startup and `fegetround() == FE_UPWARD` verification at exit.

### 4.1 Zero-Interval-Division Rump–Weyl–Sylvester Banded `LDL^*` Residual Inertia Theorem
For a banded Hermitian interval matrix $`B`$ of bandwidth $`\mathrm{bw}`$ and target negative-eigenvalue cap $`m_{\max} \ge 0`$, naive banded interval $`LDL^*`$ can suffer pivot-wrapping bloat near small pivots. Instead, `certify_banded_ldl_rump_inertia` uses an untrusted float64 factorization followed by a division-free `FE_UPWARD` residual check:

**Proposition 4.1.** Given any shift $`\varepsilon > 0`$, compute (in untrusted `FE_TONEAREST` float64) a unit lower-triangular matrix $`L`$ (bandwidth $`\mathrm{bw}`$, exact unit diagonal) and finite real diagonal $`D = \operatorname{diag}(d_0, \dots, d_{N-1})`$ with $`d_j \ne 0`$ and $`\#\{j : d_j < 0\} \le m_{\max}`$ approximating $`B_{\mathrm{mid}} - \varepsilon I`$. Define the exact banded residual $`E := L D L^* - (B - \varepsilon I)`$ (which shares the exact same bandwidth $`\mathrm{bw}`$, since $`(L D L^*)_{ij} = 0`$ for $`|i - j| > \mathrm{bw}`$). Using Higham's running-sum error coefficient $`\gamma := 2(2^{-48} + (\mathrm{bw} + 8)2^{-50})`$ and underflow guard $`\eta_{\mathrm{tot}} := 32(\mathrm{bw}+8)\cdot 10^{-290}`$ under `FE_UPWARD`, if the rigorous row-sum bound satisfies

$$
\|E\|_\infty = \max_i \sum_j |E_{ij}|_{\mathrm{hi}} < \varepsilon,
$$

then $`B`$ has **at most $`m_{\max}`$ negative eigenvalues** (and in particular $`B \succ 0`$ when $`m_{\max} = 0`$).

*Proof.* By Gershgorin's circle theorem applied to the Hermitian matrix $`E`$, $`E \prec \varepsilon I`$, so $`B = L D L^* + (\varepsilon I - E) \succ L D L^*`$. By Weyl monotonicity and Sylvester's law of inertia (since $`L`$ is exact unit lower-triangular), $`\lambda_k(B) > \lambda_k(L D L^*)`$ for all $`k`$, hence $`\#\{\lambda_k(B) < 0\} \le \#\{\lambda_k(L D L^*) < 0\} = \#\{d_j < 0\} \le m_{\max}`$. $`\square`$

In our implementation, `certify_banded_ldl_rump_inertia` (with $`\varepsilon = 10^{-9}`$) falls back to exact inf-sup banded interval $`LDL^*`$ if it ever returns `false`; on the entire `[1/7, 4]` certificate replay, it achieves **0 fallbacks** and cuts 4D-Affine replay cost by over $`3\times`$ and 2D-Schur inertia cost by $`5\times`$.

### 4.2 Stage 1: Three Families of Certified First-Quadrant $`C_4`$-Sector Slices
Let $`p_0 = h^2`$. All Stage 1 slices are independently re-verified from scratch by `verify_cert.cpp` (zero trust in stored slice bounds):
1. **`kind = 0` (Cubic-Remainder Weyl Cone, 103 slices on $`h \in [0.36, 4]`$):** Identical to `#5854` Stage 1 (Proposition 4.1 of `#5854`), using Lemma 2.4 to kill all seven quadratic traceless Schur terms in $`(\kappa, \delta)`$ and decoupling $`r_k`$ from $`\alpha_\delta^{(D)}`$ via $`(P+U)^2(B_1|\kappa| + B_2\delta) = P^2 B_2 \delta + [(P+U)^2 B_1 + (2P+U)K_c B_2 \delta]|\kappa|`$.
2. **`kind = 1` (Order-$`P`$ Bivariate Taylor Rayleigh–Schrödinger $`C_4`$-Sector Weyl Cone, 39 slices on $`h \in [1/7, 0.36]`$):** On $`[p_{0a}, p_{0b}] \times [0, r_B]`$ (with $`t_0 = \frac{p_{0a}+p_{0b}}{2}`$, $`\eta_0 = \max(p_{0b}-t_0, t_0-p_{0a})`$, $`r_B = 0.08`$ for $`h_a < 0.25`$, $`r_B = 0.06`$ for $`h_a \in [0.25, 0.36]`$), we construct an untrusted bivariate Taylor-RS polynomial $`\phi(x, y) = \sum_{j P_d + k P_h \le P_h P_d} \phi_{j,k} x^j y^k`$ in the $`q = 0`$ sector (scaled variables $`x = (p_0 - t_0)/\eta_0 \in [-1, 1]`$, $`y = \delta/r_B \in [0, 1]`$, hopping expansion order $`M_T = 12`$ with rigorous geometric remainder factors $`(1 - p_{c,\max} r_B / (M_T + 2))^{-1}`$ for $`T`$ and $`(1 - p_{c,\max} r_B / (M_T + 1))^{-1}`$ for $`Q`$).
   - We certify $`\lambda_3(H(p_0, \pi - \delta)) \ge \lambda_{3,\mathrm{lo}}`$ across the full rectangle $`[p_{0a}, p_{0b}] \times [0, r_B]`$ via outside-in `certify_q_lam_ldl` on sectors $`q = 0`$ ($`\le 1`$ negative eigenvalue) and $`q = 2`$ ($`0`$ negative eigenvalues) at **both** endpoints $`\delta = 0`$ and $`\delta = r_B`$ (with the exact quadratic $`\delta`$-remainder $`-\frac{r_B^2}{8} R^2`$ and Lemma 2.5's $`\|T(B)\|_{\mathrm{op}} \le 2\cos(B/4)`$ exterior bound).
   - Rigorous `FE_UPWARD` coefficient-wise residual summation bounds $`\|(H - \tilde{E})\phi\| \le r_{\max}`$ uniformly on $`[-1,1] \times [0,1]`$, yielding exact Temple–Kato/Davis–Kahan/domain bounds $`\varepsilon_\psi, \varepsilon_{R^2}, \varepsilon_{R^1}`$.
   - Using $`\mathcal{T}`$-symmetry (even-in-$`\delta`$ Hellmann–Feynman cancellation via `bsym = (Nev*Dev - Nod*Dod)/((Dev+Dod)(Dev-Dod))` on $`16 \times 4`$ subboxes of $`[-1,1] \times [0,1]`$), we enclose $`b_{\mathrm{lo}} > 0`$ and $`v_{\mathrm{lo}} > 0`$ uniformly, including $`|\langle \psi, Q\psi\rangle - \langle\phi, Q\phi\rangle| \le 2\varepsilon_\psi\|Q\phi\| + \varepsilon_\psi \varepsilon_{R^1}/\sqrt{2} + \text{tail}_Q`$.
   - Exact $`\kappa`$-Schur reduction at fixed $`(p_0, \delta)`$ using $`\|T(B)\|_{\mathrm{op}} \le 2\cos(B/4)`$ yields $`\theta_K < 0.62`$, $`\alpha_k < 0.65\, v_{\mathrm{lo}}`$, and $`E_2 - E_1 \ge c_{\mathrm{cone}}\sqrt{v_{\mathrm{lo}}^2 |\kappa|^2 + b_{\mathrm{lo}}^2 \delta^2}`$ on $`|\kappa_j| \le r_k`$, $`0 \le \delta \le r_B`$.
3. **`kind = 2` (Shifted $`C_4`$-Sector Order-$`P`$ Slices, 100 slices on $`h \in [1/7, 0.21]`$, $`\delta \in [0.08, 0.46]`$):** Expands **both** $`q = 0`$ and $`q = 1`$ ground states around $`(t_0, \delta_0)`$ with $`M_T = 10`$ across $`\delta`$-breakpoints $`\{r_B, 0.13, 0.19, 0.26, 0.35, 0.46\}`$, certifies $`\lambda_3 \ge \lambda_{3,\mathrm{lo}}`$ on all four sectors $`q \in \{0, 1, 2, 3\}`$ at both endpoints $`\delta_a, \delta_b`$, encloses $`g_0 := \min(E_1 - E_0) > 0`$ on $`16 \times 8`$ subboxes of $`[-1, 1]^2`$, and transfers positivity to $`|\kappa_j| \le r_k`$ via exact $`\kappa`$-Schur reduction.

**Strict Contiguity & Coverage Fix:** Both `certify_cap_affine.cpp` and `verify_cert.cpp` assert contiguity over **both** $`h`$ and $`p_0 = h^2`$:

$$
h_{a,0} \le h_{\min},\quad h_{b,\mathrm{last}} \ge h_{\max},\quad p_{0a,0} \le p_{0,\min},\quad p_{0b,\mathrm{last}} \ge p_{0,\max},\quad h_{b,i} \ge h_{a,i+1} \;\wedge\; p_{0b,i} \ge p_{0a,i+1}.
$$

Cone-skip leaves (`tag = 1`) are accepted by `inside_cone_K(bx)` **only** when the explicit interval-coverage cursor `cov = bx.p0a` advances through contiguous slices satisfying `it->p0a <= cov && km <= it->rk && bx.db <= it->d_hi` until `cov >= bx.p0b` (or analogously 2D `(cov_p, cov_d)` across the union of `kind = 1` and `kind = 2` slices) — eliminating any possibility of vacuous acceptance.

### 4.3 Stage 2: Exact Binary-Split-Tree Partition with 4D Affine Convexity & Exact 2D-Schur
The root grid covers $`[p_{0,\min}, p_{0,\max}] \times [-0.5, 0]^2 \times [0, \pi_{\mathrm{hi}}]`$ in $`(p_0, \kappa_1, \kappa_2, \delta)`$ coordinates ($`59`$ $`p_0`$-slabs, $`10{,}325`$ root boxes), mapped outward to $`(p_0, p_1, p_2, \delta) = (h^2, h^2\kappa_1, h^2\kappa_2, \pi - B)`$ via `boxk_to_boxp` (using $`\min(p_0 \kappa_j) = p_{0b}\kappa_{ja}`$ and $`\max(p_0 \kappa_j) = p_{0a}\kappa_{jb}`$ for $`\kappa_j \le 0`$). `certs/stage2_tree.bin` records the complete pre-order binary split tree with exact EOF checking:
- `tag = 0` (`3,304` leaves): pruned strictly outside $`\Delta_{\mathrm{fund}}`$ ($`\kappa_{2a} > \kappa_{1b}`$).
- `tag = 1` (`789` leaves): strictly covered by verified Stage 1 cone/shifted-$`C_4`$ slices via `inside_cone_K`.
- `tag = 2` (`42,864` leaves): **16-corner 4D Affine Convexity** (identical to `#5854` §4.2, checking $`S_{\mathrm{aff}}(c) \succ 0`$ on all 16 corners after deleting `drop_idx`, accelerated by Proposition 4.1).
- `tag = 3` (`4,745` leaves): **Exact 2D-Schur Complement** for hard small-$`h`$, small-$`\delta`$ boxes ($`p_{0a} < 0.043`$, $`\delta_b \le 0.45`$) where 4D Affine suffers $`h^2|\Delta\kappa|^2 + (d_\delta^2/8)R^2`$ wrapping bloat. Projecting $`H(u) = H_0 + W_1(u) + R_2(u_3)`$ onto the 2D midpoint eigenspace $`P_0 = \operatorname{span}\{v_0, v_1\}`$ (computed via fast shifted-inverse Lanczos using $`H_0`$'s banded factorization with fallback to full Lanczos):
  1. Outside-in `certify_banded_ldl_rump_inertia` (`max_neg = 2`) certifies $`\lambda_3(H_0) \ge \lambda_{3,\mathrm{lo}}`$ on the infinite lattice (using Lemma 2.5's $`\|T(B_0)\|_{\mathrm{op}} \le 2\cos(B_0/4)`$).
  2. Rigorous CG witnesses $`Z_{m,a} \approx R_0 P_\perp A_m v_a`$ ($`A = (R_0^2, X_0, Y_0, Q_0)`$) cancel **both** quadratic traceless terms $`P_0 W_1 R_0 W_1 P_0`$ and $`P_0(\frac{u_3^2}{2} T_2)P_0`$, the cross term $`P_0(W_1 R_0 \frac{u_3^2}{2} T_2 + \text{h.c.})P_0`$, and the **exact 3rd-order terms** $`-P_0 W_1 R_0 A_p R_0 W_1 P_0`$, leaving the quartic remainder $`\|P_\perp W_\perp z\|^2 / ((1 - \theta_W) g_{3,\mathrm{mid}})`$.
  3. **Non-Circular $`U_0`$ and Exact Lipschitz Factor $`M_S`$:** By min-max on the 2D subspace $`P_0`$, $`E_2(u) - E_{\mathrm{mid}} \le U_0 := |c_{0s}| + \sum_m u_{\max,m}|L_{s,m}| + c_{0n} + c_{0,\mathrm{rad}} + \sum_L + \varepsilon_{\mathrm{lin}} + \frac{u_3^2}{2}\|T_2 v\|_{\max} + r_{3,\mathrm{tot}}`$ unconditionally (zero circularity!). Because $`|e^{ia} - 1| \le |a|`$, $`T(\pi - \delta) - T(\pi - \delta_0)`$ enters $`\theta_W`$ directly as $`\frac{r_\delta}{\sqrt{2}} C_{R,\mathrm{lat}}/\sqrt{g_{3,\mathrm{mid}}}`$. Whenever $`\theta_W < 0.96`$, $`0 \preceq P_0 W R(z) W P_0 \preceq \frac{W_{z,\mathrm{full}}^2}{1 - \theta_W} I_2`$ gives the non-circular bound $`|E_1(u) - E_{\mathrm{mid}}| \le U_0 + \frac{W_{z,\mathrm{full}}^2}{1 - \theta_W} =: z_{\mathrm{shift,max}}`$, and $`\|R(z) P_\perp W P_0\|^2 \le \frac{W_{z,\mathrm{full}}^2}{(1 - \theta_W)^2 g_{3,\mathrm{mid}}}`$ gives the exact Lipschitz factor

$$
M_S = 1 + \frac{W_{z,\mathrm{full}}^2}{(1 - \theta_W) g_\perp}, \qquad g_\perp = (1 - \theta_W) g_{3,\mathrm{mid}}, \qquad E_2 - E_1 \ge \frac{2\,\mathrm{margin}}{M_S}.
$$

Replaying the entire exported proof with `OMP_NUM_THREADS=4 ./verify_cert certs 4` completes in **49.95 s** on an unloaded 4-core CPU (Stage 1: 6.94 s, Stage 2: 43.02 s; 1.882 ms/leaf Affine, 19.249 ms/leaf 2D-Schur; **0 failed leaves**), and in **71.09 s** during the full `verify_all.py` run captured in `verification_output.txt`. Tamper tests on `stage2_tree.bin` (bit-flip in leaf record, trailing byte, and truncated byte) are all strictly rejected; moreover, flipping a stored bound byte in `stage1_slices.bin` is harmless because `verify_cert.cpp` recomputes all Stage 1 slice bounds from scratch with zero trust in stored `v_lo`, `b_lo`, `gamma3_lo`, and `c_cone_lo` values. $`\square`$

---

## 5. Theorem 3: Tightened Pure-Analytic Magnetic-Covariant Bilinear FEM on $`0 < h \le 1/7`$

### Theorem 3
Let $`\omega := \sqrt{2 h^2 + B^2/4}`$ and $`\Omega_- := \omega - B/2 = \frac{2 h^2}{\omega + B/2}`$. For every $`0 < h \le 1/7`$, $`B \in [0, 3/5]`$, and $`k \in [0, 1)^2`$,

$$
E_2(k; B, h) - E_1(k; B, h) \ge \frac{25}{38}\left[\Omega_- - \left(\frac{B}{3} + \frac{B^2}{10}\right)\omega - \left(\frac{1}{3} + \frac{B}{12}\right)\omega(\omega + \Omega_-) - \frac{h^2}{3}\right], \tag{5.1}
$$

and for $`B \in [0, 2/5]`$ the leading prefactor sharpens to $`\frac{25}{34}`$ (and to $`\frac{2}{3}`$ on $`0 < h \le 1/100, B \in [0, 3/5]`$).

*Proof.* Steps 1–4 (the parallel-transported bilinear FEM embedding $`\mathcal{I}_B : \ell^2(\mathbb{Z}^2) \hookrightarrow H^1(\mathbb{R}^2)`$, the eight exact $`4 \times 4`$ Hermitian circulant matrix inequalities on $`B \in [0, 3/5]`$ via degree-14 rational Maclaurin series with degree-7 tail majorants, the 3-line Jensen harmonic-trap bound, and the Fock–Darwin min-max lower bound on $`\tilde{E}_2 = E_2 + 2`$) hold verbatim from Theorem 3 of `#5854` and are re-verified in exact `fractions.Fraction` arithmetic in Part 3 of `verify_all.py`.

For Step 5 (Poisson-summation upper bound $`\tilde{E}_1 < \omega`$) and Step 6 (denominator $`D(h, B) = c_K(B) + c_M(B)(\omega + \Omega_-) \le c_K(B) + 2 c_M(B)\omega`$):
- On $`0 < h \le 1/7`$, $`B \in [0, 3/5]`$: $`\omega^2 = 2h^2 + B^2/4 \le \frac{2}{49} + \frac{9}{100} < (\frac{363}{1000})^2`$, so $`64 e^{-8/\omega} < \frac{15}{64}(\frac{363}{1000})^3 \omega^2 < 0.01121\,\omega^2 < \frac{1}{18}\omega^2 < (1 - \frac{\omega}{6})\frac{\omega^2}{16}`$, proving $`\tilde{E}_1 < \omega`$ strictly; and $`D(h, B) \le 1.51430 < \frac{38}{25}`$, giving $`1/D > \frac{25}{38}`$.
- On $`0 < h \le 1/7`$, $`B \in [0, 2/5]`$: $`\omega < \frac{143}{500}`$ and $`D(h, B) \le 1.35907 < \frac{34}{25}`$, giving $`1/D > \frac{25}{34}`$.
- On $`0 < h \le 1/100`$, $`B \in [0, 3/5]`$: $`\omega < \frac{31}{100}`$ and $`D(h, B) \le 1.47367 < \frac{3}{2}`$, giving $`1/D > \frac{2}{3}`$.

Evaluating the exact normalized numerator $`\mathcal{N}(h, B)/h^{4/3}`$ (strictly decreasing in $`u = h^{2/3}`$ at fixed $`s = B/h^{2/3}`$) over $`16`$ rational subintervals of $`s`$ at $`u_0 = \frac{2733}{10000}`$ ($`u_0^3 > \frac{1}{49}`$) and $`u_2 = \frac{465}{10000}`$ ($`u_2^3 > \frac{1}{10000}`$) proves all five monomial wedges listed in Main Theorem B (every inequality verified in exact `fractions.Fraction` arithmetic by Part 3 of `verify_all.py`). $`\square`$

---

## 6. Independent Numerical Cross-Checks (Part 4 of `verify_all.py`)

Direct verification checks confirmed:
- Anti-unitary symmetry $`\mathcal{T} = e^{i\pi(xy+y)}\mathcal{K}`$: max error $`2.14 \times 10^{-13}`$.
- Exact traceless cancellation of all 6 quadratic Schur terms at $`B = \pi`$: max error $`4.46 \times 10^{-14}`$.
- Operator-norm bound $`\|T(B)\|_{\mathrm{op}} \le 2\cos(B/4)`$ across $`B \in \{0, 0.5, \pi/2, 2.5, \pi\}`$: max excess $`-0.024 \le 0`$.
- $`4 \times 4`$ FEM circulant Maclaurin series vs. 16-pt Gauss–Legendre quadrature: max error $`3.33 \times 10^{-16}`$.

Direct Landau-gauge finite-grid eigenvalue comparisons (with explicit $`k = (k_1, k_2)`$ on every row; $`\phi = (\sqrt{5}-1)/2`$):

| Sample | $`k = (k_1, k_2)`$ | $`E_2 - E_1`$ | Proved Lower Bound |
|---|---|---:|---:|
| Benchmark `#4485` ($`h=0.30, B=\pi/2`$) | `(0.50, 0.50)` | `0.0976525512` | `9.765e-02` |
| Thm 1 ($`h=4, B=\pi\phi`$) | `(0.49, 0.48)` | `0.6451695908` | `5.082e-02` |
| Thm 1 ($`h=5, B=0.99\pi`$) | `(0.50, 0.50)` | `0.0110995681` | `1.414e-03` |
| Thm 2 ($`h=1.0, B=\pi/\sqrt{2}`$) | `(0.45, 0.30)` | `0.3911863593` | `1.021e-02` |
| Thm 2 ($`h=1/5, B=0.95\pi`$) | `(0.50, 0.50)` | `0.0000922339` | `3.138e-09` |
| Thm 2 ($`h=1/7, B=0.95\pi`$) | `(0.50, 0.50)` | `0.0000015790` | `3.138e-09` |
| Thm 2 ($`h=1/7, B=2\pi/3`$) | `(0.37, 0.21)` | `0.0087615182` | `2.000e-08` |
| Thm 2 ($`h=1/7, B=\pi\phi`$) | `(0.14, 0.09)` | `0.0168020027` | `2.259e-08` |
| Thm 3 ($`h=1/7, B=1.4\,h^{2/3}`$) | `(0.43, 0.19)` | `0.0854573655` | `1.098e-03` |
| Thm 3 ($`h=1/10, B=1.2\,h^{2/3}`$) | `(0.43, 0.19)` | `0.0615974821` | `1.024e-02` |
| Thm 3 ($`h=1/20, B=1.0\,h^{2/3}`$) | `(0.50, 0.50)` | `0.0299735198` | `8.127e-03` |

---

## 7. Verified References

1. Tyler Guo, *Semiclassical Band Splitting in the Infinite Chern Band Model*, `arXiv:2610.21462v2` (28 Oct 2026), Eq. (1.4), Conjecture 1 (p. 33), Appendix A.2–A.3.
2. Tyler Guo and Maciej Zworski, *A mathematical study of periodic band inversion*, `arXiv:2605.08481v2` (14 Jul 2026), Theorems 1–5 and open Dirac-cone question (pp. 5–6).
3. Physics Commons Problem Proposal `PC-90607`, https://github.com/OpenRSI-Foundation/physics-commons/issues/4485.
4. Physics Commons Earlier Partial Solution `#5234` (D. Titov), https://github.com/OpenRSI-Foundation/physics-commons/issues/5234.
5. Physics Commons Earlier Partial Solution `#5852` (J. Damböck), https://github.com/OpenRSI-Foundation/physics-commons/issues/5852.
6. Physics Commons Earlier Partial Solution `#5854` (Q. Qian, commit `4d6a5bc45352a76a8f4f7f3c3c6b6cfa35aa3aa1`), https://github.com/OpenRSI-Foundation/physics-commons/issues/5854.
7. Siegfried M. Rump, *Verification methods: Rigorous results using floating-point arithmetic*, Acta Numerica 19 (2010), 287–449.
8. Nicholas J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM (2002), Lemma 3.1.
