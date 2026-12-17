# Independent Solution Review: Physics Commons #2053 (PC-90152)

- **Problem**: [#1738 — PC-90152: Do the reflection zeros of a coated conducting sphere obey the odd-moment bound at every multipole order?](https://github.com/OpenRSI-Foundation/physics-commons/issues/1738) (baseline notes pinned at `DelicateNorman/pc-open-questions-20261216` commit `43e69ba348662668cb962509070e58d67369a7a2`)
- **Solution**: [#2053 — [PC-90152] Solution: the odd reflection-zero moment bound at every multipole order for both polarizations](https://github.com/OpenRSI-Foundation/physics-commons/issues/2053) (pinned at `DelicateNorman/pc-90152` commit `a7a5cfcb2de8826d2d7129c3a65c4649d51abb32`)
- **Verdict**: **Confirmed correct**

---

## 1. Alignment Between Problem (#1738) and Solution (#2053)

Problem `#1738` asks for a proof or disproof, for both TE and TM polarizations and every integer multipole order $n \ge 2$, of the regular-channel version of Kriman, Shlivinski, and Hadad's Conjecture 1:

$$\sum_i \Im(z_i^{2n+1}) \ge -\frac{1}{[(2n-1)!!]^2},$$

where $z_i$ are **all** upper half-plane zeros ($\Im z_i > 0$) of $R(z)$ counted with multiplicity, under the explicit delayed-channel assumptions:
1. $S(w) = e^{2iw} R(-1/w)$ is analytic, $|S(w)| \le 1$, and $S(-\bar{w}) = \overline{S(w)}$ for $\Im w > 0$;
2. $S(w) = e^{2iw} + O(|w|^{2n+1})$ uniformly as $w \to 0$ from $\Im w > 0$.

Section `How an answer can be checked` of `#1738` explicitly specifies: *"A proof may use the two delayed-channel conditions alone."* Solution `#2053` proves the stronger bound

$$\sum_i \Im(z_i^{2n+1}) \ge -\frac{a^{2n+1}}{[(2n-1)!!]^2} \ge -\frac{1}{[(2n-1)!!]^2}, \qquad a := \sum_i \Im z_i \in [0, 1],$$

directly from conditions (1)–(2) alone, with absolute convergence of both $\sum_i \Im z_i$ and $\sum_i \Im(z_i^{2n+1})$. Because the argument relies solely on these scalar delayed-channel hypotheses, it applies equally to both TE and TM channels whenever those hypotheses hold, and the authors carefully state in `README.md`, `proof.md`, and `Notes` that they make no claim about singular constitutive laws outside the stated hypotheses and that Section 7 establishes sharpness within the analytic channel class without asserting coating synthesis.

Wait-free bijection of zeros: since $w_i = -1/z_i = -\bar{z}_i/|z_i|^2$ satisfies $\Im w_i = \Im(z_i)/|z_i|^2 > 0$ and $e^{2iw}$ is zero-free on $\mathbb{C}$, the zeros of $S$ in $\mathbb{H}^+$ correspond bijectively (with multiplicity) to the zeros of $R$ in $\mathbb{H}^+$.

---

## 2. Line-by-Line Mathematical Audit of `proof.md` / `proof.pdf`

Comparison of extracted text from `proof.pdf` (4 pages) against `proof.md` confirms full textual and equation consistency. Every step of Sections 1–7 was audited in detail:

### Section 1: Separating the zeros (`proof.md` lines 35–73)
- **Blaschke division & $a \le 1$**: Each factor $B_i(w) = \frac{1+w z_i}{1+w\bar{z}_i}$ satisfies $|B_i(w)| < 1$ on $\mathbb{H}^+$ (since $|1+w z_i|^2 - |1+w\bar{z}_i|^2 = -4\Im w \Im z_i < 0$) and $|B_i(w)| = 1$ on $\mathbb{R} \cup \{\infty\}$. Dividing $S$ by any finite subproduct $\prod_{i\in F} B_i$ yields a removable-singularity-free Schur function on $\mathbb{H}^+$ (via the disk Cayley map and maximum modulus principle on circles $|\zeta| = r \uparrow 1$). Expanding at $w = iy$ ($y \downarrow 0$) using $S(iy) = 1 - 2y + O(y^2)$ (valid since $2n+1 \ge 5 \ge 2$) and $B_i(iy) = 1 - 2y\Im z_i + O(y^2)$ gives $1 - 2y(1 - \sum_{i\in F}\Im z_i) + O(y^2) \le 1$, hence $\sum_{i\in F}\Im z_i \le 1$ for every finite $F$, so $0 \le a \le 1$.
- **Uniform bound $|z_i| \le M$ & absolute convergence**: Uniform matching $S(w) = e^{2iw} + O(|w|^{2n+1})$ keeps $S$ bounded away from $0$ in $\mathbb{H}^+ \cap \{|w| < \delta\}$, so $|z_i| = 1/|w_i| \le 1/\delta =: M < \infty$. Factoring $z_i^r - \bar{z}_i^r$ yields $|\Im(z_i^r)| \le r M^{r-1} \Im z_i$, proving absolute convergence of $\sum_i \Im(z_i^r)$ for every $r \ge 1$.
- **Infinite product $B = \prod_i B_i$**: On compact $K \subset \mathbb{H}^+$, $1 + w\zeta = 0$ would imply $\Im\zeta = \Im(w)/|w|^2 > 0$, impossible for $\zeta = \bar{z}_i$ in $\{\Im\zeta \le 0, |\zeta| \le M\}$, so $|1 + w\bar{z}_i|$ has a positive minimum on $K$; for $|w|M < 1/2$, $|1 + w\bar{z}_i| > 1/2$. Together with $\sum_i \Im z_i \le 1$, $\sum_i |B_i - 1|$ converges locally uniformly on $\mathbb{H}^+ \cup \{|w| < 1/(2M)\}$, so $B$ is analytic there, Schur on $\mathbb{H}^+$, unimodular on $(-1/(2M), 1/(2M))$, and has exact zeros $\{-1/z_i\}$ in $\mathbb{H}^+$. Thus $S/B$ is zero-free and Schur on $\mathbb{H}^+$.
- **Local phase $\beta(w)$ and $h(w)$**: By $S(-\bar{w}) = \overline{S(w)}$, the zero multiset $\{z_i\}$ is invariant under $z \mapsto -\bar{z}$, so even powers cancel in $\beta(w) = \frac{\log B(w)}{2i} = \sum_{j \ge 0} b_j w^{2j+1}$ with $b_0 = a$ and $b_j = \frac{1}{2j+1} \sum_i \Im(z_i^{2j+1})$. Since $\mathbb{H}^+$ is simply connected and $S/B \to 1$ uniformly as $w \to 0$ from $\mathbb{H}^+$, the branch $h = \frac{\log(S/B)}{2i}$ tending to $0$ at $0$ is analytic on $\mathbb{H}^+$ with $\Im h = -\frac{1}{2}\log|S/B| \ge 0$ and $h(w) = (1-a)w - \sum_{j=1}^{n-1} b_j w^{2j+1} + O(|w|^{2n+1})$ uniformly from $\mathbb{H}^+$.

### Section 2: Positivity at a boundary point (`proof.md` lines 75–130)
- **Kernel positivity & Vandermonde limit**: The Schur kernel $K_F(z,u) = \frac{1-F(z)\overline{F(u)}}{-2i(z-\bar{u})} \succeq 0$ transforms under $F = (1+if)/(1-if)$ to $\frac{f(z)-\overline{f(u)}}{z-\bar{u}} = (1-if(z))\overline{(1-if(u))}K_F(z,u) \succeq 0$. Evaluating at $z_p = ip\epsilon$ ($1 \le p \le m+1$, $\epsilon \downarrow 0$) with $V_{p,r} = (ip\epsilon)^r$ gives $\|V^{-1}\| = O(\epsilon^{-m})$. Crucially:
  - Remainder terms $O(|w|^{2m+2})/(z_p-\bar{z}_q) = O(\epsilon^{2m+1})$ become $O(\epsilon^{-m} \cdot \epsilon^{2m+1} \cdot \epsilon^{-m}) = O(\epsilon) = o(1)$.
  - Polynomial cross terms $f_{r+s+1} z_p^r \bar{z}_q^s$ with $r+s \le 2m$ and $r > m$ necessarily have $s < m$, so $V^{-1} v^{(s)} = e_s = O(1)$ while $V^{-1} v^{(r)} = O(\epsilon^{r-m}) = o(1)$.
  Hence $(f_{r+s+1})_{0\le r,s \le m} \succeq 0$. Applied to $h$ at $m=n-1$, the diagonal yields Eq. (1): $b_j \le 0$ for $1 \le j < n$ (note that no order-$2n+1$ Taylor coefficient of $h$ or boundary analyticity of $S$ at $0$ is needed).
- **Strict positivity under $\tau > 0$**: For $F = e^{2i\tau w} B(w)$ ($\tau > 0$) and $g = i(1-F)/(1+F)$ (locally $\tan(\beta(w)+\tau w)$), the identity $K_F = K_B + B(z)\overline{B(u)} \int_0^\tau e^{2itz}\overline{e^{2itu}}\,dt$ holds identically. Because $B$ is analytic near $0$ and unimodular on $(-1/(2M), 1/(2M))$, $K_B$ extends analytically near $(0,0)$ and yields a PSD truncation via the Vandermonde limit; meanwhile $\int_0^\tau e^{2itz}\overline{e^{2itu}}\,dt$ has strictly PD moment matrices by linear independence of $\{(2it)^r/r!\}$ on $[0,\tau]$, and multiplying by $B(1-ig)$ (constant term $1$) applies an invertible lower-triangular congruence. Thus every finite Hankel truncation $(\mu_{r+s})_{0\le r,s\le m}$ of $g(w) = \sum_{\ell\ge 0}\mu_\ell w^{\ell+1}$ is strictly positive definite ($\succ 0$). Notice this simultaneously regularizes both singular moment matrices (such as the equality case) and the zero-free case $a = 0$.

### Section 3: Algebraic problem & norm identities (`proof.md` lines 131–185)
- With $b_0 = a + \tau > 0$, $g$ is odd ($\mu_{2k+1} = 0$), so the monic orthogonal polynomials $p_m$ for $\langle X^r, X^s\rangle = \mu_{r+s}$ have parity $(-1)^m$ and norms $H_m > 0$ ($0 \le m \le n$).
- For $P_m(w) = w^m p_m(1/w)$ ($P_m$ even, $P_m(0)=1$) and $Q_m = [P_m g]_{\le m}$ ($Q_m$ odd), orthogonality gives $P_m g - Q_m = H_m w^{2m+1} + O(w^{2m+2})$ (`line 154`) and $[w^{2m+1}](P_m^2 g) = H_m$.
- Both the variational identity Eq. (2) ($\partial H_m / \partial b_j = [w^{2(m-j)}] T_m$, `line 164`) and the weighted homogeneity identity Eq. (3) ($(2m+1)H_m = \sum_{j=0}^m (2j+1)b_j [w^{2(m-j)}]T_m$, `line 176`, plus its direct algebraic proof via $[w^{2m}](P_m^2 g)'$ on `lines 178–181`) are exact.

### Section 4: Reversal and coupled recurrences (`proof.md` lines 186–238)
- Setting $A_0 = 1, A_{m+1} = H_m/A_m > 0$, the base cases $D_0 = 1, D_1 = 1 + i b_0 w$ and the parity-symmetric three-term recurrence $D_{m+1} = D_m - (A_{m+1}/A_{m-1}) w^2 D_{m-1}$ ($1 \le m < n$, `lines 194–195`) hold for both $P_m$ and $Q_m$ (since $[P_m g]_{\le m+1} = Q_m$ for $m \ge 1$) and give $[w^m]D_m = i^m A_m$.
- Reversing again via $F_m(z) = z^m D_m(1/(iz))/A_m$ ($F_{-1} = F_0 = 1$, `line 206`) yields real-coefficient polynomials with $F_m(0)=1$ and $F_{m+1} = c_{m+1} z F_m + F_{m-1}$ ($0 \le m < n$, $c_{m+1} = A_m/A_{m+1}$), including $m=0$.
- For $R_m = |F_m(iv)|^2$ and $U_m = \Im(F_m(iv)\overline{F_{m-1}(iv)})/v$, $R_{m,j} = [v^{2j}]R_m = [w^{2(m-j)}]T_m / A_m^2$ (`line 219`), $R_{-1}=R_0=1$, $U_0=0$, and the coupled recurrences Eq. (4) ($U_{m+1}+U_m = c_{m+1}R_m$, $R_{m+1}-R_{m-1} = v^2 c_{m+1}(U_{m+1}-U_m)$, `line 226`) hold for all $0 \le m < n$ (verified at $m=0$ as well). Dividing Eq. (3) by $A_m^2$ gives Eq. (5): $(2m+1)/c_{m+1} = b_0 - L_m > 0$ (`line 233`) with $-b_j \ge 0$ ($1 \le j < n$).

### Section 5: Positivity in the degree index (`proof.md` lines 239–290)
- **Basis & closedness**: $B_k(m) = \binom{m+k}{2k}$ ($0 \le k \le M$) forms a unit-diagonal lower-triangular basis on $0 \le m \le M$, so its nonnegative cone is closed in $\mathbb{R}^{M+1}$.
- **Pointwise product closure**: The factorization $B_k(m) = \frac{1}{(2k)!}\prod_{r=0}^{k-1}(m(m+1)-r(r+1))$ together with $(m(m+1)-r(r+1))B_j(m) = (2j+2)(2j+1)B_{j+1}(m) + (j(j+1)-r(r+1))B_j(m)$ (`line 254`) preserves nonnegativity whenever $r < k \le l \le j$, and $B_{M+1}(m) = 0$ on $0 \le m \le M$.
- **Reciprocal closure**: Since every $L$ in the cone satisfies $L_m \ge 0$ (as $B_k(m) \ge 0$), the condition $L_m < b_0$ implies $0 \le L_m/b_0 < 1$ on $\{0,\dots,M\}$, so the geometric series $\sum_{p\ge 0} b_0^{-p-1} L_m^p$ converges in $\mathbb{R}^{M+1}$ to $1/(b_0-L_m)$, lying in the closed cone.
- **Two sequence transformations & induction**: Both Pascal-rule identities (`lines 263–271`, with $B_{k+1}(-1) = B_{k+1}(0) = 0$) are exact. The prefix-length induction from $M=0$ to $M=n$ (`lines 278–289`) uses $c_{m+1} = (2m+1)f_m$ ($f_m = 1/(b_0-L_m)$) on $0 \le m \le M < n$ to put $(U_{m+1,j}-U_{m,j})_{m=0}^M$ in the cone, and then applies Transformation 2 to $R_m - 1$ (since $R_{-1}=R_0=1$) to put $(R_{m,j})_{m=0}^{M+1}$ in the cone for every $j \ge 0$, using only $b_0$ and $b_1,\dots,b_{n-1}$.

### Section 6: Conclusion (`proof.md` lines 291–309)
- Cone positivity of $R_{m,j}$ through $m=n$ gives $[w^{2(n-j)}]T_n \ge 0$ and $L_m \ge 0$ ($0 \le m < n$), hence $A_{m+1}/A_m \le b_0/(2m+1)$ and $A_n \le b_0^n / (2n-1)!!$.
- Substituting into Eq. (3) at $m=n$ with $[w^0]T_n = 1$, $b_j \le 0$ ($1 \le j < n$), and $H_n > 0$ yields $0 < (2n+1)H_n \le b_0 A_n^2 + (2n+1)b_n$. Letting $\tau \downarrow 0$ completes the proof for every $n \ge 2$.

### Section 7: Sharpness (`proof.md` lines 311–354)
- Compressing multiplication by $X$ to $\mathbb{R}_{<n}[X]$ under the inner product of $\tan w$ yields a real symmetric operator $J$ satisfying $U J U^{-1} = -J$ under parity $U$. Thus $G(w) = w\langle 1, (I-wJ)^{-1}1\rangle$ is rational, odd, and Herglotz ($\Im G(w) > 0$ on $\mathbb{H}^+$).
- For $r+s < 2n$ ($0 \le r, s \le n$), at least one index is $< n$, so $\langle J^r 1, J^s 1\rangle = \mu_{r+s}^*$; at $r=s=n$, $J^n 1 = \Pi(X^n) = X^n - p_n^*$ gives $\|J^n 1\|^2 = \mu_{2n}^* - H_n^*$, hence $G(w) = \tan w - H_n^* w^{2n+1} + O(w^{2n+3})$ (`line 341`).
- Setting $B_* = (1+iG)/(1-iG)$ gives a rational Schur function unimodular on $\mathbb{R} \cup \{\infty\}$ (even if $0$ were an eigenvalue of $J$, $G(\infty) \in \{0, \infty\}$ gives $|B_*(\infty)| = 1$), so $B_*$ has no pole or zero at $\infty$ and equals its normalized upper half-plane Blaschke product with $B_*(0) = 1$. Rescaling $S(w) = e^{2i(1-a)w} B_*(aw)$ ($0 < a \le 1$) satisfies all channel hypotheses and attains $\sum_i \Im(z_i^{2n+1}) = -a^{2n+1}/[(2n-1)!!]^2$ (and $-1/[(2n-1)!!]^2$ at $a=1$).

---

## 3. Verbatim Replay & Independent Verification

All code was executed in single-threaded mode (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`) under Python 3.12.3 with assertions enabled (`-B`). Full sanitized logs are in `replay_output.txt`.

1. **Author replay (`#2053` commit `a7a5cfcb2de8826d2d7129c3a65c4649d51abb32`)**:
   - `python3 -B verify.py`: exit `0` (`real 3.84s`).
   - `python3 -B sharp.py`: exit `0` (`real 0.85s`).
   - Both outputs match `#2053`'s `check_output.txt` line-for-line verbatim.
   - Baseline `#1738` scripts (`verify.py` in `0.57s`, `controls.py` in `0.19s`) also replay with exit `0`.

2. **From-scratch independent verification (`independent_check.py`, pure Python 3.12 stdlib, `216.18s`, exit `0`)**:
   - **Module 1 (Binomial Cone Algebra)**: Verified exact pointwise polynomial product closure $B_k(m)B_\ell(m) = \sum_{j=\ell}^{k+\ell} c_{k,\ell,j} B_j(m)$ ($c_{k,\ell,j} > 0$) for all $861$ pairs $0 \le k \le \ell \le 40$, all $1,886$ steps each of Transformations 1 and 2 ($0 \le k \le 40, 0 \le m \le 45$), and geometric-series reciprocal closure for $1/(b_0-L)$ on prefix $M=18$.
   - **Module 2a (Dual-Number Derivative Eq. (2))**: Using $\sin/\cos$ power series (independent of the ODE) and exact Gram-Schmidt orthogonalization over $\mathbb{Q}[\varepsilon]/(\varepsilon^2)$, verified $\partial H_m / \partial b_j = [w^{2(m-j)}]T_m(w)$ across $229$ $(n, m, j)$ evaluations at orders $n = 4, 6, 10, 14$.
   - **Module 2b (All-Orders Recurrences & Cone Positivity, $n = 2 \dots 40$)**: Verified orthogonality, Eq. (3), Eq. (4), Eq. (5), $A_n \le b_0^n/(2n-1)!!$, and nonnegativity of all $35,617$ extracted binomial-cone coefficients $\alpha_{j,k} \ge 0$ of $R_{m,j}$ across pure-phase jets ($n = 2 \dots 40$), geometric and non-log-convex oscillatory negative jets ($n = 2 \dots 20$ and $n = 25, 30, 40$), and macroscopic Herglotz-derived negative jets ($n = 2 \dots 7$), cross-checked against direct Gram-Schmidt up to $n = 16$.
   - **Module 3 (Sharpness Section 7)**: Rebuilt $J$ and $(I-wJ)^{-1}$ independently from tridiagonal matrix minors (cross-checked against full $n \times n$ rational linear solves for $n \le 15$), confirmed $G(w) - \tan w = -H_n^* w^{2n+1} + O(w^{2n+3})$ identically for $n = 2 \dots 40$, and used 90-digit `Decimal` Aberth-Ehrlich root finding for $n = 2 \dots 12$ ($a = 1$ and $a = 7/13$) to verify $\sum_i \Im z_i = a$, $\sum_i \Im(z_i^{2n+1}) = -a^{2n+1}/[(2n-1)!!]^2$ to $< 10^{-65}$, $|S(w)| \le 1$, symmetry, and $O(|w|^{2n+1})$ matching.
   - **Module 4 (Random Channels, Physical Coated Spheres, & Adversarial Controls)**:
     - Verified $18$ random passive Herglotz + extended Jacobi-Blaschke channels ($n = 2 \dots 7$) to $< 10^{-65}$ accuracy.
     - Verified genuine physical coated PEC spheres (both TE and TM polarizations at $n=2$ with causal Lorentz $\epsilon(w), \mu(w)$ layers satisfying $\Im(wf(w)) > 0$ and $f(-\bar{w}) = \overline{f(w)}$) obey $|S(w)| \le 1$, $S(-\bar{w}) = \overline{S(w)}$, and $S(w) = e^{2iw} + O(|w|^5)$.
     - Confirmed adversarial violations when dropping $b_j \le 0$ ($n=2, 3$ zero multisets), passivity $|S| \le 1$ (negative-residue Herglotz perturbation), or low-frequency matching $a \le 1$.

---

## 4. Literature Check

Every cited reference was opened and verified directly from source documents:
- **Y. Kriman, A. Shlivinski, and Y. Hadad**, [*Broadband Absorption Bounds for Coated PEC Spheres: Curvature, Angular Momentum, and Localized Sources*](https://arxiv.org/pdf/2611.20479v1) (`arXiv:2611.20479v1`, 16 Nov 2026): Verified Conjecture 1 and Eq. (15) (p. 4), Section III (failure of pointwise $\Im z^5 \ge -(\Im z)^5$ at $z=1+i$), Section IV (Monte Carlo checks), Section VII (open challenge), and Appendix C (Theorem 1 for $n=1$ via Eqs. (C3)–(C12)).
- **A. Bernland, M. Gustafsson, and S. Nordebo**, [*Physical limitations on the scattering of electromagnetic vector spherical waves*](https://lup.lub.lu.se/search/files/6306972/1600503.pdf) (2010 technical report): Verified Sections 4.1 and 4.4 (`e^{i2ka}\tilde{S}_{\nu,\nu'}(k)` holomorphic and bounded by 1 in $\mathbb{C}^+$ under the $e^{-i\omega t}$ convention).
- **Physics Commons `#1738`** and pinned notes (`DelicateNorman/pc-open-questions-20261216` at `43e69ba348662668cb962509070e58d67369a7a2/sphere`): Verified problem statement, conventions, and order $2 \le n \le 10$ baseline certificates.
