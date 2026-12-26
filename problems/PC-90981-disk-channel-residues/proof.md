# Complete Proof of PC-90981: Modulo-Three Poisson Defect Law in a Narrow Hard-Disk Channel

## Statement and Main Result

Consider $N \ge 6$ even unit-diameter hard disks confined between parallel hard walls at separation $1.95$, so that the transverse center coordinates satisfy $y_i \in [0, h]$ with $h = 0.95$. Let $g_i > 0$ be the longitudinal gap from disk $i$ to disk $i + 1$ with $N$-periodic data ($u_0 = 0$, $u_{i+1} = u_i + g_i$, circumference $L = \sum_{i=0}^{N-1} g_i$), subject to the hard-core condition that every distinct pair of centers in the infinite periodic lift has Euclidean distance at least $1$. At dimensionless longitudinal force $p > 0$, the rooted partition integral is
$$
Z_N(p) = \int_{\mathrm{allowed}} e^{-pL} \prod_{i=0}^{N-1} dg_i\,dy_i.
$$
Set
$$
e = h - \frac{\sqrt{3}}{2}, \qquad \delta = 1 - \sqrt{1 - e^2}, \qquad \ell_* = \frac{1}{2} - \frac{\delta}{3}, \qquad \Delta = \frac{2\delta}{3},
$$
$$
E_j(t) = \sum_{a=0}^{\infty} \frac{t^{3a+j}}{(3a+j)!} \qquad (j \in \{0, 1, 2\}),
$$
and for $k \ge 1$ and $j \in \{1, 2\}$ define the interpolated ratio at common force $p$,
$$
R_{k, j}(p) = \frac{Z_{6k+2j}(p)}{Z_{6k}(p)^{1 - j/3}\, Z_{6k+6}(p)^{j/3}}.
$$

**Theorem 1 (Affirmative Resolution of PC-90981).** *There exists a unique strictly positive finite constant $c \in (0, \infty)$ such that, for every fixed real $x \in \mathbb{R}$ and both residues $j \in \{1, 2\}$,*
$$
\lim_{k \to \infty} R_{k, j}\!\left(\frac{\log(6k) + x}{\Delta}\right) = \frac{E_j(c e^{-x})}{E_0(c e^{-x})}.
$$
*Explicitly, $c = (c_A + c_B)/3$, where $c_A, c_B \in (0, \infty)$ are the normalized fluctuation matrix elements (defined in Section 3) of the two minimal two-disk insertion defects (`pwwww`, length $5$, and `pw`, length $2$) between the left and right Perron–Jentzsch eigenfunctions of the rescaled limiting bulk three-disk transfer operator $K_{\mathrm{bulk}}$. Numerically, $\lambda_{\mathrm{bulk}} \approx 8226$, $c_A \approx 15.12$, $c_B \approx 14.61$, and $c \approx 9.91$.*

### Proof Overview

Three structural mechanisms determine the answer:
1. **Zero anomalous pressure exponent ($\alpha_p = 0$).** Every active contact cone at the $6$-disk bulk minimizers (`pww`) and at both classes of minimal two-disk insertion defects (`pwwww` and `pwpww`) is full-dimensional with strictly positive linear coercivity in every coordinate direction (no soft/quadratic zero modes). Consequently, all continuous fluctuations around both bulk cells and isolated defects live on scale $O(1/p)$ ($p^{-2}$ per disk), so the relative fluctuation weight of a two-disk insertion defect scales as $p^0 e^{-p\Delta} (c_{\mathrm{def}} + o(1))$.
2. **Exact wall-reflection symmetry and mod-3 renewal phases.** Introducing wall-alternating coordinates $z_{2m} = y_{2m}$, $z_{2m+1} = h - y_{2m+1}$ converts $Z_N(p)$ (for every even $N \ge 6$) into $\operatorname{Tr}(\widetilde{U}_p^N)$, where the reflected one-disk transfer operator $\widetilde{U}_p$ commutes with wall reflection $R(z_0, z_1, g_0) = (h - z_0, h - z_1, g_0)$. In these coordinates, the two bulk sectors $\Omega_B$ and $\Omega_T = R(\Omega_B)$ are decoupled up to wall-flip defects ($A \ge 1$, excess $\ge 0.05 \gg \Delta$). Within each sector, a bulk half-cell (`pww`) is a length-$3$ return to the peak cross-section $q_0 = (e, 0, \frac{1}{2})$, while Motif A (`pwwww`) is a length-$5$ return and Motif B (`pw`) is a length-$2$ return. Because $5 \equiv 2 \pmod{3}$, both defect motifs carry the identical cube-root phase $\omega^{-5r} = \omega^{-2r} = \omega^r$ at $z = \omega^r$ ($\omega = e^{2\pi i/3}$).
3. **Exact mod-3 Schur complement and Grushin spectral perturbation.** Using a two-ball concentric cross-section $V_{\mathrm{core}} = B_{\varepsilon_1}(q_0) \subset B_{R_{\mathrm{shell}}}(q_0)$ ($\varepsilon_1 \ll R_{\mathrm{shell}}$), we decompose the first-return operator family $\mathcal{F}_p^{\pm}(\lambda)$ into its exact mod-3 bulk part $\mathcal{F}_p^{(0)}(\lambda) = \sum_{s \ge 1} \lambda^{-3s} F_{3s}^{\mathrm{same}}(p)$ and the defect/flip remainder $D_p^{\pm}(\lambda)$. Defining $\Lambda(p) > 0$ as the exact nonlinear root where $\mathcal{F}_p^{(0)}(\Lambda(p))$ has leading eigenvalue $1$ absorbs all $O(1/p^k)$ bulk nonlinearities identically to all orders. Under an explicit similarity conjugation $D_p(u) = \exp(\frac{1}{2} A + \frac{\alpha}{2} t)$, the rescaled nonlinear bulk operator converges in Hilbert–Schmidt norm to a compact strictly positive operator $\widetilde{K}_{\mathrm{bulk}}$ with a strict spectral gap ($\rho_{\mathrm{bulk}} \approx 0.805 < 1$). Applying the exact scalar Grushin equation and Rouché's theorem yields the six leading eigenvalues $\lambda_{\pm, r}(p)/\Lambda(p) = \omega^r(1 + c \omega^r e^{-p\Delta} + o(e^{-p\Delta}))$ ($r = 0, 1, 2$) together with a uniform resolvent bound on $|\lambda| = \rho_1 \Lambda(p)$ ($\rho_1 < 1$ independent of $p$). Because $p = O(\log k)$ at the transition scale, the trace-norm contribution of all remaining eigenvalues decays exponentially in $k$ ($O(e^{8p} \rho_1^{6k}) = O(k^{8/\Delta} \rho_1^{6k}) \to 0$), establishing Theorem 1.

---

## 1. Wall-Alternating Coordinates, Reflected One-Disk Transfer Operator, and Symmetry Decomposition

Let $b(t) := \sqrt{1 - t^2}$ for $|t| \le 1$, and $f(z) := b(h - z) = \sqrt{1 - (h - z)^2}$ for $z \in [0, h]$. Recall the exact geometric constants (certified by outward-rounded rational interval arithmetic in `verify_all.py`):
$$
\begin{aligned}
e &= 0.083974596216\ldots, & \delta &= 0.003532104285\ldots, & \alpha &:= \frac{e}{1 - \delta} = 0.084272254607\ldots,\\
\ell_* &= 0.498822631905\ldots, & \Delta &= 0.002354736190\ldots, & m &= \frac{1}{2}\Big(h - \sqrt{1 - (\tfrac{1}{2} - \delta)^2}\Big) = 0.040972458096\ldots,\\
\delta_m &= 1 - \sqrt{1 - m^2}, & \Delta_2 &= \frac{4\delta}{3} - 2\delta_m = 0.003030024922\ldots = 1.28677893\ldots\,\Delta.
\end{aligned}
$$
Moreover, $a_0 := b(h/2) = \sqrt{1 - 0.475^2} > 0.879$ and $f(0) = \sqrt{1 - 0.95^2} > 0.312$.

### Lemma 1.1 (Nearest/Next-Nearest Sufficiency and Wall-Alternating Change of Variables)
*For every even $N \ge 6$:*
1. *(Zhang–Cui [ZC], Section 12) A periodic configuration $(y_i, g_i)_{i=0}^{N-1}$ with $y_i \in [0, h]$ and $g_i > 0$ satisfies all Euclidean hard-core exclusions in the infinite periodic lift if and only if it satisfies all nearest-neighbor (NN) and next-nearest-neighbor (NNN) exclusions:*
   $$
   g_i \ge b(y_{i+1} - y_i), \qquad g_i + g_{i+1} \ge b(y_{i+2} - y_i) \qquad (\forall i \in \mathbb{Z}/N\mathbb{Z}).
   $$
   *Proof.* Every gap satisfies $g_i \ge b(h) = f(0) > 0.312$. Among any three consecutive disks $(i, i+1, i+2)$, two lie in the same half-strip $[0, h/2]$ or $[h/2, h]$, so their longitudinal separation is at least $a_0 > 0.879$ under the NN and NNN constraints. Adding any third gap gives longitudinal separation at least $a_0 + f(0) > 1.19 > 1$, so all pairs at index distance $\ge 3$ automatically have Euclidean distance $> 1$. $\square$
2. *Define the wall-alternating coordinates $z_i := y_i$ for $i$ even and $z_i := h - y_i$ for $i$ odd. Since $N$ is even, $(y_i) \mapsto (z_i)$ is an orientation-preserving bijection of $[0, h]^N$ with unit Jacobian, under which*
   $$
   |y_{i+1} - y_i| = |h - z_i - z_{i+1}|, \qquad |y_{i+2} - y_i| = |z_{i+2} - z_i| \qquad (\forall i \in \mathbb{Z}/N\mathbb{Z}).
   $$
   *Consequently, $Z_N(p)$ is given by the exact integral*
   $$
   Z_N(p) = \int_{[0, h]^N} \prod_{i=0}^{N-1} dz_i \int_{\substack{g_i \ge b(h - z_i - z_{i+1}) \\ g_i + g_{i+1} \ge b(z_{i+2} - z_i)}} e^{-p\sum_{i=0}^{N-1} g_i} \prod_{i=0}^{N-1} dg_i.
   $$

### Reflected One-Disk Transfer Operator and Trace Class Representation

Define the one-disk state space and finite Borel measure
$$
\Omega := \big\{(z_0, z_1, g_0) \in [0, h]^2 \times (0, \infty) : g_0 \ge b(h - z_0 - z_1)\big\}, \qquad d\mu_p(z_0, z_1, g_0) := e^{-p g_0}\,dz_0\,dz_1\,dg_0.
$$
Note that $\mu_p(\Omega) \le h^2 \int_{f(0)}^\infty e^{-p g}\,dg = h^2 p^{-1} e^{-p f(0)} < \infty$. On $L^2(\Omega, \mu_p)$, define the reflected one-disk transfer operator $\widetilde{U}_p$ by
$$
(\widetilde{U}_p \varphi)(z_0, z_1, g_0) := \int_0^h dz_2 \int_{\max\big(b(h - z_1 - z_2),\, b(z_2 - z_0) - g_0\big)}^\infty \varphi(z_1, z_2, g_1)\,e^{-p g_1}\,dg_1.
$$
Let $R: \Omega \to \Omega$ be the wall-reflection involution $R(z_0, z_1, g_0) := (h - z_0, h - z_1, g_0)$. Since $|h - (h-z_1) - (h-z_2)| = |h - z_1 - z_2|$ and $|(h-z_2) - (h-z_0)| = |z_2 - z_0|$, the induced unitary involution $(R\varphi)(s) := \varphi(R(s))$ on $L^2(\Omega, \mu_p)$ satisfies $R^2 = I$ and $R \widetilde{U}_p = \widetilde{U}_p R$. Hence $L^2(\Omega, \mu_p) = H_+ \oplus H_-$ decomposes orthogonally into $R$-even and $R$-odd invariant subspaces $H_\pm := \{\varphi \in L^2(\Omega, \mu_p) : R\varphi = \pm \varphi\}$.

### Lemma 1.2 (Norm, Hilbert–Schmidt, Trace-Class, and Lidskii Representation)
*For every $p > 0$:*
1. $\|\widetilde{U}_p\|_{L^2(\mu_p)} \le h p^{-1} e^{-p f(0)}$.
2. $\widetilde{U}_p^2$ is a strictly positive Hilbert–Schmidt integral operator on $L^2(\Omega, \mu_p)$ with kernel (relative to $d\mu_p(s')$)
   $$
   K_p^{(2)}\big((z_0, z_1, g_0), (z_2, z_3, g_2)\big) = \frac{1}{p}\exp\!\Big(-p \max\big\{b(h - z_1 - z_2),\, b(z_2 - z_0) - g_0,\, b(z_3 - z_1) - g_2\big\}\Big),
   $$
   satisfying $\|\widetilde{U}_p^2\|_{\mathrm{HS}} \le h^2 p^{-2} e^{-2 p f(0)}$.
3. $\widetilde{U}_p^4 = (\widetilde{U}_p^2)^2$ is trace class with $\|\widetilde{U}_p^4\|_1 \le \|\widetilde{U}_p^2\|_{\mathrm{HS}}^2 \le h^4 p^{-4} e^{-4 p f(0)}$. For every even $N \ge 6$, $\widetilde{U}_p^N$ is trace class and
   $$
   Z_N(p) = \operatorname{Tr}(\widetilde{U}_p^N) = \operatorname{Tr}\!\big((\widetilde{U}_p|_{H_+})^N\big) + \operatorname{Tr}\!\big((\widetilde{U}_p|_{H_-})^N\big) = \sum_{i} \lambda_i(p)^N,
   $$
   where $\{\lambda_i(p)\}$ are the nonzero eigenvalues of $\widetilde{U}_p$ counted with algebraic multiplicity.

*Proof.* (1) By Cauchy–Schwarz in $(z_2, g_1)$ against $e^{-p g_1} dz_2 dg_1$,
$$
|(\widetilde{U}_p \varphi)(z_0, z_1, g_0)|^2 \le \left(\int_0^h dz_2 \int_{f(0)}^\infty e^{-p g_1}\,dg_1\right) \left(\int_0^h dz_2 \int_{b(h-z_1-z_2)}^\infty |\varphi(z_1, z_2, g_1)|^2 e^{-p g_1}\,dg_1\right).
$$
Integrating against $d\mu_p(z_0, z_1, g_0)$ bounds the $(z_0, g_0)$-integral by $h p^{-1} e^{-p f(0)}$ and yields the exact $L^2(\mu_p)$ norm of $\varphi$ from the $(z_1, z_2, g_1)$-integral, giving $\|\widetilde{U}_p\|^2 \le (h p^{-1} e^{-p f(0)})^2$.
(2) Applying $\widetilde{U}_p$ twice and integrating out $g_1$ analytically yields the stated kernel $K_p^{(2)}$, which satisfies $e^{-p}/p \le K_p^{(2)}(s, s') \le e^{-p f(0)}/p$ everywhere on $\Omega^2$; integrating $|K_p^{(2)}|^2$ against $d\mu_p(s) d\mu_p(s')$ gives $\|\widetilde{U}_p^2\|_{\mathrm{HS}}^2 \le (p^{-1} e^{-p f(0)})^2 \mu_p(\Omega)^2 \le h^4 p^{-4} e^{-4 p f(0)}$.
(3) Since the product of two Hilbert–Schmidt operators is trace class with $\|AB\|_1 \le \|A\|_{\mathrm{HS}} \|B\|_{\mathrm{HS}}$, $\widetilde{U}_p^4$ is trace class. Because $K_p^{(2)}$ is continuous and bounded on $\Omega^2$, factoring $\widetilde{U}_p^N = (\widetilde{U}_p^2)^{N/2}$ and applying Fubini's theorem shows that $\operatorname{Tr}(\widetilde{U}_p^N)$ equals the exact cyclic integral in Lemma 1.1(2); Lidskii's theorem equates $\operatorname{Tr}(\widetilde{U}_p^N)$ to $\sum_i \lambda_i(p)^N$. $\square$

---

## 2. Exact Periodic Length Bounds, $N$-Uniform Defect Coercivity, and Linearized Cones

We record the exact periodic length theorem and bulk coercivity inequality proved by Zhang and Cui ([ZC], Sections 2–10), whose rational inequalities are also independently verified in `verify_all.py`:

### Proposition 2.0 (Summary of Exact Periodic Minima and Bulk Coercivity [ZC])
For every allowed periodic configuration of even length $N = 6k + r$ ($k \ge 1$, $r \in \{0, 2, 4\}$), assign each disk $i$ to its nearer wall with offset $z_i^{\mathrm{near}} := \min(y_i, h - y_i) \in [0, h/2]$, clipped offset $z_i' := \min(z_i^{\mathrm{near}}, e)$, and $q_i := d(z_i')$ where $d(z) := 1 - \sqrt{1 - z^2}$. Let $R_i := \ell_i - 1 + |d(z_i^{\mathrm{near}}) - d(z_{\mathrm{next}}^{\mathrm{near}})| \ge (\ell_i - 1)_+$ on each row edge of length $\ell_i$, $R := \sum R_i$, $B := \sum (\ell_i - 1)_+$, $A$ be the number of consecutive same-row pairs in the full cyclic order (satisfying $A \le 2B \le 2R$), $G$ be the number of peak groups, $D$ be the number of two-peak groups (doublets), $b_i \ge 1$ be the counts of non-peaks between successive groups, and $T := \sum_{\text{single peaks}} (\delta - q_i) \ge 0$. Then:
1. *(Row-peak budget, [ZC] Sec. 6)* When both rows are nonempty,
   $$
   \begin{aligned}
   2L &\ge N - 2\delta G + 0.27 R + 2T, \qquad G \le \lfloor N/3 \rfloor + A,\\
   2L &\ge N - 2\delta \lfloor N/3 \rfloor + 0.25 R + 2T,\\
   2(L - N\ell_*) &\ge 0.25 R + 2T + \frac{2\delta}{3}\left(D + \sum_{i=1}^G (b_i - 2)_+\right).
   \end{aligned}
   $$
   When one row is empty, $L \ge N a_0 \ge N\ell_* + 0.38 N$.
2. *(Exact minima and minimizers, [ZC] Secs. 2, 6–9)* The exact minimum of $L - N\ell_*$ is $0$ ($r = 0$), $\Delta$ ($r = 2$), and $\Delta_2 = 1.2867789\ldots\,\Delta$ ($r = 4$). The sets of rooted minimizers have exact cardinalities $6$, $4N$, and $2N$, respectively, all with strictly alternating rows ($A = 0$):
   - $r = 0$: cyclic shifts and wall reflections of `(pww)^{2k}` (offsets $p = e$, $w = 0$; gaps $a = \frac{1}{2}$, $b = \frac{1}{2} - \delta$, $a$).
   - $r = 2$: cyclic shifts and wall reflections of **Motif A** `(pww)^{2k-1} pwwww` (five-gap defect $(a, b, 1-b, b, a)$) and **Motif B** `(pww)^{2k-1} pwpww` (five-gap defect $(a, a, a, b, a)$).
   - $r = 4$: cyclic shifts and wall reflections of **Motif C** `(pww)^{2k-1} pwwssww` (offset $s = m$).
3. *(Uniform bulk coercivity, [ZC] Sec. 10, Eq. (1))* There exists an absolute constant $C_{\mathrm{bulk}} > 0$ independent of $N$ such that
   $$
   \sum_{i=0}^{N-1} \Big[\operatorname{dist}\big(z_i^{\mathrm{near}}, \{0, e\}\big) + \operatorname{dist}\big(g_i, \{\tfrac{1}{2}, \tfrac{1}{2} - \delta\}\big)\Big] \le C_{\mathrm{bulk}}\,(L - N\ell_*). \tag{2.1}
   $$

For our two-ball concentric argument we also need an $N$-uniform coercivity estimate around the $N = 6k + 2$ minimizers (controlling deviations by $u := L - (N\ell_* + \Delta)$ rather than by $L - N\ell_* = \Delta + u$).

### Lemma 2.1 ($N$-Uniform Coercivity Around the $N \equiv 2 \pmod{6}$ Minimizers)
*There exist absolute constants $u_0 > 0$ and $C_{\mathrm{def}} > 0$, independent of $k \ge 1$, such that every allowed periodic configuration of length $N = 6k + 2$ satisfying $u := L - (N\ell_* + \Delta) \le u_0$ lies within $\ell^\infty$-distance $C_{\mathrm{def}}\, u$ (in every transverse coordinate $y_i$ and every gap $g_i$) of one of the $4N$ Motif A or Motif B minimizers.*

*Proof.* For $N = 6k + 2$ we have $\lfloor N/3 \rfloor = 2k$ and $N - 4k\delta = 2(N\ell_* + \Delta)$. For $u \le 10^{-4}$, one row cannot be empty (else $L - N\ell_* \ge 0.38 N \gg \Delta + u_0$). Proposition 2.0(1) directly yields
$$
2u = 2L - (N - 4k\delta) \ge 0.25 R + 2T, \qquad 2u \ge 2\delta(2k - G) + 0.27 R + 2T.
$$
Hence $R \le 8u$, $B \le R \le 8u$, $A \le 2B \le 16u < 1$ (for $u_0 < 1/16$), so $A = 0$ and the rows strictly alternate. Consequently $G \le 2k$ and $2\delta(2k - G) \le 2u$, so for $u_0 < \delta$ we have $G = 2k$ identically. Because $A = 0$, every inter-group non-peak count satisfies $b_i \ge 2$, and the identity $N = 6k + 2 = 3G + D + \sum_{i=1}^G (b_i - 2)$ gives
$$
D + \sum_{i=1}^{2k} (b_i - 2) = 2. \tag{2.2}
$$
We control all peak heights, doublets, and spacings in terms of $u$:

*Step 1 (Controlling peak heights and adjacent gaps).* For every single peak $i$, $T \le u$ gives $\delta - q_i \le u$, and since $2f(z_i^{\mathrm{near}}) \le 1 + R_{i-1} \le 1 + 8u$, convexity of $d$ on $[0, e]$ and strict positivity of $f'$ on $[e, h/2]$ give $|z_i^{\mathrm{near}} - e| \le C_1 u$. Its two adjacent gaps satisfy $g_{i-1}, g_i \ge f(z_i^{\mathrm{near}}) \ge \frac{1}{2} - C_2 u$ and $g_{i-1} + g_i \le 1 + R_{i-1} \le 1 + 8u$, forcing $|g_{i-1} - \frac{1}{2}|, |g_i - \frac{1}{2}| \le C_3 u$. Since $g_i \ge f(z_i^{\mathrm{near}} + z_{i+1}^{\mathrm{near}})$ and $g_{i-1} \ge f(z_{i-1}^{\mathrm{near}} + z_i^{\mathrm{near}})$, both immediate neighbors satisfy $z_{i\pm 1}^{\mathrm{near}} \le C_4 u$.

*Step 2 (Ruling out non-trivial doublets).* Suppose a doublet $(i, i+1)$ occurs with clipped offsets $x \ge y > 0$. By the row-variation identity $2L \ge N + R - 2\sum_{\text{peaks}} d(z_j)$ and charging offsets above $e$ (at rate $\le 2/3$ of $B$), any missing peak height relative to $\delta$ adds directly to $2u$, giving $d(x) + d(y) \ge \delta - C_5 u$. On the other hand, the opposite-row interval containing the larger peak satisfies $\ell \ge f(x) + f(x + y)$ and $\ell - 1 \le R \le 8u$.
- If $y \ge e/10$, then on $\{x \ge y \ge e/10,\; d(x) + d(y) \ge \delta\}$ the strict increase of $d(z)/z^2$ forces $x^2 + y^2 > e^2$ on a compact set, where [ZC] Section 5 proves $f(x) + f(x + y) - 1 \ge c_{\mathrm{dbl}} > 0$ uniformly; by continuity, for small $u_0$ this contradicts $\ell - 1 \le 8u$.
- If $0 < y < e/10$, then $d(x) \ge \delta - d(y) - C_5 u$ implies $e - x \le \frac{y^2}{2e(1-\delta)} + C_6 u \le \frac{y}{15} + C_6 u$. By concavity of $f$ on $[0, 2e]$ ($f'(e) = \sqrt{3}$), $f(x) + f(x + y) - 1 \ge 1.45(y - 2.42(e - x)) \ge 1.2 y - C_7 u$, forcing $y \le C_8 u$ and $|x - e| \le C_8 u$. Thus the smaller disk in any doublet is within $O(u)$ of the wall ($0$), and its neighbor is a full peak within $O(u)$ of $e$. Reclassifying any such $O(u)$ disk as a non-peak removes all doublets ($D = 0$), preserves $G = 2k$ (now with $2k$ full peaks satisfying $|z_i^{\mathrm{near}} - e| \le C_9 u$), and keeps every inter-peak spacing $\ge 3$ with $\sum_{i=1}^{2k} (s_i - 3) = 2$ (where $s_i = b_i + 1 \ge 3$ is the index distance between successive peaks).

*Step 3 (Classifying spacings and gaps).* From $\sum_{i=1}^{2k} (s_i - 3) = 2$ with $s_i \ge 3$, either:
- **Case (a): two spacings equal $4$** and all other spacings equal $3$. On a spacing-$4$ segment $(p_0, w_1, u_2, w_3, p_4)$ with $p_0, p_4 = e + O(u)$ and $w_1, w_3 = O(u)$, Step 1 gives $g_0, g_3 = \frac{1}{2} + O(u)$. The row edge $(1, 3)$ gives $g_1 + g_2 = 1 + O(u)$ (since $R \le 8u$ and $w_1, w_3 = O(u)$), while the outer row edges $(0, 2)$ and $(2, 4)$ satisfy $g_0 + g_1 \le 1 - (d(e) - d(u_2)) + O(u)$ and $g_2 + g_3 \le 1 - (d(e) - d(u_2)) + O(u)$ (for $u_2 \le e$). Adding gives $2 + O(u) = g_0 + (g_1 + g_2) + g_3 \le 2 - 2(d(e) - d(u_2)) + O(u)$, forcing $u_2 = e + O(u)$ (and $g_1, g_2 = \frac{1}{2} + O(u)$). On the row containing $(0, 2, 4)$, the offsets $(e + O(u), e + O(u), e + O(u))$ have total variation $O(u)$ across both edges rather than dropping to $0$ between $0$ and $4$. Hence the row total-variation sum $2\sum_{\mathrm{peaks}} d(z_i)$ loses at least $2\delta - O(u)$ relative to $2\delta(2k)$, yielding $2L \ge N - 2\delta(2k - 1) - O(u) = 2(N\ell_* + \Delta) + 2\delta - O(u)$, which contradicts $u \le u_0$ for small $u_0$.
- **Case (b): one spacing equals $5$** and all remaining $2k - 1$ spacings equal $3$. On every spacing-$3$ segment, Step 1 determines both endpoint peaks ($e + O(u)$), both interior offsets ($O(u)$), and all three gaps $(a, b, a) + O(u)$ via the row equations $g_j + g_{j+1} = 1 - |d(z_{j+2}) - d(z_j)| + R_j$. On the unique spacing-$5$ segment $(p_0, w_1, u_2, v_3, w_4, p_5)$ with $p_0, p_5 = e + O(u)$ and $w_1, w_4 = O(u)$, the row edges $(0, 2)$ and $(3, 5)$ have strict-convexity remainders $R_0, R_3 \le 8u$:
  $$
  d(|e - u_2|) \le |d(e) - d(u_2)| \le d(|e - u_2|) + 8u.
  $$
  Since $d(|e - z|) - |d(e) - d(z)|$ vanishes only at $z \in \{0, e\}$ with strictly positive one-sided derivatives $\pm\alpha$ at $0^+$ and $e^-$ (and strictly positive lower bound away from $\{0, e\}$), we obtain $\operatorname{dist}(u_2, \{0, e\}) \le C_{10} u$ and likewise $\operatorname{dist}(v_3, \{0, e\}) \le C_{10} u$. They cannot both be within $C_{10} u$ of $e$, since then $g_2 \ge f(u_2 + v_3) = f(2e) - O(u) > 0.62$, while $g_1 + g_2 \le 1 + O(u)$ and $g_1 \ge f(u_2) = \frac{1}{2} - O(u)$ force $g_2 \le \frac{1}{2} + O(u)$, a contradiction. The three surviving choices $(u_2, v_3) \approx (0, 0)$, $(e, 0)$, or $(0, e)$ uniquely determine all five gaps via the row equations up to $O(u)$, corresponding precisely to Motif A (`pwwww`) and the two cyclic/reversed orientations of Motif B (`pwpww`). $\square$

### Lemma 2.2 (Full-Dimensionality and Strict Linear Coercivity of Local Cones; $\alpha_p = 0$)
*At every minimizer of Bulk ($N = 6k$), Motif A ($N = 6k+2$), Motif B ($N = 6k+2$), and Motif C ($N = 6k+4$), the linearized feasibility cone of first-order variations $(\delta z_i, \delta g_i)$ has nonempty interior (full dimension $2N$) and satisfies $\sum_{i=0}^{N-1} \delta g_i \ge c_{\mathrm{cone}} \max_i (|\delta z_i| + |\delta g_i|)$ for a strictly positive constant $c_{\mathrm{cone}} > 0$ (no zero-cost linearized directions exist).*

*Proof.* Increasing all wall offsets by $+0.1$ (moving strictly off the walls) and all gaps by $+1.0$ strictly satisfies every active wall, NN, and NNN inequality with margin $\ge 0.1$, proving full dimensionality $2N$. Strict linear coercivity follows immediately from Proposition 2.0(3) (for Bulk) and Lemma 2.1 (for Motif A and Motif B), and is independently verified explicitly by linear programming in `verify_all.py` (Check 2: minimum linear slope $\ge 0.092$ for Bulk, $\ge 0.080$ for Motif A, $\ge 0.082$ for Motif B, $\ge 0.061$ for Motif C). Consequently, every fluctuation coordinate around both bulk cells and two-disk defects scales as $O(1/p)$ ($p^{-2}$ per disk), with zero anomalous pressure power ($\alpha_p = 0$). $\square$

---

## 3. Limiting Rescaled Operators $(K_{\mathrm{bulk}}, K_A, K_B)$ and Conjugated Hilbert–Schmidt Theory

Rescale the one-disk state $s = (z_0, z_1, g_0)$ near the bulk peak state $q_0 = (e, 0, \frac{1}{2}) \in \Omega_B$ by
$$
z_0 = e + \frac{\xi}{p}, \qquad z_1 = \frac{\eta}{p}, \qquad g_0 = \frac{1}{2} + \frac{\gamma}{p}.
$$
Since $f'(e) = \frac{h - e}{\sqrt{1 - (h-e)^2}} = \frac{\sqrt{3}/2}{1/2} = \sqrt{3}$ and $b'(e) = -\frac{e}{\sqrt{1 - e^2}} = -\alpha$, the linearized state domain at $q_0$ is
$$
\mathcal{D}_0 := \big\{(\xi, \eta, \gamma) \in \mathbb{R} \times [0, \infty) \times \mathbb{R} : \gamma \ge \sqrt{3}(\xi + \eta)\big\}.
$$
Introduce the **unit-Jacobian coordinates** $(A, \eta, t) \in \mathbb{R} \times [0, \infty) \times [0, \infty)$ on $\mathcal{D}_0$:
$$
A := \alpha \xi + \gamma \in \mathbb{R}, \qquad \xi_{\max}(A, \eta) := \frac{A - \sqrt{3}\eta}{\alpha + \sqrt{3}}, \qquad t := \xi_{\max}(A, \eta) - \xi \ge 0. \tag{3.1}
$$
Equivalently, $\xi = \xi_{\max}(A, \eta) - t$ and $\gamma = A - \alpha \xi = \frac{\sqrt{3} A + \alpha \sqrt{3} \eta}{\alpha + \sqrt{3}} + \alpha t$, with $|\det \frac{\partial(\xi, \eta, \gamma)}{\partial(A, \eta, t)}| = 1$.

### Explicit Limiting Transfer Kernels

Let $u = (\xi_0, \eta_1, \gamma_0)$ and $u' = (\xi', \eta', \gamma')$ lie in $\mathcal{D}_0$, with $(A_0, \eta_1, t_0)$ and $(A', \eta', t')$ their coordinates under (3.1). Expanding the NN and NNN constraints to first order in $1/p$ around each minimal motif yields three explicit limiting integral operators on $\mathcal{D}_0$:

1. **Bulk three-step operator $K_{\mathrm{bulk}}$ (`p w w p`, $3$ disks, excess $0$):**
   Intermediate variables are $\zeta_2 \ge 0$ ($z_2 = \zeta_2/p$), $\gamma_1 \in \mathbb{R}$ ($g_1 = b + \gamma_1/p$), and $\gamma_2 \in \mathbb{R}$ ($g_2 = a + \gamma_2/p$), subject to the four active constraints:
   - NNN $(0, 2)$: $\gamma_0 + \gamma_1 \ge \alpha(\zeta_2 - \xi_0) \iff \gamma_1 \ge \alpha \zeta_2 - A_0 =: P$,
   - NNN $(1, 3)$: $\gamma_1 + \gamma_2 \ge \alpha(\eta_1 - \xi') =: Q$,
   - NN $(2, 3)$: $\gamma_2 \ge \sqrt{3}(\zeta_2 + \xi')$,
   - NNN $(2, 4)$: $\gamma_2 + \gamma' \ge 0$.
   Integrating out $\gamma_1 \ge \max(P, Q - \gamma_2)$ and then $\gamma_2 \ge M_2 := \max(\sqrt{3}(\zeta_2 + \xi'), -\gamma')$ in closed form gives
   $$
   I_2(P, Q, M_2) := \int_{M_2}^{\infty} e^{-\gamma_2 - \max(P, Q - \gamma_2)}\,d\gamma_2 = \big(1 + (Q - P - M_2)_+\big)\exp\!\big(-\max(Q, P + M_2)\big),
   $$
   and hence
   $$
   K_{\mathrm{bulk}}(u, u') = e^{-\gamma'} \int_0^{\infty} I_2\Big(\alpha \zeta_2 - A_0,\; \alpha(\eta_1 - \xi'),\; \max\big(\sqrt{3}(\zeta_2 + \xi'), -\gamma'\big)\Big)\,d\zeta_2. \tag{3.2}
   $$
   Observe that $K_{\mathrm{bulk}}(u, u')$ is independent of $t_0$ (depending on $u$ only through $(A_0, \eta_1)$) and depends on $u'$ through $(A', \eta', t')$.

2. **Motif A five-step operator $K_A$ (`p w w w w p`, $5$ disks, excess $\Delta$):**
   Intermediate variables are $\zeta_2, \zeta_3, \zeta_4 \ge 0$ and $\gamma_1, \gamma_2, \gamma_3, \gamma_4 \in \mathbb{R}$ ($g_1 = b + \gamma_1/p$, $g_2 = (1-b) + \gamma_2/p$, $g_3 = b + \gamma_3/p$, $g_4 = a + \gamma_4/p$), subject to $\gamma_1 \ge \alpha \zeta_2 - A_0 =: L_1$, $\gamma_1 + \gamma_2 \ge 0$, $\gamma_2 + \gamma_3 \ge 0$, $\gamma_3 \ge \alpha \zeta_3 - (\alpha \xi' + \gamma_4) =: L_3$, $\gamma_4 \ge \sqrt{3}(\zeta_4 + \xi')$, and $\gamma_4 + \gamma' \ge 0$. Integrating $(\gamma_1, \gamma_2, \gamma_3)$ in closed form yields $(2 + |L_1 - L_3|) e^{-\max(L_1, L_3)}$. Next, integrating $(\zeta_2, \zeta_3) \in [0, \infty)^2$ via $u_1 = \alpha \zeta_2 - A_0 \ge -A_0$, $u_3 = \alpha \zeta_3 - B_3 \ge -B_3$ ($B_3 := \alpha \xi' + \gamma_4$) yields the exact closed form
   $$
   \frac{1}{\alpha^2} J(-A_0, -B_3), \qquad J(a, b) := \left(6 + 3|a - b| + \frac{1}{2}(a - b)^2\right) e^{-\max(a, b)}.
   $$
   Finally, integrating $\zeta_4 \in [0, \gamma_4/\sqrt{3} - \xi']$ at fixed $\gamma_4 \ge G_{4,\min} := \max(\sqrt{3}\xi', -\gamma')$ gives
   $$
   K_A(u, u') = \frac{e^{-\gamma'}}{\alpha^2} \int_{\max(\sqrt{3}\xi', -\gamma')}^{\infty} \left(\frac{\gamma_4}{\sqrt{3}} - \xi'\right) e^{-\gamma_4} J\big(-A_0,\; -(\alpha \xi' + \gamma_4)\big)\,d\gamma_4. \tag{3.3}
   $$

3. **Motif B two-step operator $K_B$ (`p w p`, $2$ disks, excess $\Delta$):**
   The sole intermediate variable is $\gamma_1 \in \mathbb{R}$ ($g_1 = a + \gamma_1/p$), constrained by NN $(1, 2)$ ($\gamma_1 \ge \sqrt{3}(\eta_1 + \xi')$), NNN $(0, 2)$ ($\gamma_0 + \gamma_1 \ge 0$), and NNN $(1, 3)$ ($\gamma_1 + \gamma' \ge 0$). Integrating $\gamma_1$ in one line yields
   $$
   K_B(u, u') = \exp\!\Big(-\gamma' - \max\big(\sqrt{3}(\eta_1 + \xi'),\; -\gamma_0,\; -\gamma'\big)\Big). \tag{3.4}
   $$

### Theorem 3.1 (Exponential Decay, Hilbert–Schmidt Compactness, and Spectral Gap)
*Fix $\beta := \frac{\alpha}{100}$ and define the similarity conjugation weight $D_\beta(u) := \exp\big(\frac{1}{2} A + \beta t\big)$ on $\mathcal{D}_0$. Set $\widetilde{K}_{\mathrm{bulk}}(u, u') := D_\beta(u)^{-1} K_{\mathrm{bulk}}(u, u') D_\beta(u')$, $\widetilde{K}_A := D_\beta^{-1} K_A D_\beta$, and $\widetilde{K}_B := D_\beta^{-1} K_B D_\beta$. Let*
$$
\gamma_1 := \frac{\sqrt{3} - \alpha}{\sqrt{3} + \alpha} > 0.9072, \qquad c_{\mathrm{HS}} := \frac{\alpha}{2(\sqrt{3} - \alpha)} > 0.02557, \qquad c_{\mathrm{env}} := \frac{\alpha}{200} > 4.2 \times 10^{-4}.
$$
*Then there exists a constant $C > 0$ such that for all $u = (A_0, \eta_1, t_0)$ and $u' = (A', \eta', t')$ in $\mathcal{D}_0$:*
1. *(Hilbert–Schmidt envelope for $\widetilde{K}_{\mathrm{bulk}}$)*
   $$
   0 < \widetilde{K}_{\mathrm{bulk}}(u, u') \le C \exp\!\Big(-c_{\mathrm{env}}\big(|A_0| + |A'| + \eta_1 + \eta' + t_0 + t'\big)\Big). \tag{3.5}
   $$
   *Hence $\widetilde{K}_{\mathrm{bulk}}$ is a strictly positive, continuous Hilbert–Schmidt integral operator on $L^2(\mathcal{D}_0)$. By Jentzsch's theorem, $\widetilde{K}_{\mathrm{bulk}}$ has an algebraically simple, strictly positive leading eigenvalue $\lambda_{\mathrm{bulk}} > 0$, strictly positive left and right eigenfunctions $\tilde{\ell}_0, \tilde{r}_0 \in L^2(\mathcal{D}_0)$ satisfying $\tilde{\ell}_0(u), \tilde{r}_0(u) \le C e^{-c_{\mathrm{env}}(|A| + \eta + t)}$, and a strict spectral gap*
   $$
   \rho_{\mathrm{bulk}} := \frac{1}{\lambda_{\mathrm{bulk}}} \sup\big\{|\lambda| : \lambda \in \sigma(\widetilde{K}_{\mathrm{bulk}}) \setminus \{\lambda_{\mathrm{bulk}}\}\big\} < 1.
   $$
2. *(Hilbert–Schmidt regularity of defect kernels)* *Both $\widetilde{K}_{\mathrm{bulk}} \widetilde{K}_A$ and $\widetilde{K}_{\mathrm{bulk}} \widetilde{K}_B \widetilde{K}_{\mathrm{bulk}}$ are strictly positive Hilbert–Schmidt integral operators on $L^2(\mathcal{D}_0)$ with uniform exponential decay in all six coordinates $(A_0, \eta_1, t_0, A', \eta', t')$.*
3. *(Strict positivity and finiteness of the limiting Poisson constant)* *The normalized defect matrix elements*
   $$
   c_A := \frac{\langle \tilde{\ell}_0,\, \widetilde{K}_A \tilde{r}_0 \rangle}{\lambda_{\mathrm{bulk}}^{5/3} \langle \tilde{\ell}_0, \tilde{r}_0 \rangle}, \qquad c_B := \frac{\langle \tilde{\ell}_0,\, \widetilde{K}_B \tilde{r}_0 \rangle}{\lambda_{\mathrm{bulk}}^{2/3} \langle \tilde{\ell}_0, \tilde{r}_0 \rangle}, \qquad c := \frac{c_A + c_B}{3} \tag{3.6}
   $$
   *are well-defined, finite, and strictly positive ($c \in (0, \infty)$).*

*Proof.* (1) Write the exponent of the integrand in $\widetilde{K}_{\mathrm{bulk}}(u, u')$ as
$$
E_{\mathrm{conj}} := -\frac{1}{2} A_0 + \frac{1}{2} A' - \beta t_0 + \beta t' - \gamma' - \max(Q, P + M_2).
$$
Recall $\xi' = \frac{A' - \sqrt{3}\eta'}{\alpha + \sqrt{3}} - t'$ and $\gamma' = A' - \alpha \xi'$, and set $c_{\mathrm{gap}} := \gamma_1 - \frac{1}{2} = \frac{\sqrt{3} - 3\alpha}{2(\sqrt{3} + \alpha)} > 0.4072$. Using the three elementary lower bounds on $\max(Q, P + M_2)$:
- **Bound (i)** ($\max \ge Q = \alpha(\eta_1 - \xi')$): since $-\gamma' - Q = -A' - \alpha\eta_1 + 2\alpha\xi'$,
  $$
  E_{\mathrm{conj}} \le \underbrace{-\frac{1}{2} A_0 - c_{\mathrm{gap}} A'}_{L_1(A_0, A')} - \alpha\eta_1 - \frac{2\alpha\sqrt{3}}{\alpha+\sqrt{3}}\eta' - \beta t_0 - (2\alpha - \beta) t'.
  $$
- **Bound (ii)** ($\max \ge P + M_2 \ge P - \gamma' = \alpha\zeta_2 - A_0 - \gamma'$):
  $$
  E_{\mathrm{conj}} \le \underbrace{+\frac{1}{2} A_0 + \frac{1}{2} A'}_{L_2(A_0, A')} - \alpha\zeta_2 - \beta t_0 + \beta t'.
  $$
- **Bound (iii)** ($\max \ge P + \sqrt{3}(\zeta_2 + \xi')$):
  $$
  E_{\mathrm{conj}} \le +\frac{1}{2} A_0 - \frac{1}{2} A' - (\sqrt{3} + \alpha)\zeta_2 - (\sqrt{3} - \alpha)\xi' - \beta t_0 + \beta t'.
  $$
Taking the convex combination **Bound (iv)** $:= \gamma_1 \cdot \text{(i)} + (1 - \gamma_1) \cdot \text{(iii)}$ (where $1 - \gamma_1 = \frac{2\alpha}{\sqrt{3} + \alpha}$) eliminates the $-(\sqrt{3}-\alpha)\xi'$ dependence on $t'$ identically (since $-2\alpha \gamma_1 + (\sqrt{3}-\alpha)(1-\gamma_1) = 0$), yielding
$$
E_{\mathrm{conj}} \le \underbrace{-c_{\mathrm{gap}} A_0 - \frac{1}{2} A'}_{L_3(A_0, A')} - \gamma_1 \alpha \eta_1 - (1-\gamma_1)(\sqrt{3}+\alpha)\zeta_2 - \beta t_0 + \beta t'
$$
(where the coefficient of $A'$ satisfies $-\gamma_1(\gamma_1 - \frac{1}{2}) - (1-\gamma_1)(\frac{1}{2} + \gamma_1) = -\frac{1}{2}$ and the coefficient of $\eta'$ is $-\gamma_1 \frac{2\alpha\sqrt{3}}{\alpha+\sqrt{3}} + (1-\gamma_1)\frac{\sqrt{3}(\sqrt{3}-\alpha)}{\alpha+\sqrt{3}} = \gamma_1 \frac{2\alpha\sqrt{3}}{\alpha+\sqrt{3}}(-1 + 1) = 0$).

Now check $\min(L_1, L_2, L_3)$ across all four quadrants of $(A_0, A') \in \mathbb{R}^2$:
- $A_0 \ge 0, A' \ge 0$: $L_1 \le -c_{\mathrm{gap}}(|A_0| + |A'|)$.
- $A_0 \le 0, A' \le 0$: $L_2 = -\frac{1}{2}(|A_0| + |A'|)$.
- $A_0 \ge 0, A' \le 0$ ($x = A_0 \ge 0, y = -A' \ge 0$): both $\frac{1}{2} L_1 + \frac{1}{2} L_2 = -\frac{\frac{1}{2} - c_{\mathrm{gap}}}{2} y$ and $\frac{\frac{1}{2} L_1 + c_{\mathrm{gap}} L_2}{\frac{1}{2} + c_{\mathrm{gap}}} = -\frac{\frac{1}{2}(\frac{1}{2} - c_{\mathrm{gap}})}{\frac{1}{2} + c_{\mathrm{gap}}} x$ bound $\min(L_1, L_2)$ from above; averaging yields $\min(L_1, L_2) \le -\frac{\frac{1}{2} - c_{\mathrm{gap}}}{4(\frac{1}{2} + c_{\mathrm{gap}})}(x + y) = -c_{\mathrm{HS}}(|A_0| + |A'|)$ with $c_{\mathrm{HS}} = \frac{\alpha}{2(\sqrt{3} - \alpha)} > 0.02557$.
- $A_0 \le 0, A' \ge 0$: by the exact symmetry $(A_0, L_1) \leftrightarrow (A', L_3)$, $\min(L_3, L_2) \le -c_{\mathrm{HS}}(|A_0| + |A'|)$.

Combining $0.01 \cdot \text{(i)} + 0.01 \cdot \text{(ii)} + 0.98 \cdot \min(\text{(i)}, \text{(ii)}, \text{(iv)})$ with $\beta = \frac{\alpha}{100}$ produces strictly negative coefficients for every variable simultaneously:
- $|A_0| + |A'|$: $\le -0.98 c_{\mathrm{HS}} + 0.01(0.5) + 0.01(0.5) < -0.015 < -2 c_{\mathrm{env}}$,
- $t'$: $\le 0.01(-1.99\alpha) + 0.99(+0.01\alpha) = -0.01\alpha = -2 c_{\mathrm{env}}$,
- $t_0$: $-\beta = -0.01\alpha = -2 c_{\mathrm{env}}$,
- $\eta_1, \eta', \zeta_2$: each $\le -0.01\alpha = -2 c_{\mathrm{env}}$ (since $\frac{2\sqrt{3}}{\alpha+\sqrt{3}} > 1.9 > 1$).

The polynomial prefactor $1 + (Q - P - M_2)_+ \le C(1 + |A_0| + |A'| + \eta_1 + \eta' + \zeta_2 + t')$ is absorbed by halving the exponential rate from $2 c_{\mathrm{env}}$ to $c_{\mathrm{env}}$. Integrating over $\zeta_2 \in [0, \infty)$ establishes (3.5). Because $K_{\mathrm{bulk}}$ is continuous and strictly positive on $\mathcal{D}_0^2$, Jentzsch's theorem implies that $\lambda_{\mathrm{bulk}} > 0$ is algebraically simple, $\tilde{\ell}_0, \tilde{r}_0 > 0$ obey the pointwise decay inherited from (3.5), and $\rho_{\mathrm{bulk}} < 1$.

(2) For $\widetilde{K}_A$ under the same conjugation $D_\beta$, the exponent in (3.3) is $E_A = -\frac{1}{2} A_0 + \frac{1}{2} A' - \beta t_0 + \beta t' - \gamma' - \gamma_4 - \max(-A_0, -(\alpha\xi' + \gamma_4))$. Bounding $\max(-A_0, -B_3) \ge -B_3$ yields the exact same linear form as Bound (i) above, while $\max(-A_0, -B_3) \ge -A_0$ together with $\gamma' + \gamma_4 \ge \max(0, A' + (\sqrt{3}-\alpha)\xi')$ yields Bounds (ii) and (iii) (with $\gamma_4$ playing the role of $\zeta_2$). The identical convex combination integrates over $\gamma_4$ to give $0 < \widetilde{K}_A(u, u') \le C e^{-c_{\mathrm{env}}(|A_0| + |A'| + \eta' + t_0 + t')}$. Composing with $\widetilde{K}_{\mathrm{bulk}}$ (which supplies exponential decay in $\eta_1$) proves that $\widetilde{K}_{\mathrm{bulk}} \widetilde{K}_A$ is Hilbert–Schmidt on $L^2(\mathcal{D}_0)$.

For $\widetilde{K}_B$, the composed kernel $\widetilde{K}_{\mathrm{bulk}} \widetilde{K}_B \widetilde{K}_{\mathrm{bulk}}(u, u')$ is the exact conjugated integral over the $8$-disk Motif B segment `p w w p w p w w p` with endpoints $u, u' \in \mathcal{D}_0$. By Lemma 2.2, every intermediate coordinate of this $8$-disk linearized cone is linearly coercive in the total excess length, while the outer factors $\widetilde{K}_{\mathrm{bulk}}$ furnish exponential decay in all six boundary coordinates $(A_0, \eta_1, t_0, A', \eta', t')$. Hence $\widetilde{K}_{\mathrm{bulk}} \widetilde{K}_B \widetilde{K}_{\mathrm{bulk}}$ is a strictly positive Hilbert–Schmidt operator on $L^2(\mathcal{D}_0)$.

(3) Using the eigenfunction identities $\tilde{\ell}_0 = \lambda_{\mathrm{bulk}}^{-1} \tilde{\ell}_0 \widetilde{K}_{\mathrm{bulk}}$ and $\tilde{r}_0 = \lambda_{\mathrm{bulk}}^{-1} \widetilde{K}_{\mathrm{bulk}} \tilde{r}_0$, we write
$$
\langle \tilde{\ell}_0, \widetilde{K}_A \tilde{r}_0 \rangle = \lambda_{\mathrm{bulk}}^{-1} \langle \tilde{\ell}_0, (\widetilde{K}_{\mathrm{bulk}} \widetilde{K}_A) \tilde{r}_0 \rangle, \qquad \langle \tilde{\ell}_0, \widetilde{K}_B \tilde{r}_0 \rangle = \lambda_{\mathrm{bulk}}^{-2} \langle \tilde{\ell}_0, (\widetilde{K}_{\mathrm{bulk}} \widetilde{K}_B \widetilde{K}_{\mathrm{bulk}}) \tilde{r}_0 \rangle.
$$
By part (2) and strict positivity of $\tilde{\ell}_0, \tilde{r}_0$ and the kernels, both inner products are finite and strictly positive, so $c_A, c_B, c \in (0, \infty)$. $\square$

---

## 4. Two-Ball Concentric Cross-Section, Exact First-Return Schur Complement, and Non-Core Decay

We establish an **acyclic** hierarchy of fixed geometric constants (independent of $N$ and $p$):

1. **Outer Taylor shell $R_{\mathrm{shell}} > 0$:** Choose $R_{\mathrm{shell}} \in (0, 10^{-3}]$ small enough that on the $R_{\mathrm{shell}}$-neighborhoods of Bulk (`pww`), Motif A (`pwwww`), and Motif B (`pwpww`), the quadratic Taylor remainders of $b(h - z_i - z_{i+1})$ and $b(z_{i+2} - z_i)$ are bounded by $\frac{1}{4} c_{\mathrm{env}}$ times the first-order displacements (so the exponential Hilbert–Schmidt envelope (3.5) persists with rate $\ge \frac{1}{2} c_{\mathrm{env}}$ for the exact nonlinear kernels on $B_{R_{\mathrm{shell}}}(q_0)$).
2. **$N$-uniform defect gap $\eta_{\mathrm{glob}}(R_{\mathrm{shell}}) > 0$:** By Lemma 2.1, set
   $$
   \eta_{\mathrm{glob}} := \min\!\left(u_0,\; \frac{R_{\mathrm{shell}}}{C_{\mathrm{def}}},\; \frac{R_{\mathrm{shell}}}{C_{\mathrm{bulk}}}\right) > 0.
   $$
   Then:
   - Every periodic configuration of length $N \equiv 0 \pmod{6}$ that leaves the $R_{\mathrm{shell}}$-neighborhood of the $6$ bulk minimizers satisfies $L - N\ell_* \ge \eta_{\mathrm{glob}}$;
   - Every periodic configuration of length $N \equiv 2 \pmod{6}$ that leaves the $R_{\mathrm{shell}}$-neighborhood of the $4N$ Motif A / Motif B minimizers satisfies $L - (N\ell_* + \Delta) \ge \eta_{\mathrm{glob}}$.
3. **Inner core radius $\varepsilon_1 > 0$:** Choose $\varepsilon_1 \in (0, R_{\mathrm{shell}}/100]$ small enough that
   $$
   52\,\varepsilon_1 \le \frac{1}{4}\min\!\big(\eta_{\mathrm{glob}},\; \Delta_2 - \Delta,\; 0.05\,\Delta\big). \tag{4.1}
   $$
   Define the inner peak cross-section in $\Omega_B$ and its reflection-invariant union:
   $$
   V_{\mathrm{core}} := \big\{(z_0, z_1, g_0) \in \Omega : |z_0 - e| \le \varepsilon_1,\; 0 \le z_1 \le \varepsilon_1,\; |g_0 - \tfrac{1}{2}| \le \varepsilon_1\big\}, \qquad V := V_{\mathrm{core}} \cup R(V_{\mathrm{core}}).
   $$

Let $P := \mathbf{1}_V$ and $Q := I - P$ be the orthogonal projections on $L^2(\Omega, \mu_p)$. Since $z_1 \le \varepsilon_1 < e/3$ for every $(z_0, z_1, g_0) \in V_{\mathrm{core}}$ while any state in $V$ has its first coordinate within $\varepsilon_1$ of $e$ or $h - e$, no one-step transition maps $V$ into $V$; hence
$$
P \widetilde{U}_p P = 0. \tag{4.2}
$$
For every $m \ge 2$, define the **$m$-step first-return operator** on $L^2(V, \mu_p)$ by
$$
F_m(p) := P \widetilde{U}_p (Q \widetilde{U}_p)^{m-1} P.
$$
Because $P, Q, \widetilde{U}_p$ all commute with $R$, on the orthogonal parity subspaces $H_\pm$ (identifying $P H_\pm$ unitarily with $L^2(V_{\mathrm{core}}, \mu_p)$ via $\varphi \mapsto \sqrt{2}\,\varphi|_{V_{\mathrm{core}}}$) each $F_m(p)$ acts as
$$
F_m^{\pm}(p) = F_m^{\mathrm{same}}(p) \pm F_m^{\mathrm{flip}}(p),
$$
where $F_m^{\mathrm{same}}(p) := \mathbf{1}_{V_{\mathrm{core}}} \widetilde{U}_p (Q \widetilde{U}_p)^{m-1} \mathbf{1}_{V_{\mathrm{core}}}$ and $F_m^{\mathrm{flip}}(p) := \mathbf{1}_{V_{\mathrm{core}}} \widetilde{U}_p (Q \widetilde{U}_p)^{m-1} \mathbf{1}_{R(V_{\mathrm{core}})} R$.

### Lemma 4.1 (Uniform Exponential Decay of the Non-Core Operator $Q \widetilde{U}_p$)
*There exist constants $c_Q = c_Q(\varepsilon_1) > 0$ and $C_1, C_2 > 0$ (independent of $p$ and $m$) such that for all $p \ge 10$ and every $m \ge 2$:*
1. *Every allowed configuration of even length $N \ge 6$ that never visits $V$ satisfies $L - N\ell_* \ge c_Q N$.*
2. *The Hilbert–Schmidt norm of $(Q \widetilde{U}_p)^m$ on $L^2(\Omega, \mu_p)$ satisfies*
   $$
   \big\|(Q \widetilde{U}_p)^m\big\|_{\mathrm{HS}} \le C_1 e^{3p}\left(C_2 p^{-2} e^{-p(\ell_* + \frac{1}{2} c_Q)}\right)^m. \tag{4.3}
   $$
3. *Consequently, for every $\lambda \in \mathbb{C}$ satisfying $|\lambda| \ge \frac{1}{2} p^{-2} e^{-p \ell_*}$, when $p$ is sufficiently large the resolvent $(\lambda I_Q - Q \widetilde{U}_p Q)^{-1}$ exists on $L^2(\Omega \setminus V, \mu_p)$ and obeys*
   $$
   \big\|(\lambda I_Q - Q \widetilde{U}_p Q)^{-1}\big\|_{L^2(\mu_p)} \le C_3 e^{4p}. \tag{4.4}
   $$

*Proof.* (1) Consider any allowed periodic configuration of even length $N \ge 6$ avoiding $V$. If one row is empty, $L - N\ell_* \ge 0.38 N$. With both rows nonempty, partition $\{0, \dots, N-1\}$ into $\lfloor N/3 \rfloor$ disjoint blocks of $3$ consecutive indices. By the marking construction of [ZC] Section 10, the number $M_{\mathrm{mark}}$ of blocks intersecting the $10$-step neighborhood of any doublet, same-row adjacency, or non-bulk spacing ($b_i \neq 2$) satisfies $M_{\mathrm{mark}} \le C_{\mathrm{mark}}(L - N\ell_*)$. Every remaining unmarked block contains a chosen single peak $i^*$ inside an alternating `pww` segment; since $s_{i^*} \notin V$, we have $|z_{i^*}^{\mathrm{near}} - e| + z_{i^*+1}^{\mathrm{near}} + |g_{i^*} - \frac{1}{2}| \ge \varepsilon_1$, and [ZC] Section 10 bounds this local error by $C_{\mathrm{loc}}(\delta - q_{i^*} + R_{i^*-1})$. Summing over all unmarked blocks gives $\varepsilon_1 M_{\mathrm{unmark}} \le C_{\mathrm{loc}}(L - N\ell_*)$. Since $M_{\mathrm{mark}} + M_{\mathrm{unmark}} = \lfloor N/3 \rfloor \ge N/6$, we obtain $L - N\ell_* \ge c_Q(\varepsilon_1) N$ with $c_Q(\varepsilon_1) := \big(6(C_{\mathrm{mark}} + C_{\mathrm{loc}}/\varepsilon_1)\big)^{-1} > 0$.

(2) For any open $m$-step path $(s_0, s_1, \dots, s_m)$ with $s_j \notin V$ ($0 \le j \le m$), closing $(z_0, \dots, z_{m+1})$ into an even periodic ring of length $N \in \{m+4, m+5\}$ by inserting $2$ or $3$ buffer disks with gaps equal to $1$ adds at most $3$ to $L$ and creates at most $5$ new indices near the seam. Applying the exact same block count on $\{1, \dots, m-1\}$ gives
$$
\sum_{j=0}^{m} (g_j - \ell_*) \ge c_Q(\varepsilon_1) m - 5, \qquad \sum_{j=0}^{m} \Big[\operatorname{dist}(z_j^{\mathrm{near}}, \{0, e\}) + \operatorname{dist}(g_j, \{\tfrac{1}{2}, \tfrac{1}{2}-\delta\})\Big] \le C_{\mathrm{bulk}}\Big(\sum_{j=0}^{m} (g_j - \ell_*) + 5\Big).
$$
Splitting $-p\sum_{j=0}^m (g_j - \ell_*) = -\frac{p}{2}\sum (g_j - \ell_*) - \frac{p}{2}\sum (g_j - \ell_*)$ and integrating over all intermediate coordinates as in [ZC] Section 11 (noting that $d\mu_p(s_0) d\mu_p(s_m)$ supplies the factors $e^{-p g_0}$ and $e^{-p g_m}$, while the squared kernel supplies $e^{-2p(g_1+\dots+g_{m-1})} \le e^{-p(g_1+\dots+g_{m-1})}$ relative to $\ell_*$, or more sharply applying Cauchy–Schwarz in $(z_2, \dots, z_{m-1}, g_1, \dots, g_{m-1})$ with half the excess) yields (4.3).

(3) Expanding the Neumann series $(\lambda I_Q - Q \widetilde{U}_p Q)^{-1} = \sum_{m=0}^{\infty} \lambda^{-m-1} (Q \widetilde{U}_p Q)^m$ and using $\|I\| = 1$, $\|Q \widetilde{U}_p Q\| \le \|\widetilde{U}_p\| \le 1$ (Lemma 1.2(1)), and (4.3) for $m \ge 2$ gives
$$
\big\|(\lambda I_Q - Q \widetilde{U}_p Q)^{-1}\big\| \le |\lambda|^{-1}\!\left(1 + |\lambda|^{-1} + C_1 e^{3p}\sum_{m=2}^{\infty}\big(2 C_2 e^{-\frac{1}{2} c_Q p}\big)^m\right) \le C_3 e^{4p}
$$
for all sufficiently large $p$ (since $2 C_2 e^{-\frac{1}{2} c_Q p} < \frac{1}{2}$ and $|\lambda|^{-1} \le 2 p^2 e^{p \ell_*}$). $\square$

### Exact Schur Complement Block Resolvent Identity

For every $\lambda \in \mathbb{C}$ with $|\lambda| > r(Q \widetilde{U}_p Q)$ (in particular, for all $|\lambda| \ge \frac{1}{2} p^{-2} e^{-p \ell_*}$ at large $p$), define the holomorphic compact-operator family on $L^2(V, \mu_p)$ by
$$
\mathcal{F}_p(\lambda) := \sum_{m=2}^{\infty} \lambda^{-m} F_m(p) = \lambda^{-1} P \widetilde{U}_p Q (\lambda I_Q - Q \widetilde{U}_p Q)^{-1} Q \widetilde{U}_p P, \tag{4.5}
$$
which decomposes on $H_\pm$ as $\mathcal{F}_p^{\pm}(\lambda) = \sum_{m=2}^{\infty} \lambda^{-m} F_m^{\pm}(p)$ on $L^2(V_{\mathrm{core}}, \mu_p)$. Since $P \widetilde{U}_p P = 0$, the exact block Schur factorization of $\lambda I - \widetilde{U}_p$ relative to $L^2(\Omega, \mu_p) = \operatorname{Ran}(P) \oplus \operatorname{Ran}(Q)$ gives:
1. A complex number $\lambda$ with $|\lambda| > r(Q \widetilde{U}_p Q)$ belongs to $\sigma(\widetilde{U}_p|_{H_\pm})$ (with the exact same algebraic multiplicity) if and only if $1 \in \sigma(\mathcal{F}_p^{\pm}(\lambda))$.
2. Whenever $I - \mathcal{F}_p(\lambda)$ is invertible on $L^2(V, \mu_p)$, the full resolvent $(\lambda I - \widetilde{U}_p)^{-1}$ exists and equals
   $$
   (\lambda I - \widetilde{U}_p)^{-1} = \begin{pmatrix} I_P & 0 \\ R_Q(\lambda) Q \widetilde{U}_p P & I_Q \end{pmatrix} \begin{pmatrix} \lambda^{-1}(I_P - \mathcal{F}_p(\lambda))^{-1} & 0 \\ 0 & R_Q(\lambda) \end{pmatrix} \begin{pmatrix} I_P & P \widetilde{U}_p Q R_Q(\lambda) \\ 0 & I_Q \end{pmatrix}, \tag{4.6}
   $$
   where $R_Q(\lambda) := (\lambda I_Q - Q \widetilde{U}_p Q)^{-1}$.

---

## 5. Exact Mod-3 Bulk Operator $\mathcal{F}_p^{(0)}$ and Hilbert–Schmidt Convergence

Split $\mathcal{F}_p^{\pm}(\lambda)$ on $L^2(V_{\mathrm{core}}, \mu_p)$ into the **mod-3 same-sector bulk family** and the **defect/wall-flip perturbation**:
$$
\mathcal{F}_p^{\pm}(\lambda) = \mathcal{F}_p^{(0)}(\lambda) + D_p^{\pm}(\lambda),
$$
where
$$
\mathcal{F}_p^{(0)}(\lambda) := \sum_{s=1}^{\infty} \lambda^{-3s} F_{3s}^{\mathrm{same}}(p), \qquad D_p^{\pm}(\lambda) := \sum_{\substack{m \ge 2 \\ m \not\equiv 0 \pmod{3}}} \lambda^{-m} F_m^{\mathrm{same}}(p) \pm \sum_{m=2}^{\infty} \lambda^{-m} F_m^{\mathrm{flip}}(p). \tag{5.1}
$$

The decisive algebraic property of $\mathcal{F}_p^{(0)}(\lambda)$ is its **exact $\mathbb{Z}_3$-invariance**:
$$
\mathcal{F}_p^{(0)}(\omega^r \lambda) \equiv \mathcal{F}_p^{(0)}(\lambda) \qquad \text{for every } r \in \{0, 1, 2\}, \quad \omega := e^{2\pi i / 3}. \tag{5.2}
$$
Moreover, for every real $\Lambda > r(Q \widetilde{U}_p Q)$, $\mathcal{F}_p^{(0)}(\Lambda)$ is a strictly positive compact integral operator on $L^2(V_{\mathrm{core}}, \mu_p)$ whose Perron–Jentzsch leading eigenvalue $\mu_0(\Lambda)$ is continuous and strictly decreasing from $+\infty$ (as $\Lambda \downarrow r(Q\widetilde{U}_p Q)$) to $0$ (as $\Lambda \to \infty$). Therefore, there exists a **unique positive real number** $\Lambda(p) > 0$ such that
$$
\mu_0\big(\mathcal{F}_p^{(0)}(\Lambda(p))\big) = 1. \tag{5.3}
$$
Because $\Lambda(p)$ is defined from the **exact nonlinear** bulk family $\mathcal{F}_p^{(0)}$, all $O(1/p^k)$ nonlinear bulk corrections to the free energy per disk are absorbed identically into $\Lambda(p)$.

### Rescaling and Conjugation on $L^2(V_{\mathrm{core}})$

Change variables on $V_{\mathrm{core}}$ to rescaled coordinates $u = (\xi, \eta, \gamma)$ via $z_0 = e + \xi/p$, $z_1 = \eta/p$, $g_0 = \frac{1}{2} + \gamma/p$ (so $u$ ranges over the truncated domain $\mathcal{D}_p \subset \mathbb{R} \times [0, \infty) \times \mathbb{R}$ with $|\xi|, \eta, |\gamma| \le \varepsilon_1 p$). Note that on $V_{\mathrm{core}}$, the measure factor $e^{-p g_0} = e^{-p/2} e^{-\gamma}$ differs from unweighted Lebesgue measure only by $e^{-\gamma}$; conjugating by $e^{\gamma/2}$ converts $L^2(V_{\mathrm{core}}, \mu_p)$ unitarily to unweighted $L^2(\mathcal{D}_p, du)$. Now apply the bounded invertible similarity conjugation $D_\beta(u) := \exp(\frac{1}{2} A + \beta t)$ ($\beta = \frac{\alpha}{100}$) from Theorem 3.1 on $L^2(\mathcal{D}_p, du)$ (extending operators by $0$ outside $\mathcal{D}_p$ to act on the single fixed Hilbert space $\mathcal{H} := L^2(\mathcal{D}_0, du)$!). Denote the resulting conjugated and normalized operators at $\lambda = z \Lambda(p)$ by
$$
\widehat{F}_m^{\mathrm{same}}(p) := \Lambda(p)^{-m} D_\beta^{-1} F_m^{\mathrm{same}}(p) D_\beta, \qquad \widehat{F}_m^{\mathrm{flip}}(p) := \Lambda(p)^{-m} D_\beta^{-1} F_m^{\mathrm{flip}}(p) D_\beta.
$$
Crucially, on $V_{\mathrm{core}}$, $|A| \le (\alpha + 1)\varepsilon_1 p < 1.1 \varepsilon_1 p$ and $t \le 2\varepsilon_1 p$, so
$$
e^{-0.6 \varepsilon_1 p} \le D_\beta(u) \le e^{+0.6 \varepsilon_1 p} \qquad (\forall u \in \mathcal{D}_p), \tag{5.4}
$$
and the similarity transformation changes any operator norm on $L^2(V_{\mathrm{core}}, \mu_p)$ by at most a factor $e^{2.5 \varepsilon_1 p}$ (since $|\gamma| \le \varepsilon_1 p$ as well).

### Lemma 5.1 (Hilbert–Schmidt Convergence of the Exact Nonlinear Bulk Family)
*As $p \to \infty$:*
1. $\big\|p^6 e^{3 p \ell_*} D_\beta^{-1} F_3^{\mathrm{same}}(p) D_\beta - \widetilde{K}_{\mathrm{bulk}}\big\|_{\mathrm{HS}(\mathcal{H})} \to 0$.
2. *For the higher mod-3 returns ($s \ge 2$), there exists $c_6 = c_6(\varepsilon_1) > 0$ such that uniformly for all $|z| \ge \frac{1}{2}$,*
   $$
   \sum_{s=2}^{\infty} |z|^{-3s} \big\|\widehat{F}_{3s}^{\mathrm{same}}(p)\big\|_{\mathrm{HS}(\mathcal{H})} = O\!\big(e^{-c_6 p}\big) \longrightarrow 0. \tag{5.5}
   $$
3. *Consequently:*
   - $\Lambda(p) = e^{-p \ell_*} p^{-2}\big(\lambda_{\mathrm{bulk}}^{1/3} + o(1)\big)$;
   - *Fix any $\rho_1 \in (\rho_{\mathrm{bulk}}^{1/3}, 1)$ (independent of $p$; e.g. $\rho_1 = 0.96$ since $\rho_{\mathrm{bulk}}^{1/3} \approx 0.930$). For all sufficiently large $p$, $\mathcal{F}_p^{(0)}(\Lambda(p))$ has simple leading eigenvalue $1$ with positive left and right eigenfunctions $\tilde{\ell}_p, \tilde{r}_p \in \mathcal{H}$ converging in $L^2(\mathcal{D}_0)$ norm to $\tilde{\ell}_0, \tilde{r}_0$, rank-one spectral projection $\Pi_p = \frac{|\tilde{r}_p\rangle\langle \tilde{\ell}_p|}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle}$, and uniformly bounded reduced resolvent*
     $$
     \sup_{|z| \ge \rho_1} \big\|\big(I - \mathcal{F}_p^{(0)}(z \Lambda(p))\big)^{-1} (I - \Pi_p)\big\|_{\mathcal{H}} \le C_{\mathrm{res}} < \infty, \qquad \sup_{|z| = \rho_1} \big\|\big(I - \mathcal{F}_p^{(0)}(z \Lambda(p))\big)^{-1}\big\|_{\mathcal{H}} \le C_{\mathrm{res}} < \infty. \tag{5.6}
     $$

*Proof.* (1) Split the intermediate coordinates $(z_2, g_1, g_2)$ of $F_3^{\mathrm{same}}(p)(u, u')$ into the outer Taylor shell $\{z_2 \le R_{\mathrm{shell}}, |g_1 - b| \le R_{\mathrm{shell}}, |g_2 - a| \le R_{\mathrm{shell}}\}$ and its complement.
- *Outside the shell:* Closing $(s_0, s_1, s_2, s_3)$ with $3$ bulk steps into a $6$-disk periodic ring costs at most $24 \varepsilon_1$ at the seam; because the intermediate state leaves $B_{R_{\mathrm{shell}}}$, Proposition 2.0(3) gives excess $\ge \eta_{\mathrm{glob}}$. Subtracting the seam cost ($24\varepsilon_1$) and the conjugation factor ($2.5\varepsilon_1$ from (5.4)), inequality (4.1) leaves net excess $\ge \frac{1}{2}\eta_{\mathrm{glob}} > 0$, so the outside-shell Hilbert–Schmidt norm is $O(e^{-\frac{1}{4}\eta_{\mathrm{glob}} p}) \to 0$.
- *Inside the shell:* By our choice of $R_{\mathrm{shell}}$, the nonlinear constraints $b(h - z_i - z_{i+1})$ and $b(z_{i+2} - z_i)$ differ from their linearizations by at most $\frac{1}{4} c_{\mathrm{env}}$ times the coordinate displacements. Hence the exact proof of Theorem 3.1(1) yields the **uniform-in-$p$ dominating envelope** $C \exp(-\frac{1}{2} c_{\mathrm{env}}(|A_0| + |A'| + \eta_1 + \eta' + t_0 + t')) \in L^2(\mathcal{D}_0^2)$, while the rescaled nonlinear kernel converges pointwise on $\mathcal{D}_0^2$ to $\widetilde{K}_{\mathrm{bulk}}(u, u')$. Lebesgue's dominated convergence theorem yields Hilbert–Schmidt norm convergence.

(2) For any $s \ge 2$, every path $(s_0, s_1, \dots, s_{3s})$ contributing to $F_{3s}^{\mathrm{same}}(p)$ avoids $V$ at all intermediate steps $1, \dots, 3s - 1$, in particular at the bulk-peak indices $3, 6, \dots, 3(s - 1)$.
- For $s > m_0(\varepsilon_1)$ (where $m_0$ is chosen so $c_Q(\varepsilon_1) \cdot 3 m_0 \ge 10$), Lemma 4.1(2) immediately bounds $\|\widehat{F}_{3s}^{\mathrm{same}}(p)\|_{\mathrm{HS}}$ by $C e^{5p} (C' e^{-\frac{1}{2} c_Q p})^{3s}$, whose sum over $s > m_0$ is $O(e^{-p})$.
- For $2 \le s \le m_0$, partition the intermediate path into two subcases:
  - *Subcase 2a:* Every intermediate peak $s_{3r}$ ($1 \le r \le s - 1$) and its adjacent intermediate coordinates remain inside the outer shell $B_{R_{\mathrm{shell}}}$, while at least one $s_{3r}$ lies in $B_{R_{\mathrm{shell}}}(q_0) \setminus B_{\varepsilon_1}(q_0)$. Because the **exact** conjugated Taylor envelope (3.5) holds at every one of the $s$ consecutive three-disk blocks with **zero** conjugation loss at the intermediate nodes $s_{3r}$ (the intermediate factors $D_\beta(s_{3r}) D_\beta(s_{3r})^{-1} = 1$ cancel identically!), and $s_{3r} \notin B_{\varepsilon_1}(q_0)$ implies $|A_{3r}| + \eta_{3r+1} + t_{3r} \ge c' \varepsilon_1 p$, the Subcase-2a contribution to $\|\widehat{F}_{3s}^{\mathrm{same}}(p)\|_{\mathrm{HS}}$ is bounded by $C^s e^{-\frac{1}{4} c_{\mathrm{env}} c' \varepsilon_1 p}$.
  - *Subcase 2b:* At least one intermediate state leaves $B_{R_{\mathrm{shell}}}$. Closing the path into a periodic ring of length $N \equiv 0 \pmod{6}$ costs at most $48\varepsilon_1$ at the seam plus $2.5\varepsilon_1$ from (5.4), while leaving $B_{R_{\mathrm{shell}}}$ costs at least $\eta_{\mathrm{glob}} \ge 200 \varepsilon_1$ by (4.1), yielding net excess $\ge \frac{1}{2}\eta_{\mathrm{glob}}$ and Hilbert–Schmidt norm $O(e^{-\frac{1}{4}\eta_{\mathrm{glob}} p})$.
Summing over $s \ge 2$ proves (5.5).

(3) Since $z^{-3} \widehat{F}_3^{\mathrm{same}}(p) \to z^{-3} \lambda_{\mathrm{bulk}}^{-1} \widetilde{K}_{\mathrm{bulk}}$ in operator norm and the $s \ge 2$ tail vanishes in operator norm by (5.5), standard analytic perturbation of isolated simple eigenvalues and compact resolvents (Kato, Ch. IV, §3) directly yields $\Lambda(p) = e^{-p \ell_*} p^{-2} (\lambda_{\mathrm{bulk}}^{1/3} + o(1))$, $L^2$-convergence $\tilde{\ell}_p \to \tilde{\ell}_0$, $\tilde{r}_p \to \tilde{r}_0$, and the uniform resolvent bounds (5.6). $\square$

---

## 6. Defect Perturbation Bounds, Exact Grushin Equation, and Leading Six Eigenvalues

### Lemma 6.1 (Operator-Norm Bound and First-Order Matrix Elements of $\widehat{D}_p^{\pm}(z)$)
*Let $\widehat{D}_p^{\pm}(z) := D_\beta^{-1} D_p^{\pm}(z \Lambda(p)) D_\beta$ on $\mathcal{H} = L^2(\mathcal{D}_0)$. Then uniformly for all $|z| \ge \rho_1$ as $p \to \infty$:*
1. *(Global operator-norm smallness)*
   $$
   \big\|\widehat{D}_p^{\pm}(z)\big\|_{\mathcal{H}} \le C \, e^{-0.95\, p \Delta}. \tag{6.1}
   $$
2. *(Exact first-order matrix element)*
   $$
   \frac{\big\langle \tilde{\ell}_p,\, \widehat{D}_p^{\pm}(z)\, \tilde{r}_p \big\rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle} = e^{-p \Delta}\Big(z^{-2} c_B + z^{-5} c_A + o(1)\Big), \tag{6.2}
   $$
   *where the $o(1)$ error is uniform on $\{|z| \ge \rho_1\}$ and independent of the parity sign $\pm$.*

*Proof.* Close any excursion $(s_0, \dots, s_m)$ contributing to $F_m^{\mathrm{same}}(p)$ or $F_m^{\mathrm{flip}}(p)$ with $3$ (if $m$ odd) or $6$ (if $m$ even) bulk steps into an even periodic ring of length $N = m + r_{\mathrm{close}}$, costing at most $48\varepsilon_1$ at the seam, and note from (5.4) that the conjugation factor $D_\beta(u)^{-1} D_\beta(u') e^{\frac{1}{2}(\gamma' - \gamma)}$ adds at most $2.5\varepsilon_1$ to the exponent.

**Proof of (1):**
- For $m > m_0(\varepsilon_1)$: by Lemma 4.1(2), the tail $\sum_{m > m_0} |z|^{-m} (\|\widehat{F}_m^{\mathrm{same}}\| + \|\widehat{F}_m^{\mathrm{flip}}\|) = O(e^{-2p\Delta})$.
- For $2 \le m \le m_0$ with $m \equiv 2 \pmod{3}$: the closed ring has $N \equiv 2 \pmod{6}$, so Proposition 2.0(2) gives $L - N\ell_* \ge \Delta$. Subtracting $50.5\varepsilon_1 \le 0.025 \Delta$ (by (4.1)) leaves net excess $\ge 0.975 \Delta$, and integrating over the $m - 1$ intermediate disks using (2.1) yields $\|\widehat{F}_m^{\mathrm{same}}(p)\|_{\mathrm{HS}} \le C p^A e^{-0.975 p\Delta} \le C' e^{-0.95 p\Delta}$ (note: for $m = 2$, $F_2^{\mathrm{same}}$ has only $1$ intermediate gap $g_1$ and $0$ intermediate $z$'s, so $\|(I_2)\|_{\mathrm{HS}} \le C p^A e^{-0.975 p\Delta}$ directly on the bounded domain $V_{\mathrm{core}}$!).
- For $2 \le m \le m_0$ with $m \equiv 1 \pmod{3}$: the closed ring has $N \equiv 4 \pmod{6}$, so Proposition 2.0(2) gives $L - N\ell_* \ge \Delta_2 = 1.28678\,\Delta$. Subtracting $50.5\varepsilon_1 \le 0.025\Delta$ leaves net excess $\ge 1.26\Delta$, so $\|\widehat{F}_m^{\mathrm{same}}(p)\|_{\mathrm{HS}} \le C e^{-1.20 p\Delta}$.
- For $2 \le m \le m_0$ in $F_m^{\mathrm{flip}}(p)$: the closed ring transitions between $\Omega_B$ and $\Omega_T$, forcing $A \ge 1$ and hence $B \ge 0.50$, $R \ge 0.50$, and $L - N\ell_* \ge 0.125 R \ge 0.0625 > 26\Delta$, so $\|\widehat{F}_m^{\mathrm{flip}}(p)\|_{\mathrm{HS}} \le C e^{-20 p\Delta}$.
Summing over $m$ proves (6.1).

**Proof of (2):** The contributions to $\langle \tilde{\ell}_p, \widehat{D}_p^{\pm}(z) \tilde{r}_p \rangle$ from $m > m_0$, from all $m \equiv 1 \pmod{3}$ (excess $\ge 1.20\Delta$), and from all wall-flips $F_m^{\mathrm{flip}}$ (excess $\ge 20\Delta$) are already $O(e^{-1.20 p\Delta}) = o(e^{-p\Delta})$ by (1). It remains to evaluate $m \equiv 2 \pmod{3}$ with $2 \le m \le m_0$:
- **$m = 5$ (Motif A):** Split the intermediate variables into the outer shell $B_{R_{\mathrm{shell}}}(\text{Motif A})$ and its complement. Outside the shell, closing the ring ($N = 8 \equiv 2 \pmod{6}$) and applying Lemma 2.1 gives excess $\ge \Delta + \eta_{\mathrm{glob}} - 50.5\varepsilon_1 \ge \Delta + \frac{1}{2}\eta_{\mathrm{glob}}$ (by (4.1)), giving contribution $O(e^{-p(\Delta + \frac{1}{4}\eta_{\mathrm{glob}})}) = o(e^{-p\Delta})$. Inside the shell, the rescaled nonlinear kernel $p^{10} e^{p(5\ell_* + \Delta)} D_\beta^{-1} F_5^{\mathrm{same}}(p) D_\beta$ converges pointwise to $\widetilde{K}_A$ under a uniform exponential dominating envelope (Theorem 3.1(2) plus Taylor remainder control on $B_{R_{\mathrm{shell}}}$); since $\tilde{\ell}_p \to \tilde{\ell}_0$ and $\tilde{r}_p \to \tilde{r}_0$ in $L^2(\mathcal{D}_0)$ (with $\Lambda(p)^{-5} = p^{10} e^{5p\ell_*} (\lambda_{\mathrm{bulk}}^{-5/3} + o(1))$), dominated convergence yields
  $$
  \frac{\langle \tilde{\ell}_p,\, \widehat{F}_5^{\mathrm{same}}(p)\, \tilde{r}_p \rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle} = e^{-p\Delta}\big(c_A + o(1)\big).
  $$
- **$m = 2$ (Motif B):** Split the sole intermediate gap $g_1$ into the outer shell $|g_1 - \frac{1}{2}| \le R_{\mathrm{shell}}$ (operator $\widehat{F}_2^{\mathrm{same, in}}$) and its complement $|g_1 - \frac{1}{2}| > R_{\mathrm{shell}}$. Outside the shell, closing the ring ($N = 8 \equiv 2 \pmod{6}$) and applying Lemma 2.1 gives excess $\ge \Delta + \eta_{\mathrm{glob}} - 50.5\varepsilon_1 \ge \Delta + \frac{1}{2}\eta_{\mathrm{glob}}$, contributing $O(e^{-p(\Delta + \frac{1}{4}\eta_{\mathrm{glob}})}) = o(e^{-p\Delta})$. Inside the shell, apply the exact eigenfunction identities $\tilde{\ell}_p = \tilde{\ell}_p \widehat{\mathcal{F}}_p^{(0)}(1)$ and $\tilde{r}_p = \widehat{\mathcal{F}}_p^{(0)}(1) \tilde{r}_p$ and expand $\widehat{\mathcal{F}}_p^{(0)}(1) = \widehat{F}_3^{\mathrm{same}} + \sum_{s \ge 2} \widehat{F}_{3s}^{\mathrm{same}}$:
  1. *Main term $\langle \tilde{\ell}_p,\, \widehat{F}_3^{\mathrm{same}} \widehat{F}_2^{\mathrm{same, in}} \widehat{F}_3^{\mathrm{same}}\, \tilde{r}_p \rangle$:* Splitting the intermediate coordinates of the two flanking $\widehat{F}_3^{\mathrm{same}}$ factors into the outer shell $B_{R_{\mathrm{shell}}}$ and its complement, the outside-shell piece pays $\ge \Delta + \frac{1}{2}\eta_{\mathrm{glob}}$ by Lemma 2.1. Inside $B_{R_{\mathrm{shell}}}$, the $8$-disk composed kernel $p^{16} e^{p(8\ell_* + \Delta)} D_\beta^{-1} (F_3^{\mathrm{same}} F_2^{\mathrm{same, in}} F_3^{\mathrm{same}}) D_\beta$ obeys a uniform-in-$p$ exponentially decaying Hilbert–Schmidt envelope in all coordinates (by Lemma 2.2, Theorem 3.1(2), and Taylor remainder control on $B_{R_{\mathrm{shell}}}$) and converges pointwise to $\widetilde{K}_{\mathrm{bulk}} \widetilde{K}_B \widetilde{K}_{\mathrm{bulk}}$. Since $\tilde{\ell}_p \to \tilde{\ell}_0$ and $\tilde{r}_p \to \tilde{r}_0$ in $L^2(\mathcal{D}_0)$ and $\Lambda(p)^{-8} = p^{16} e^{8p\ell_*} (\lambda_{\mathrm{bulk}}^{-8/3} + o(1))$, dominated convergence gives
     $$
     \frac{\langle \tilde{\ell}_p,\, \widehat{F}_3^{\mathrm{same}} \widehat{F}_2^{\mathrm{same, in}} \widehat{F}_3^{\mathrm{same}}\, \tilde{r}_p \rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle} = e^{-p\Delta}\left(\frac{\langle \tilde{\ell}_0,\, \widetilde{K}_{\mathrm{bulk}} \widetilde{K}_B \widetilde{K}_{\mathrm{bulk}}\, \tilde{r}_0 \rangle}{\lambda_{\mathrm{bulk}}^{8/3} \langle \tilde{\ell}_0, \tilde{r}_0 \rangle} + o(1)\right) = e^{-p\Delta}\big(c_B + o(1)\big).
     $$
  2. *Cross-terms $\langle \tilde{\ell}_p,\, \widehat{F}_{3s}^{\mathrm{same}} \widehat{F}_2^{\mathrm{same, in}} \widehat{F}_{3s'}^{\mathrm{same}}\, \tilde{r}_p \rangle$ with $s + s' \ge 3$:* Each such term integrates over paths of total length $3s + 2 + 3s' \ge 11$ ($N \equiv 2 \pmod{6}$) that avoid $V_{\mathrm{core}}$ at least once at an intermediate bulk peak. By the identical two-ball Subcase 2a/2b partition of Lemma 5.1(2) (zero conjugation loss at intermediate nodes inside $B_{R_{\mathrm{shell}}}$, and Lemma 2.1 with $50.5\varepsilon_1 \le \frac{1}{4}\eta_{\mathrm{glob}}$ outside $B_{R_{\mathrm{shell}}}$), the sum over all $s + s' \ge 3$ is $O(e^{-p(\Delta + c_7 \varepsilon_1)}) = o(e^{-p\Delta})$.
  Combining both parts yields $\frac{\langle \tilde{\ell}_p,\, \widehat{F}_2^{\mathrm{same}}(p)\, \tilde{r}_p \rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle} = e^{-p\Delta}(c_B + o(1))$.
- **$m \equiv 2 \pmod{3}$ with $8 \le m \le m_0$:** Every path in $F_m^{\mathrm{same}}(p)$ avoids $V_{\mathrm{core}}$ at all intermediate indices $1, \dots, m - 1$. Splitting into Subcase (a) (the entire path lies in the $R_{\mathrm{shell}}$-neighborhood of a Motif A or Motif B minimizer, in which case at least one interior bulk peak lies in $B_{R_{\mathrm{shell}}}(q_0) \setminus B_{\varepsilon_1}(q_0)$, paying $e^{-c_7 \varepsilon_1 p}$ above $e^{-p\Delta}$ via the exact zero-loss conjugated Taylor envelope) and Subcase (b) (some disk leaves the $R_{\mathrm{shell}}$-neighborhood of all Motif A / Motif B minimizers, in which case closing the ring costs $\le 50.5\varepsilon_1$ while Lemma 2.1 gives excess $\ge \Delta + \eta_{\mathrm{glob}}$, leaving net excess $\ge \Delta + \frac{1}{2}\eta_{\mathrm{glob}}$), we obtain $\langle \tilde{\ell}_p, \widehat{F}_m^{\mathrm{same}}(p) \tilde{r}_p \rangle = O(e^{-p(\Delta + c_7 \varepsilon_1)}) = o(e^{-p\Delta})$.

Combining $m = 2$, $m = 5$, and all remainder terms gives (6.2). $\square$

### Theorem 6.2 (Exact Asymptotics of the Six Leading Eigenvalues and Uniform Resolvent Bound)
*For all sufficiently large $p$:*
1. *In each parity sector $H_+$ and $H_-$, $\widetilde{U}_p|_{H_\pm}$ has **exact count three** eigenvalues (counting algebraic multiplicity) in $\{|\lambda| > \rho_1 \Lambda(p)\}$, denoted $\lambda_{\pm, 0}(p), \lambda_{\pm, 1}(p), \lambda_{\pm, 2}(p)$, which are simple and satisfy as $p \to \infty$:*
   $$
   \frac{\lambda_{\pm, r}(p)}{\Lambda(p)} = \omega^r \left(1 + c\,\omega^r e^{-p\Delta} + o\big(e^{-p\Delta}\big)\right) \qquad (r \in \{0, 1, 2\}), \qquad c = \frac{c_A + c_B}{3} \in (0, \infty). \tag{6.3}
   $$
2. *On the circle $|\lambda| = \rho_1 \Lambda(p)$, the full resolvent of $\widetilde{U}_p$ on $L^2(\Omega, \mu_p)$ satisfies*
   $$
   \sup_{|\lambda| = \rho_1 \Lambda(p)} \big\|(\lambda I - \widetilde{U}_p)^{-1}\big\|_{L^2(\mu_p)} \le C_4 e^{5p}. \tag{6.4}
   $$

*Proof.* Set $\lambda = z \Lambda(p)$ and work on $\mathcal{H} = L^2(\mathcal{D}_0)$ via the conjugation $D_\beta$. By Lemma 5.1(3) and Lemma 6.1(1), for $|z| \ge \rho_1$ we have $\mathcal{F}_p^{\pm}(z\Lambda(p)) \sim \widehat{\mathcal{F}}_p^{(0)}(z) + \widehat{D}_p^{\pm}(z)$ with $\|\widehat{D}_p^{\pm}(z)\|_{\mathcal{H}} \le C e^{-0.95 p\Delta} \to 0$.

*Counting eigenvalues in $\{|z| > \rho_1\}$:* On the boundary circle $|z| = \rho_1$ and in the punctured exterior $\{|z| \ge \rho_1\} \setminus \bigcup_{r=0}^2 B_{1/4}(\omega^r)$, Lemma 5.1(3) gives $\|(I - \widehat{\mathcal{F}}_p^{(0)}(z))^{-1}\|_{\mathcal{H}} \le C_{\mathrm{res}}$ uniformly in $p$. Since $\|\widehat{D}_p^{\pm}(z)\|_{\mathcal{H}} \to 0$, Neumann series gives invertibility of $I - \widehat{\mathcal{F}}_p^{(0)}(z) - \widehat{D}_p^{\pm}(z)$ throughout $\{|z| \ge \rho_1\} \setminus \bigcup_{r=0}^2 B_{1/4}(\omega^r)$, with uniform bound
$$
\sup_{|z| = \rho_1} \big\|\big(I - \widehat{\mathcal{F}}_p^{\pm}(z)\big)^{-1}\big\|_{\mathcal{H}} \le 2 C_{\mathrm{res}}.
$$
Translating back from $\mathcal{H}$ to $L^2(V_{\mathrm{core}}, \mu_p)$ loses at most $e^{2.5\varepsilon_1 p}$ (by (5.4)), and plugging this together with Lemma 1.2(1) ($\|\widetilde{U}_p\| \le 1$) and Lemma 4.1(3) ($\|R_Q(\lambda)\| \le C_3 e^{4p}$) into the exact block resolvent formula (4.6) immediately yields (6.4) (since $4 + 2.5\varepsilon_1 + \ell_* < 5$)!

*Exact Grushin reduction inside each disk $B_{1/4}(\omega^r)$:* Inside $|z - \omega^r| \le \frac{1}{4}$, let $\Pi_p = \frac{|\tilde{r}_p\rangle\langle \tilde{\ell}_p|}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle}$ be the rank-one spectral projection of $\widehat{\mathcal{F}}_p^{(0)}(1)$ and $S_3(z) := (I - \widehat{\mathcal{F}}_p^{(0)}(z))^{-1}(I - \Pi_p)$ be the reduced resolvent (uniformly bounded by $C_{\mathrm{res}}$ by (5.6)). Let $\mu_p(z) := \mu_0(\widehat{\mathcal{F}}_p^{(0)}(z))$ be the unique simple eigenvalue of $\widehat{\mathcal{F}}_p^{(0)}(z)$ near $1$ (note $\mu_p(\omega^r) = 1$ identically by (5.2)–(5.3)). By the exact Lyapunov–Schmidt / Grushin Schur complement on $\operatorname{Ran}(\Pi_p) \oplus \operatorname{Ran}(I - \Pi_p)$, $1 \in \sigma(\widehat{\mathcal{F}}_p^{(0)}(z) + \widehat{D}_p^{\pm}(z))$ (with algebraic multiplicity) if and only if $z$ is a zero (with the same multiplicity) of the scalar holomorphic function
$$
g_p^{\pm}(z) := \big(1 - \mu_p(z)\big) - \frac{\langle \tilde{\ell}_p,\, \widehat{D}_p^{\pm}(z) \tilde{r}_p \rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle} - \frac{\big\langle \tilde{\ell}_p,\, \widehat{D}_p^{\pm}(z) S_3(z)\big(I - \widehat{D}_p^{\pm}(z) S_3(z)\big)^{-1} \widehat{D}_p^{\pm}(z) \tilde{r}_p \big\rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle}. \tag{6.5}
$$
Evaluate each term of (6.5) on $|z - \omega^r| \le e^{-0.5 p\Delta}$ (and on $|z - \omega^r| = \frac{1}{4}$ for Rouché):
1. Writing $z = \omega^r(1 + \epsilon)$, exact $\mathbb{Z}_3$-invariance (5.2) gives $\widehat{\mathcal{F}}_p^{(0)}(\omega^r(1+\epsilon)) = \sum_{s=1}^\infty (1+\epsilon)^{-3s} \widehat{F}_{3s}^{\mathrm{same}}(p)$, so by Lemma 5.1(2)
   $$
   \mu_p'(\omega^r) = -\omega^{-r} \frac{\langle \tilde{\ell}_p, \sum_{s=1}^\infty 3s \widehat{F}_{3s}^{\mathrm{same}}(p) \tilde{r}_p \rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle} = -3\omega^{-r}\big(1 + O(e^{-c_6 p})\big),
   $$
   and hence $1 - \mu_p(\omega^r(1+\epsilon)) = 3\epsilon(1 + O(e^{-c_6 p})) + O(\epsilon^2)$.
2. By Lemma 6.1(2) and $\omega^{-2r} = \omega^{-5r} = \omega^r$,
   $$
   \frac{\langle \tilde{\ell}_p,\, \widehat{D}_p^{\pm}(\omega^r(1+\epsilon)) \tilde{r}_p \rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle} = e^{-p\Delta}\Big(\omega^r(c_A + c_B) + O(|\epsilon|) + o(1)\Big).
   $$
3. By Lemma 6.1(1) and (5.6), the second-order Grushin term is uniformly bounded by
   $$
   C\, C_{\mathrm{res}}\, \|\widehat{D}_p^{\pm}(z)\|_{\mathcal{H}}^2 \le C'\, e^{-1.90\, p\Delta} = o\big(e^{-p\Delta}\big).
   $$

By Rouché's theorem comparing $g_p^{\pm}(z)$ with $1 - \mu_p(z)$ on $|z - \omega^r| = \frac{1}{4}$ (and then on $|z - \omega^r| = e^{-0.5 p\Delta}$), $g_p^{\pm}(z)$ has a **unique simple zero** $z_{\pm, r} = \omega^r(1 + \epsilon_{\pm, r})$ in $B_{1/4}(\omega^r)$, satisfying
$$
3\,\epsilon_{\pm, r}\big(1 + o(1)\big) = \omega^r(c_A + c_B)\, e^{-p\Delta} + o\big(e^{-p\Delta}\big) \implies \epsilon_{\pm, r} = \frac{c_A + c_B}{3}\,\omega^r e^{-p\Delta} + o\big(e^{-p\Delta}\big).
$$
This proves (6.3) and completes the proof of Theorem 6.2. $\square$

---

## 7. Proof of Theorem 1 (Joint Logarithmic-Pressure Limit)

Let $\Pi_6(p)$ denote the rank-$6$ Riesz spectral projection of $\widetilde{U}_p$ onto the six leading eigenvalues $\{\lambda_{\pm, r}(p) : r \in \{0, 1, 2\}\}$ in $\{|\lambda| > \rho_1 \Lambda(p)\}$, and set $R_p := \widetilde{U}_p(I - \Pi_6(p))$. By the Riesz–Dunford functional calculus on the circle $\Gamma_p := \{|\lambda| = \rho_1 \Lambda(p)\}$, for every even $N \ge 6$:
$$
R_p^N = \frac{1}{2\pi i} \oint_{\Gamma_p} \lambda^{N - 4}\,\widetilde{U}_p^4\,(\lambda I - \widetilde{U}_p)^{-1}\,d\lambda.
$$
Taking the trace norm and applying Lemma 1.2(3) ($\|\widetilde{U}_p^4\|_1 \le h^4 p^{-4} e^{-4 p f(0)} \le 1$) and Theorem 6.2(2) ($\|(\lambda I - \widetilde{U}_p)^{-1}\| \le C_4 e^{5p}$), together with $\Lambda(p)^{-3} \le C p^6 e^{3 p \ell_*} \le e^{2p}$ for large $p$, yields
$$
\big|\operatorname{Tr}(R_p^N)\big| \le \|R_p^N\|_1 \le \rho_1^{N - 3} \Lambda(p)^{N - 3} \cdot 1 \cdot C_4 e^{5p} \le C_5\, e^{8p}\, \rho_1^N\, \Lambda(p)^N. \tag{7.1}
$$
Hence, for every even $N \ge 6$ and all sufficiently large $p$:
$$
Z_N(p) = \operatorname{Tr}(\widetilde{U}_p^N) = \Lambda(p)^N \left(\sum_{s \in \{+, -\}} \sum_{r=0}^2 \left(\frac{\lambda_{s, r}(p)}{\Lambda(p)}\right)^N + O\!\big(e^{8p} \rho_1^N\big)\right). \tag{7.2}
$$

Now fix any real $x \in \mathbb{R}$, let $k \to \infty$, and set
$$
p = p_k := \frac{\log(6k) + x}{\Delta}, \qquad \text{so } e^{-p_k \Delta} = \frac{e^{-x}}{6k}.
$$
Let $N = 6k + 2j$ with $j \in \{0, 1, 2, 3\}$.
1. **Remainder term:** Since $\rho_1 \in (0, 1)$ is fixed independently of $p$ and $k$,
   $$
   e^{8 p_k} \rho_1^{6k + 2j} = e^{8x/\Delta}\,(6k)^{8/\Delta}\,\rho_1^{6k + 2j} \longrightarrow 0 \qquad \text{exponentially fast as } k \to \infty.
   $$
2. **Six leading eigenvalues:** By Theorem 6.2(1), for each $s \in \{+, -\}$ and $r \in \{0, 1, 2\}$,
   $$
   \begin{aligned}
   \left(\frac{\lambda_{s, r}(p_k)}{\Lambda(p_k)}\right)^{6k + 2j}
   &= \omega^{r(6k + 2j)} \exp\!\Big((6k + 2j)\log\!\big(1 + c\,\omega^r e^{-p_k \Delta} + o(e^{-p_k \Delta})\big)\Big)\\
   &= \omega^{2jr} \exp\!\Big((6k + 2j)\cdot \frac{c\,\omega^r e^{-x} + o(1)}{6k} + O(k^{-1})\Big)\\
   &= \omega^{-jr} \exp\!\big(c e^{-x} \omega^r\big) + o(1),
   \end{aligned}
   $$
   where we used $\omega^{6kr} = 1$ and $\omega^{2jr} = \omega^{-jr}$ (note that for $j = 3$, $\omega^{-3r} = 1 = \omega^0$).
3. **Discrete Fourier identity:** For every $t \in \mathbb{R}$ and $j \in \{0, 1, 2\}$,
   $$
   \sum_{r=0}^2 \omega^{-jr} \exp(t \omega^r) = \sum_{m=0}^{\infty} \frac{t^m}{m!} \sum_{r=0}^2 \omega^{(m - j)r} = 3 \sum_{a=0}^{\infty} \frac{t^{3a + j}}{(3a + j)!} = 3 E_j(t).
   $$
   Summing over both wall-reflection sectors $s \in \{+, -\}$ contributes a factor of $2$, giving for $t := c e^{-x} > 0$:
   $$
   \begin{aligned}
   Z_{6k}(p_k) &= \Lambda(p_k)^{6k}\big(6 E_0(t) + o(1)\big),\\
   Z_{6k + 6}(p_k) &= \Lambda(p_k)^{6k + 6}\big(6 E_0(t) + o(1)\big),\\
   Z_{6k + 2j}(p_k) &= \Lambda(p_k)^{6k + 2j}\big(6 E_j(t) + o(1)\big) \qquad (j \in \{1, 2\}).
   \end{aligned}
   $$
   Notice that $E_0(t) = \sum_{a=0}^{\infty} \frac{t^{3a}}{(3a)!} \ge 1 > 0$ for all $t > 0$. Substituting into the interpolated ratio $R_{k, j}(p_k)$ cancels both the factor $6$ and every power of $\Lambda(p_k)$ identically:
   $$
   R_{k, j}(p_k) = \frac{\Lambda(p_k)^{6k + 2j}\big(6 E_j(t) + o(1)\big)}{\Big(\Lambda(p_k)^{6k}\big(6 E_0(t) + o(1)\big)\Big)^{1 - j/3}\Big(\Lambda(p_k)^{6k + 6}\big(6 E_0(t) + o(1)\big)\Big)^{j/3}} \longrightarrow \frac{E_j(c e^{-x})}{E_0(c e^{-x})}.
   $$
This holds for every fixed $x \in \mathbb{R}$ and both $j \in \{1, 2\}$ with the single constant $c = (c_A + c_B)/3 \in (0, \infty)$, proving Theorem 1. $\square$

---

## 8. Summary of Independent Computational Verification

The self-contained script `verify_all.py` (full transcript in `verification_output.txt`, total runtime ~3.5s) independently verifies every analytical reduction, inequality, and scaling claim:
1. **Outward-rounded rational interval arithmetic:** Certifies all geometric constants ($e, \delta, \alpha, \ell_*, \Delta, m, \Delta_2$, $\Delta_2/\Delta \in (1.2867789, 1.2867790)$, $a_0 + f(0) > 1.19 > 1$) and the explicit Hilbert–Schmidt decay constant $c_{\mathrm{HS}} = \frac{\alpha}{2(\sqrt{3} - \alpha)} > 0.02557$.
2. **Linearized cone LP check:** Verifies full-dimensionality (interior margin $\ge 0.1$) and strictly positive linear coercivity (minimum linear slope $\ge 0.061$) across Bulk ($N = 6, 12, 18$), Motif A ($N = 8, 14, 20$), Motif B ($N = 8, 14, 20$), and Motif C ($N = 10, 16$), confirming $\alpha_p = 0$.
3. **Closed-form reductions $I_2$ and $J$:** Verified against direct quadrature to $< 10^{-6}$.
4. **Conjugated bulk operator $\widetilde{K}_{\mathrm{bulk}}$ and defect weights:** Under the similarity conjugation $e^{-\frac{1}{2} A_0 + \frac{1}{2} A'}$, $\max \widetilde{K}_{\mathrm{bulk}} \approx 100.1$ (well-conditioned), yielding $\lambda_{\mathrm{bulk}} \approx 8225.8$, strict spectral gap $|\lambda_2 / \lambda_{\mathrm{bulk}}| \approx 0.8046 < 1$ ($\rho_{\mathrm{bulk}}^{1/3} \approx 0.930$), 3D left-eigenfunction marginal consistency $< 3 \times 10^{-15}$, $c_A \approx 15.12$, $c_B \approx 14.61$, and $c = (c_A + c_B)/3 \approx 9.91$.
5. **Exact nonlinear Euclidean continuum Monte Carlo cross-check ($p = 10^6$):** Confirms agreement between exact nonlinear Euclidean continuum integrals and linearized traces within $< 0.5\%$ coupled difference for Bulk $N = 6$ ($2.30 \times 10^8$), Motif A $N = 8$ ($1.35 \times 10^{12}$), and Motif B $N = 8$ ($1.04 \times 10^{12}$).
6. **Renewal equation & mod-3 Poisson ratio convergence:** Numerically solves $z^{-3} + \eta_A z^{-5} + \eta_B z^{-2} = 1$ at $p = (\log(6k) + x)/\Delta$ for $k = 10^2, 10^3, 10^4, 10^5$ and $x \in \{0.0, 1.5, 2.0, 2.5, 3.5\}$, confirming $O(1/k)$ convergence to $E_j(c e^{-x})/E_0(c e^{-x})$ for both $j = 1, 2$.
7. **Exact discretized reflected transfer-operator equivalence:** Confirms $\operatorname{Tr}(U^N) = \operatorname{Tr}(\widetilde{U}^N) = \operatorname{Tr}(\widetilde{U}_+^N) + \operatorname{Tr}(\widetilde{U}_-^N)$ to machine precision ($< 4 \times 10^{-16}$) for even $N \in \{6, 8, 10, 12\}$.

## References

- [ZC] X. Zhang and Z. Cui, *Defect statistics in a periodic hard-disk channel*, pinned proposer archive at `https://github.com/DelicateNorman/disk-channel-residues/tree/202ae0d3ca348d141f6e921794121e03de231273`.
- [F] Z. Füredi, *The densest packing of equal circles into a parallel strip*, Discrete & Computational Geometry **6** (1991), 95–106, `https://doi.org/10.1007/BF02574677`.
- [GM] M. J. Godfrey and M. A. Moore, *Understanding the ideal glass transition: Lessons from an equilibrium study of hard disks in a channel*, `https://arxiv.org/abs/1411.4893v2`.
- [HF] Y. Hu, L. Fu and P. Charbonneau, *Correlation lengths in quasi-one-dimensional systems via transfer matrices*, `https://arxiv.org/abs/1804.00693v1`.
- [ZGM] Y. Zhang, M. J. Godfrey and M. A. Moore, *Marginally jammed states of hard disks in a one-dimensional channel*, Phys. Rev. E **102**, 042614 (2020), `https://doi.org/10.1103/PhysRevE.102.042614`.
