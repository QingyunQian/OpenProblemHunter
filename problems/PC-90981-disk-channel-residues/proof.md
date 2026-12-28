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
3. **Exact mod-3 Schur complement and Grushin spectral perturbation.** Using a two-ball concentric cross-section $V_{\mathrm{core}} = B_{\varepsilon_1}(q_0) \subset B_{R_{\mathrm{shell}}}(q_0)$ ($\varepsilon_1 \ll R_{\mathrm{shell}}$), we decompose the first-return operator family $\mathcal{F}_p^{\pm}(\lambda)$ into its exact mod-3 bulk part $\mathcal{F}_p^{(0)}(\lambda) = \sum_{s \ge 1} \lambda^{-3s} F_{3s}^{\mathrm{same}}(p)$ and the defect/flip remainder $D_p^{\pm}(\lambda)$. Defining $\Lambda(p) > 0$ as the exact nonlinear root where $\mathcal{F}_p^{(0)}(\Lambda(p))$ has leading eigenvalue $1$ absorbs all $O(1/p^k)$ bulk nonlinearities identically to all orders. Under an explicit similarity conjugation $D_p(u) = \exp(\frac{1}{2} A + \frac{\alpha}{100} t)$, the rescaled nonlinear bulk operator converges in Hilbert–Schmidt norm to a compact strictly positive operator $\widetilde{K}_{\mathrm{bulk}}$ with a strict spectral gap ($\rho_{\mathrm{bulk}} \approx 0.805 < 1$). Applying the exact scalar Grushin equation and Rouché's theorem yields the six leading eigenvalues $\lambda_{\pm, r}(p)/\Lambda(p) = \omega^r(1 + c \omega^r e^{-p\Delta} + o(e^{-p\Delta}))$ ($r = 0, 1, 2$) together with a uniform resolvent bound on $|\lambda| = \rho_1 \Lambda(p)$ ($\rho_1 < 1$ independent of $p$). Because $p = O(\log k)$ at the transition scale, the trace-norm contribution of all remaining eigenvalues decays exponentially in $k$ ($O(e^{11p} \rho_1^{6k}) = O(k^{11/\Delta} \rho_1^{6k}) \to 0$), establishing Theorem 1.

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
\gamma_1 := \frac{\sqrt{3} - \alpha}{\sqrt{3} + \alpha} > 0.9072, \qquad c_{\mathrm{HS}} := \frac{\alpha}{2\sqrt{3}} > 0.024, \qquad c_{\mathrm{env}} := \frac{\alpha}{200} > 4.2 \times 10^{-4}.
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
- $A_0\ge0,A'\le0$. Put $x=A_0,y=-A'$ and $\theta=1/(3/2+c_{\mathrm{gap}})$. Then $\min(L_1,L_2)\le\theta L_1+(1-\theta)L_2=-(1/2-c_{\mathrm{gap}})(x+y)/(3+2c_{\mathrm{gap}})=-c_{\mathrm{HS}}(x+y)$.
- $A_0 \le 0, A' \ge 0$: by the exact symmetry $(A_0, L_1) \leftrightarrow (A', L_3)$, $\min(L_3, L_2) \le -c_{\mathrm{HS}}(|A_0| + |A'|)$.

Combining $0.01 \cdot \text{(i)} + 0.01 \cdot \text{(ii)} + 0.98 \cdot \min(\text{(i)}, \text{(ii)}, \text{(iv)})$ with $\beta = \frac{\alpha}{100}$ produces strictly negative coefficients for every variable simultaneously:
- $|A_0| + |A'|$: $\le -0.98 c_{\mathrm{HS}} + 0.01(0.5) + 0.01(0.5) < -0.013 < -2 c_{\mathrm{env}}$,
- $t'$: $\le 0.01(-1.99\alpha) + 0.99(+0.01\alpha) = -0.01\alpha = -2 c_{\mathrm{env}}$,
- $t_0$: $-\beta = -0.01\alpha = -2 c_{\mathrm{env}}$,
- $\eta_1, \eta', \zeta_2$: each $\le -0.01\alpha = -2 c_{\mathrm{env}}$ (since $\frac{2\sqrt{3}}{\alpha+\sqrt{3}} > 1.9 > 1$).

The polynomial prefactor $1 + (Q - P - M_2)_+ \le C(1 + |A_0| + |A'| + \eta_1 + \eta' + \zeta_2 + t')$ is absorbed by halving the exponential rate from $2 c_{\mathrm{env}}$ to $c_{\mathrm{env}}$. Integrating over $\zeta_2 \in [0, \infty)$ establishes (3.5). Because $K_{\mathrm{bulk}}$ is continuous and strictly positive on $\mathcal{D}_0^2$, Jentzsch's theorem implies that $\lambda_{\mathrm{bulk}} > 0$ is algebraically simple, $\tilde{\ell}_0, \tilde{r}_0 > 0$ obey the pointwise decay inherited from (3.5), and $\rho_{\mathrm{bulk}} < 1$.

(2) We prove a bound on the integrands before integration. This will also give an envelope for the nonlinear kernels in the Taylor shell. In (3.3) the dependence on the input $\eta_1$ at fixed $A_0,t_0$ disappears. We therefore treat the three words
$$
W=(3),\quad (3,5),\quad (3,2,3),
$$
where the digits denote the three step counts in (3.2)–(3.4). Let $v$ consist of all distinct rescaled coordinates, beginning with the input triple, then the intermediate variables and output triple of each successive letter. Shared triples appear once. There are $2\sum W+3\le19$ coordinates. Write $Tv$ for the linear slacks in the displayed constraints of those kernels, including the nonnegative intermediate wall offsets and, at every peak triple, the two slacks $\eta,\gamma-\sqrt{3}(\xi+\eta)$. These are precisely the necessary active constraints. For the five-step letter include $\gamma_4+\gamma'\ge0$. Define the total cost
$$
C(v)=\sum_{\text{new gaps}}\gamma_j+\psi(u)-\psi(u'),\qquad
\psi(u)=\tfrac12 A+\beta t,\qquad
t=\frac{\gamma-\sqrt3(\xi+\eta)}{\alpha+\sqrt3}.
$$
The sum includes each output gap and omits the initial gap. This gives integrand $e^{-C(v)}$ because the prices at shared triples cancel.

Here are details of a finite rational certificate for these small systems. The integer lists in [verify_cones.py](verify_cones.py), divided by $10^8$, give vectors $w$ with all entries between $4\cdot10^{-4}$ and $1$. In the listed order, append the initial peak slacks, then for each letter its output peak slacks followed by its wall offsets and contact slacks in the order implemented there. At $s_0=1.732050807568$ and $a_0=0.08427225460$ in place of $\sqrt3,\alpha$, denote the corresponding matrix and cost row by $T_0,C_0$. Rational elimination gives
$$
\begin{array}{c|c|c|c}
 W&\text{dimensions of }T_0&
\|(T_0^t T_0)^{-1}T_0^t\|_{\infty\to\infty}&
\|C_0-w^tT_0\|_1\\ \hline
(3)&9\times9&<7&<10^{-7}\\
(3,5)&20\times19&<7&<10^{-7}\\
(3,2,3)&21\times19&<7&<10^{-7}
\end{array}
$$
The script uses exact fractions and can be run with Python 3. Squaring the defining radicals brackets both constants between these rational lower endpoints and their values plus $d=10^{-11}$. Each row changes by at most $2d$ in one-norm, and each endpoint price by at most $10d$ by the displayed formula for $t$ and $\alpha+\sqrt3>1.8$. Hence $\|Tv\|_\infty\ge(1/7-2d)\|v\|_\infty>\|v\|_\infty/8$ for nonzero $v$, and $\|C-w^t T\|_1<10^{-6}$.

Even if each slack is only bounded below by $-10^{-8}\|v\|_\infty$, one obtains
$$
C(v)\ \ge\ \left(\frac{4\cdot 10^{-4}}8-2\cdot21\cdot10^{-8}-10^{-6}\right)\|v\|_\infty
\ \ge\ 10^{-6}\|v\|_1 . \tag{3.7}
$$
Indeed, sum the absolute slacks with weights $w$, then subtract twice the weighted negative parts. This proves the explicit majorant $\exp(-10^{-6}\|v\|_1)$ on all three words. Integrating the interior coordinates gives a square-integrable exponential bound in the two endpoint triples. The change (3.1) preserves exponential decay up to a constant in the rate. Strict positivity follows from the strictly positive kernels and integration over interior triples. This argument needs no boundedness of $\widetilde K_A$ on its own.

(3) Using the eigenfunction identities $\tilde{\ell}_0 = \lambda_{\mathrm{bulk}}^{-1} \tilde{\ell}_0 \widetilde{K}_{\mathrm{bulk}}$ and $\tilde{r}_0 = \lambda_{\mathrm{bulk}}^{-1} \widetilde{K}_{\mathrm{bulk}} \tilde{r}_0$, we write
$$
\langle \tilde{\ell}_0, \widetilde{K}_A \tilde{r}_0 \rangle = \lambda_{\mathrm{bulk}}^{-1} \langle \tilde{\ell}_0, (\widetilde{K}_{\mathrm{bulk}} \widetilde{K}_A) \tilde{r}_0 \rangle, \qquad \langle \tilde{\ell}_0, \widetilde{K}_B \tilde{r}_0 \rangle = \lambda_{\mathrm{bulk}}^{-2} \langle \tilde{\ell}_0, (\widetilde{K}_{\mathrm{bulk}} \widetilde{K}_B \widetilde{K}_{\mathrm{bulk}}) \tilde{r}_0 \rangle.
$$
By part (2) and strict positivity of $\tilde{\ell}_0, \tilde{r}_0$ and the kernels, both inner products are finite and strictly positive, so $c_A, c_B, c \in (0, \infty)$. $\square$

---

## 4. Two-Ball Concentric Cross-Section, Exact First-Return Schur Complement, and Non-Core Decay

We establish an **acyclic** hierarchy of fixed geometric constants (independent of $N$ and $p$):

1. **Outer Taylor shell $R_{\mathrm{shell}} > 0$.** Choose $R_{\mathrm{shell}}\le10^{-3}$ so small that on each word in (3.7) every scaled active slack of an admissible nonlinear path is bounded below in its linearized form by $-10^{-8}\|v\|_\infty$. This is possible because the scaled Taylor error for a contact depending on at most two offsets is $O(\|v\|_\infty^2/p)\le O(R_{\mathrm{shell}})\|v\|_\infty$, with bounded second derivatives in these finitely many neighborhoods. The wall constraints are linear. We also take the shell small enough to distinguish the finitely many different local offset and gap values at the minimizing words.
2. **$N$-uniform defect gap $\eta_{\mathrm{glob}}(R_{\mathrm{shell}}) > 0$:** By Lemma 2.1, set
   $$
   \eta_{\mathrm{glob}} := \min\!\left(u_0,\; \delta/10,\; \frac{R_{\mathrm{shell}}}{C_{\mathrm{def}}},\; \frac{R_{\mathrm{shell}}}{C_{\mathrm{bulk}}}\right) > 0.
   $$
   Then:
   - Every periodic configuration of length $N \equiv 0 \pmod{6}$ that leaves the $R_{\mathrm{shell}}$-neighborhood of the $6$ bulk minimizers satisfies $L - N\ell_* \ge \eta_{\mathrm{glob}}$; To see the uniform statement here, below $\delta/10$ in excess, Proposition 2.0(1) forces $A=0$ (since $A\le 2R$) and $D=\sum_i(b_i-2)_+=0$. Thus the peak spacing is exactly three. The local peak and gap control of [ZC] Section 10 used in Lemma 4.1, together with (2.1), gives the stated uniform bound after increasing $C_{\mathrm{bulk}}$ if necessary. Indeed the single peaks have $O(L-N\ell_*)$ error and the intervening offsets lie at the wall to the same accuracy. The peak-adjacent gaps are then $a+O(L-N\ell_*)$ by the nearest-neighbor lower bounds and (2.1), and the intervening gap follows from the row sum with remainder bounded by $R$.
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
3. *Consequently, for every $\lambda \in \mathbb{C}$ satisfying $|\lambda| \ge d_0 p^{-2} e^{-p \ell_*}$, for any fixed $d_0>0$, when $p$ is sufficiently large the resolvent $(\lambda I_Q - Q \widetilde{U}_p Q)^{-1}$ exists on $L^2(\Omega \setminus V, \mu_p)$ and obeys*
   $$
   \big\|(\lambda I_Q - Q \widetilde{U}_p Q)^{-1}\big\|_{L^2(\mu_p)} \le C_3 e^{4p}. \tag{4.4}
   $$

*Proof.* (1) Consider any allowed periodic configuration of even length $N \ge 6$ avoiding $V$. If one row is empty, $L - N\ell_* \ge 0.38 N$. With both rows nonempty, partition $\{0, \dots, N-1\}$ into $\lfloor N/3 \rfloor$ disjoint blocks of $3$ consecutive indices. By the marking construction of [ZC] Section 10, the number $M_{\mathrm{mark}}$ of blocks intersecting the $10$-step neighborhood of any doublet, same-row adjacency, or non-bulk spacing ($b_i \neq 2$) satisfies $M_{\mathrm{mark}} \le C_{\mathrm{mark}}(L - N\ell_*)$. Every remaining unmarked block contains a chosen single peak $i^*$ inside an alternating `pww` segment; since $s_{i^*} \notin V$, we have $|z_{i^*}^{\mathrm{near}} - e| + z_{i^*+1}^{\mathrm{near}} + |g_{i^*} - \frac{1}{2}| \ge \varepsilon_1$, and [ZC] Section 10 bounds this local error by $C_{\mathrm{loc}}(\delta - q_{i^*} + R_{i^*-1})$. Summing over all unmarked blocks gives $\varepsilon_1 M_{\mathrm{unmark}} \le C_{\mathrm{loc}}(L - N\ell_*)$. Since $M_{\mathrm{mark}} + M_{\mathrm{unmark}} = \lfloor N/3 \rfloor \ge N/6$, we obtain $L - N\ell_* \ge c_Q(\varepsilon_1) N$ with $c_Q(\varepsilon_1) := \big(6(C_{\mathrm{mark}} + C_{\mathrm{loc}}/\varepsilon_1)\big)^{-1} > 0$.

(2) Decrease $c_Q$ if necessary so $0<c_Q\le 1/100$. In the kernel of $(Q\widetilde U_p)^m$ the states at $0,\ldots,m-1$ avoid $V$. The state at $m$ may be arbitrary. For $m\ge3$, retain the offsets $z_0,\ldots,z_{m+1}$ and the interior gaps $g_1,\ldots,g_{m-1}$. Replace $g_0,g_m$ by $1$ and close the string with one unit gap or two unit gaps and an extra disk so the resulting length $N=m+2$ or $m+3$ is even. Every new exclusion involving the seam holds since it includes a unit gap. There are at most four unit gaps outside the retained string. Count disjoint triples only among $1,\ldots,m-1$, where the states are unchanged. The same marked and unmarked bounds from part (1) therefore give
$$
\sum_{j=1}^{m-1}(g_j-\ell_*)+4(1-\ell_*)\ge L-N\ell_*
\ge 6c_Q\lfloor(m-1)/3\rfloor\ge2c_Q(m-3).
$$
In particular the interior sum of excesses is at least $c_Qm-2.1$, also true for $m=2$ by nonnegativity of the gap. In the kernel relative to $\mu_p$ the integrated gaps carry $\exp(-p\sum_{j=1}^{m-1}g_j)$. Reserve one unit of pressure to integrate over all positive gaps and offsets, giving a factor at most $1$. For $p\ge10$, the remaining kernel is bounded by
$$
\exp\!\big(-(p-1)((m-1)\ell_*+c_Qm-2.1)\big)
\le e^{3p}\left(C_2p^{-2}e^{-p(\ell_*+c_Q/2)}\right)^m .
$$
Here $2.1+\ell_*<3$ and $\sup_{p\ge10}p^2e^{\ell_*+c_Q-pc_Q/2}<\infty$. Since $\mu_p(\Omega)<1$ in this range, this proves (4.3).

(3) Expanding the Neumann series $(\lambda I_Q - Q \widetilde{U}_p Q)^{-1} = \sum_{m=0}^{\infty} \lambda^{-m-1} (Q \widetilde{U}_p Q)^m$ and using $\|I\| = 1$, $\|Q \widetilde{U}_p Q\| \le \|\widetilde{U}_p\| \le 1$ (Lemma 1.2(1)), and (4.3) for $m \ge 2$ gives
$$
\big\|(\lambda I_Q - Q \widetilde{U}_p Q)^{-1}\big\| \le |\lambda|^{-1}\!\left(1 + |\lambda|^{-1} + C_1 e^{3p}\sum_{m=2}^{\infty}\big(d_0^{-1} C_2 e^{-\frac{1}{2} c_Q p}\big)^m\right) \le C_3 e^{4p}
$$
for all sufficiently large $p$ (since $d_0^{-1} C_2 e^{-\frac{1}{2} c_Q p} < \frac{1}{2}$ and $|\lambda|^{-1} \le d_0^{-1} p^2 e^{p \ell_*}$). $\square$

### Exact Schur Complement Block Resolvent Identity

For every $\lambda \in \mathbb{C}$ with $|\lambda| > r(Q \widetilde{U}_p Q)$ (in particular, for all $|\lambda| \ge d_0 p^{-2} e^{-p \ell_*}$ at large $p$), define the holomorphic compact-operator family on $L^2(V, \mu_p)$ by
$$
\mathcal{F}_p(\lambda) := \sum_{m=2}^{\infty} \lambda^{-m} F_m(p) = \lambda^{-1} P \widetilde{U}_p Q (\lambda I_Q - Q \widetilde{U}_p Q)^{-1} Q \widetilde{U}_p P, \tag{4.5}
$$
which decomposes on $H_\pm$ as $\mathcal{F}_p^{\pm}(\lambda) = \sum_{m=2}^{\infty} \lambda^{-m} F_m^{\pm}(p)$ on $L^2(V_{\mathrm{core}}, \mu_p)$. Since $P \widetilde{U}_p P = 0$, the exact block Schur factorization of $\lambda I - \widetilde{U}_p$ relative to $L^2(\Omega, \mu_p) = \operatorname{Ran}(P) \oplus \operatorname{Ran}(Q)$ gives:
1. A complex number $\lambda$ with $|\lambda| > r(Q \widetilde{U}_p Q)$ belongs to $\sigma(\widetilde{U}_p|_{H_\pm})$ if and only if $1 \in \sigma(\mathcal{F}_p^{\pm}(\lambda))$. Multiplicities here refer to characteristic values of the analytic pencil $I-\mathcal F_p^\pm(\lambda)$. This follows from the invertible triangular factors and the invertible $Q$ block. In particular the simple scalar zeros proved below give simple resolvent poles with rank-one residues.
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
For real $\Lambda>r(Q\widetilde U_pQ)$, $\mathcal F_p^{(0)}(\Lambda)$ is compact and positivity improving. In the three-step return one may choose both intermediate gaps greater than one so that the intermediate states avoid $V$ and all required inequalities hold. Its leading eigenvalue depends continuously and strictly decreasingly on $\Lambda$ by positivity and comparison against the two positive eigenvectors. For sufficiently large $p$, the bracketing argument in Lemma 5.1 below proves existence of the unique positive root in this interval, which we denote by $\Lambda(p)$, satisfying
$$
\mu_0\big(\mathcal{F}_p^{(0)}(\Lambda(p))\big) = 1. \tag{5.3}
$$
Because $\Lambda(p)$ is defined from the **exact nonlinear** bulk family $\mathcal{F}_p^{(0)}$, all $O(1/p^k)$ nonlinear bulk corrections to the free energy per disk are absorbed identically into $\Lambda(p)$.

### Rescaling and Conjugation on $L^2(V_{\mathrm{core}})$

Write $z_0=e+\xi/p$, $z_1=\eta/p$, $g_0=\frac12+\gamma/p$ and let $\mathcal D_p$ denote the resulting exact core domain. Use $\mathcal H=L^2(\mathbb R\times[0,\infty)\times\mathbb R,du)$, extending kernels by zero off their actual domains, including the limiting kernels supported on $\mathcal D_0$. This accounts for the small difference between the nonlinear and tangent domains. Their indicators converge almost everywhere. In raw rescaled coordinates the measure is $p^{-3}e^{-p/2}e^{-\gamma}du$. We transport functions by composition with the coordinate map, then multiply by $D_\beta^{-1}$. Thus the last gap in a Lebesgue kernel keeps its full $e^{-\gamma'}$ factor, exactly as in Section 3. The weight $e^{-\gamma}$ enters the norm comparison below. Extend $\psi$ and $D_\beta=e^\psi$ by their same linear and exponential formulas even where $t<0$. At $\lambda=z\Lambda(p)$ the operators are
$$
\widehat{F}_m^{\mathrm{same}}(p) := \Lambda(p)^{-m} D_\beta^{-1} F_m^{\mathrm{same}}(p) D_\beta, \qquad \widehat{F}_m^{\mathrm{flip}}(p) := \Lambda(p)^{-m} D_\beta^{-1} F_m^{\mathrm{flip}}(p) D_\beta.
$$
Crucially, on $V_{\mathrm{core}}$, $|A| \le (\alpha + 1)\varepsilon_1 p < 1.1 \varepsilon_1 p$ and $|t| \le 3\varepsilon_1 p$, so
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
   - *Fix any $\rho_1 \in (\max\{1/2,\rho_{\mathrm{bulk}}^{1/3}\}, 1)$ independent of $p$. For all sufficiently large $p$, $\widehat{\mathcal F}_p^{(0)}(1)$ has simple leading eigenvalue $1$ with left and right eigenfunctions positive on $\mathcal D_p$, denoted by $\tilde{\ell}_p, \tilde{r}_p \in \mathcal{H}$ converging in $\mathcal H$ norm to $\tilde{\ell}_0, \tilde{r}_0$, rank-one spectral projection $\Pi_p = \frac{|\tilde{r}_p\rangle\langle \tilde{\ell}_p|}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle}$, and uniformly bounded reduced resolvent*
     $$
     \sup_{|z|\ge\rho_1}\left\|\left[(I-\Pi_p)(I-\widehat{\mathcal F}^{(0)}_p(z))(I-\Pi_p)\right]_{\ker\Pi_p}^{-1}\right\|\le C_{\mathrm{res}},\qquad
     \sup_{|z|=\rho_1}\|(I-\widehat{\mathcal F}^{(0)}_p(z))^{-1}\|\le C_{\mathrm{res}}. \tag{5.6}
     $$

*Proof.* (1) Split the intermediate coordinates $(z_2, g_1, g_2)$ of $F_3^{\mathrm{same}}(p)(u, u')$ into the outer Taylor shell $\{z_2 \le R_{\mathrm{shell}}, |g_1 - b| \le R_{\mathrm{shell}}, |g_2 - a| \le R_{\mathrm{shell}}\}$ and its complement.
- *Outside the shell:* Closing $(s_0, s_1, s_2, s_3)$ with $3$ bulk steps into a $6$-disk periodic ring costs at most $24 \varepsilon_1$ at the seam; because the intermediate state leaves $B_{R_{\mathrm{shell}}}$, the shell bound of Section 4 gives excess $\ge \eta_{\mathrm{glob}}$. Subtracting the seam cost ($24\varepsilon_1$) and the conjugation factor ($2.5\varepsilon_1$ from (5.4)), inequality (4.1) leaves net excess $\ge \frac{1}{2}\eta_{\mathrm{glob}} > 0$, so the outside-shell Hilbert–Schmidt norm is $O(e^{-\frac{1}{4}\eta_{\mathrm{glob}} p}) \to 0$.
- *Inside the shell.* In the raw Lebesgue kernel each step contributes two differentials of scale $1/p$, and each new gap contributes its full exponential. After removing $p^{-6}e^{-3p\ell_*}$ the conjugated integrand is bounded by $e^{-10^{-6}\|v\|_1}$ by (3.7). The indicator functions converge off the finitely many active contact hyperplanes. Integrating the internal variables and using the remaining exponential bound in the two endpoint triples gives Hilbert–Schmidt convergence by dominated convergence.

(2) First work with any trial normalization $L_p=b_0 p^{-2}e^{-p\ell_*}$ for $b_0$ in a fixed compact subinterval of $(0,\infty)$, using $L_p$ in place of $\Lambda(p)$ in all hats. Fix once and for all
$$
m_0=\max\{8,\lceil 32/c_Q\rceil\}.
$$
This counts **individual disk steps**, including for a return with $m=3s$. The estimates are uniform for $|z|\ge1/2$.
- For $m>m_0$ use $F_m=P\widetilde U_p(Q\widetilde U_p)^{m-1}P$. By (4.3), (5.4) and $\|\widetilde U_p\|\le1$, the sum of the two normalized Hilbert–Schmidt norms multiplied by $|z|^{-m}$ is at most
$$
C e^{5p}\big(C'e^{-c_Qp/2}\big)^m
\le C e^{5p-c_Qmp/4}
$$
for sufficiently large $p$. The factor for the missing step is at most a constant times $p^2e^{p(\ell_*+c_Q/2)}$, absorbed together with $e^{2.5\varepsilon_1p}$ into $e^{2p}$. Summing the geometric bound even with a factor $m^2$ gives $O(e^{-3p})$. This is both $O(e^{-p})$ and $O(e^{-2p\Delta})$.
- For $s\ge2$ with $3s\le m_0$, all intermediate states in the first return avoid $V$. Split the path as follows.
  - *Subcase 2a.* If the path is in the outer shell of the bulk word, an internal peak such as the one at step three is outside the core. At least one scaled coordinate there has size greater than $\varepsilon_1p$. Concatenating the bounds (3.7) for the individual three-step words cancels all internal prices. Reserve half the exponent for integration. The rest gives $O(e^{-10^{-6}\varepsilon_1p/2})$ in Hilbert–Schmidt norm.
  - *Subcase 2b:* At least one intermediate state leaves $B_{R_{\mathrm{shell}}}$. Closing the path into a periodic ring of length $N \equiv 0 \pmod{6}$ costs at most $48\varepsilon_1$ at the seam plus $2.5\varepsilon_1$ from (5.4), while leaving $B_{R_{\mathrm{shell}}}$ costs at least $\eta_{\mathrm{glob}} \ge 200 \varepsilon_1$ by (4.1), yielding net excess $\ge \frac{1}{2}\eta_{\mathrm{glob}}$ and Hilbert–Schmidt norm $O(e^{-\frac{1}{4}\eta_{\mathrm{glob}} p})$.
Summing over $s \ge 2$ proves (5.5).

(3) For trial $L_p$, (1) and (2) give the norm limit $z^{-3}b_0^{-3}\widetilde K_{\mathrm{bulk}}$, uniformly for $|z|\ge1/2$. At $z=1$ the leading eigenvalue thus approaches $\lambda_{\mathrm{bulk}}/b_0^3$. Bracket $\lambda_{\mathrm{bulk}}^{1/3}$ by two fixed positive trial values. Both trial scales exceed the non-core spectral radius for large $p$ by (4.3). Strict monotonicity and continuity prove (5.3), and arbitrarily tight brackets yield the claimed asymptotic. This also validates (2) at the exact root. The isolated simple eigenvalue and its spectral projection converge by a fixed small Riesz contour, giving convergence of the normalized left and right eigenfunctions. Here and below $\widehat{\mathcal F}^{(0)}_p(z)$ denotes the conjugated family evaluated at $z\Lambda(p)$. Its limit is $z^{-3}\widetilde K_{\mathrm{bulk}}/\lambda_{\mathrm{bulk}}$. On the complementary limiting subspace this has spectral radius at most $\rho_{\mathrm{bulk}}/\rho_1^3<1$. The inverse of the complementary compression of identity minus that family is uniformly bounded by continuity on the compact set $|1/z|\le1/\rho_1$. The same applies on the full space on the circle. Adding the projection to the complementary compression to act on the whole space, then using norm convergence and the Neumann lemma, proves (5.6). $\square$

---

## 6. Defect Perturbation Bounds, Exact Grushin Equation, and Leading Six Eigenvalues

### Lemma 6.1 (Operator-Norm Bound and First-Order Matrix Elements of $\widehat{D}_p^{\pm}(z)$)
*Let $\widehat{D}_p^{\pm}(z) := D_\beta^{-1} D_p^{\pm}(z \Lambda(p)) D_\beta$ on $\mathcal{H}$. Then uniformly for all $|z| \ge \rho_1$ as $p \to \infty$:*
1. *(Global operator-norm smallness)*
   $$
   \big\|\widehat{D}_p^{\pm}(z)\big\|_{\mathcal{H}} \le C \, e^{-0.95\, p \Delta}. \tag{6.1}
   $$
2. *(Exact first-order matrix element)*
   $$
   \frac{\big\langle \tilde{\ell}_p,\, \widehat{D}_p^{\pm}(z)\, \tilde{r}_p \big\rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle} = e^{-p \Delta}\Big(z^{-2} c_B + z^{-5} c_A + o(1)\Big), \tag{6.2}
   $$
   *where the $o(1)$ error is uniform on $\{|z| \ge \rho_1\}$ and independent of the parity sign $\pm$.*

*Proof.* To close a same-sector path of $m$ steps, use an additional three steps for $m$ odd or six for $m$ even. Between two core triples add the wall offset $z_2=0$ and use gaps $g_1=b+8\varepsilon_1$, $g_2=a+8\varepsilon_1$ before the target triple. The active lower bounds change from bulk values by at most $2\varepsilon_1\max_{|t|\le h}|b'(t)|<7\varepsilon_1$ and the perturbation of an existing gap is at most $\varepsilon_1$. The remaining inequalities are slack. A six-step bridge uses an exact peak between two such bridges. Reflection gives the same construction at the other wall. Each bridge of three steps costs less than $24\varepsilon_1$ in excess over three bulk steps, so the total added cost is at most $48\varepsilon_1$. The raw kernel counts gaps $g_1,\ldots,g_m$, so the closing path counts the terminal return to $g_0$. The similarity changes exponents by at most $2.5\varepsilon_1$ by (5.4). For any fixed number of steps the resulting lower action bounds transfer to Hilbert–Schmidt upper bounds up to a polynomial in $p$. Reserve a unit of pressure to integrate all unbounded intermediate gaps as in Lemma 4.1. The rescaled endpoint volumes and normalization factors after extracting the bulk exponential are polynomial in $p$.

**Proof of (1):**
- For $m>m_0$, the weighted tail is $O(e^{-3p})=O(e^{-2p\Delta})$ by the individual-step estimate of Lemma 5.1(2).
- For $2 \le m \le m_0$ with $m \equiv 2 \pmod{3}$: the closed ring has $N \equiv 2 \pmod{6}$, so Proposition 2.0(2) gives $L - N\ell_* \ge \Delta$. Subtracting $50.5\varepsilon_1 \le 0.025 \Delta$ (by (4.1)) leaves net excess $\ge 0.975 \Delta$, and integrating over the $m - 1$ intermediate disks using (2.1) yields $\|\widehat{F}_m^{\mathrm{same}}(p)\|_{\mathrm{HS}} \le C p^A e^{-0.975 p\Delta} \le C' e^{-0.95 p\Delta}$. For $m = 2$, $F_2^{\mathrm{same}}$ has only $1$ intermediate gap $g_1$ and $0$ intermediate $z$'s, so $\|(I_2)\|_{\mathrm{HS}} \le C p^A e^{-0.975 p\Delta}$ directly on the bounded domain $V_{\mathrm{core}}$.
- For $2 \le m \le m_0$ with $m \equiv 1 \pmod{3}$: the closed ring has $N \equiv 4 \pmod{6}$, so Proposition 2.0(2) gives $L - N\ell_* \ge \Delta_2 = 1.28678\,\Delta$. Subtracting $50.5\varepsilon_1 \le 0.025\Delta$ leaves net excess $\ge 1.26\Delta$, so $\|\widehat{F}_m^{\mathrm{same}}(p)\|_{\mathrm{HS}} \le C e^{-1.20 p\Delta}$.
- For a wall flip of $2\le m\le m_0$ take the path and its reflected copy and join their endpoints by two three-step bridges, one at each wall. This gives an even ring of length $2m+6$ containing both sectors. Hence $A\ge1$, $R\ge B\ge1/2$ and the total excess is at least $0.0625$ by Proposition 2.0(1). Subtract the two bridge costs and divide by two. Even after the similarity loss the resulting lower bound $0.03125-26.5\varepsilon_1$ exceeds $10\Delta$ strictly. Thus $\|\widehat F_m^{\mathrm{flip}}\|_{\mathrm{HS}}\le C e^{-10p\Delta}$.
Summing over $m$ proves (6.1).

**Proof of (2).** The tail, all wall flips and the terms with $m\equiv1\pmod3$ contribute $o(e^{-p\Delta})$ by part (1). Put $H_j=\widehat F_j^{\mathrm{same}}(p)$ and $B_p=\sum_{s\ge1}H_{3s}$. For each remaining $2\le m\le m_0$ with $m\equiv2\pmod3$, use the **exact** left and right identities at the nonlinear root to write
$$
\langle\tilde\ell_p,H_m\tilde r_p\rangle
=\langle\tilde\ell_p,B_p H_m B_p\tilde r_p\rangle
=\sum_{s,t\ge1}\langle\tilde\ell_p,H_{3s} H_m H_{3t}\tilde r_p\rangle .
$$
By Lemma 5.1 the sums of the two flanking norms are bounded. Terms with either $3s>m_0$ or $3t>m_0$ are $O(e^{-3p})$ in total by the same tail estimate and (6.1)'s individual bounds. There are only finitely many other triples.

For a fixed triple let $M=3s+m+3t$. Close the **whole** segment by the preceding bridges into a ring with $N\equiv2\pmod6$. Outside the minimizing shells, Lemma 2.1 gives at least $\Delta+\eta_{\mathrm{glob}}$ in excess. The bridge and similarity losses total at most $50.5\varepsilon_1$, so the product restricted to this complement has Hilbert–Schmidt norm $O(e^{-p(\Delta+\eta_{\mathrm{glob}}/4)})$. All internal price factors cancel.

Inside a minimizing shell, each core triple must be a peak triple of the minimizing word by separation of the local values. The successive peak spacings are all three except for one five (A) or one two (B). Thus only the middle segment can contain the exceptional spacing, since its length alone is two modulo three. There is at least one ordinary three on each side. Group the exceptional spacing together with the preceding three for A, or with the preceding and following threes for B. The other letters are single threes. With $v$ listing all distinct scaled displacement coordinates of this entire path, (3.7) gives the explicit majorant
$$
C_M\exp(-10^{-6}\|v\|_1)
$$
for the integrand after multiplication by $e^{p\Delta}$. Indeed all shared triples have their prices canceled, and all coordinates occur at least once. The $2M$ new differentials cancel $p^{2M}$, the reference gaps sum to $M\ell_*+\Delta$, and the remaining normalization tends to $\lambda_{\mathrm{bulk}}^{-M/3}$. The bound is integrable in the internal coordinates and leaves an $L^2$ exponential in the two exterior triples. An internal peak of any single first-return factor must lie outside its core. Such a peak forces $\|v\|_1\ge p\varepsilon_1$ and gains $e^{-10^{-6}p\varepsilon_1/2}$ while reserving half the exponent for integration. This removes every $s>1$, $t>1$, $m\ge8$, and also a five-step middle segment formed by a two and a three in either order.

Only $(3,5,3)$ with a genuine A spacing and $(3,2,3)$ with a B spacing remain. Their core endpoints are automatically inside the fixed core at every fixed rescaled interior point for sufficiently large $p$. Non-peak states remain outside it. Except on the linear contact hyperplanes the feasibility indicators converge to those of Section 3. Dominated convergence with the preceding majorant therefore gives **Hilbert–Schmidt** convergence on $\mathcal H$:
$$
\begin{aligned}
 e^{p\Delta}H_3 H_5 H_3
 &\longrightarrow\lambda_{\mathrm{bulk}}^{-11/3}\widetilde K_{\mathrm{bulk}}\widetilde K_A\widetilde K_{\mathrm{bulk}},\\
 e^{p\Delta}H_3 H_2 H_3
 &\longrightarrow\lambda_{\mathrm{bulk}}^{-8/3}\widetilde K_{\mathrm{bulk}}\widetilde K_B\widetilde K_{\mathrm{bulk}}.
\end{aligned}
$$
The first line uses the bound for the word $(3,5)$ followed by that for $(3)$. Equation (3.3) alone would lack decay in the input $\eta_1$. Convergence of the left and right vectors in $\mathcal H$ now suffices by the operator norm bound. Moving the outer limiting bulk factors onto those eigenvectors contributes $\lambda_{\mathrm{bulk}}^2$ in each case by positivity and Tonelli's theorem. After division by the limiting pairing, (3.6) gives $c_A$ and $c_B$, respectively. Restoring $z^{-5}$ and $z^{-2}$ proves (6.2), uniformly since $|z|\ge\rho_1$. $\square$

### Theorem 6.2 (Exact Asymptotics of the Six Leading Eigenvalues and Uniform Resolvent Bound)
*For all sufficiently large $p$:*
1. *In each parity sector $H_+$ and $H_-$, $\widetilde{U}_p|_{H_\pm}$ has **exact count three** eigenvalues (counting algebraic multiplicity) in $\{|\lambda| > \rho_1 \Lambda(p)\}$, denoted $\lambda_{\pm, 0}(p), \lambda_{\pm, 1}(p), \lambda_{\pm, 2}(p)$, which are simple and satisfy as $p \to \infty$:*
   $$
   \frac{\lambda_{\pm, r}(p)}{\Lambda(p)} = \omega^r \left(1 + c\,\omega^r e^{-p\Delta} + o\big(e^{-p\Delta}\big)\right) \qquad (r \in \{0, 1, 2\}), \qquad c = \frac{c_A + c_B}{3} \in (0, \infty). \tag{6.3}
   $$
2. *On the circle $|\lambda| = \rho_1 \Lambda(p)$, the full resolvent of $\widetilde{U}_p$ on $L^2(\Omega, \mu_p)$ satisfies*
   $$
   \sup_{|\lambda| = \rho_1 \Lambda(p)} \big\|(\lambda I - \widetilde{U}_p)^{-1}\big\|_{L^2(\mu_p)} \le C_4 e^{9p}. \tag{6.4}
   $$

*Proof.* Set $\lambda = z \Lambda(p)$ and work on $\mathcal{H}$ via the conjugation $D_\beta$. By Lemma 5.1(3) and Lemma 6.1(1), for $|z| \ge \rho_1$ we have $\mathcal{F}_p^{\pm}(z\Lambda(p)) \sim \widehat{\mathcal{F}}_p^{(0)}(z) + \widehat{D}_p^{\pm}(z)$ with $\|\widehat{D}_p^{\pm}(z)\|_{\mathcal{H}} \le C e^{-0.95 p\Delta} \to 0$.

*Counting eigenvalues in $\{|z|>\rho_1\}$.* Choose a fixed $0<r_*<(1-\rho_1)/3$ small enough that the three disks about $\omega^r$ are disjoint. On $|z|\ge\rho_1$ outside those disks the inverse of $I-z^{-3}\widetilde K_{\mathrm{bulk}}/\lambda_{\mathrm{bulk}}$ is uniformly bounded by compactness in $1/z$. By the norm limit of Lemma 5.1 and (6.1), the perturbed family is invertible there for large $p$, with
$$
\sup_{|z| = \rho_1} \big\|\big(I - \widehat{\mathcal{F}}_p^{\pm}(z)\big)^{-1}\big\|_{\mathcal{H}} \le 2 C_{\mathrm{res}}.
$$
By (4.3)–(4.4) with $d_0=\rho_1\lambda_{\mathrm{bulk}}^{1/3}/2$, we have $\|R_Q\|\le C e^{4p}$. Write $X=\lambda^{-1}(I-\mathcal F_p(\lambda))^{-1}$ on the original space. Then $\|X\|\le Cp^2e^{(\ell_*+2.5\varepsilon_1)p}$ by (5.4). In (4.6) the lower right block is
$$
R_Q+R_Q Q\widetilde U_p P X P\widetilde U_p Q R_Q .
$$
Using $\|\widetilde U_p\|\le1$, the sum of all four block norms is at most
$$
\|R_Q\|+(1+\|R_Q\|)^2\|X\|
\le C e^{4p}+C p^2 e^{(8+\ell_*+2.5\varepsilon_1)p}
\le C_4e^{9p}.
$$
This proves (6.4).

*Exact scalar reduction.* In each disk put $P_0=\Pi_p$, $Q_0=I-P_0$, $A(z)=\widehat{\mathcal F}_p^{(0)}(z)$ and $D(z)=\widehat D_p^\pm(z)$. For $T=A$ or $A+D$ let
$$
S_T(z)=Q_0\left[Q_0(I-T(z))Q_0\big|_{\ker P_0}\right]^{-1}Q_0,\qquad
[T]=\frac{\langle\tilde\ell_p,T\tilde r_p\rangle}{\langle\tilde\ell_p,\tilde r_p\rangle}.
$$
The complementary inverse exists uniformly by (5.6) and (6.1). Here the projection is fixed at the exact root and need not commute with $A(z)$ away from it. The Schur complement is the holomorphic scalar
$$
g_T(z)=1-[T(z)]-[T(z)S_T(z)T(z)],\qquad g_p^\pm=g_{A+D} . \tag{6.5}
$$
Its zeros are precisely the characteristic values in the disk. The exact block inverse at a simple zero has a simple pole with rank-one residue, preserved under all the analytic invertible factors in (4.6).

Write $z=\omega^r(1+\epsilon)$. At the center $A(\omega^r)=A(1)$, so its two off-diagonal blocks vanish. On the disk they are $O(|\epsilon|)$ by uniform derivative bounds from Lemma 5.1 on a slightly larger disk. Both the perturbed and unperturbed scalars converge uniformly to $1-z^{-3}$. For the local expansion, set $\mu_p(z)=[A(z)]$. Then

1. Writing $z = \omega^r(1 + \epsilon)$, exact $\mathbb{Z}_3$-invariance (5.2) gives $\widehat{\mathcal{F}}_p^{(0)}(\omega^r(1+\epsilon)) = \sum_{s=1}^\infty (1+\epsilon)^{-3s} \widehat{F}_{3s}^{\mathrm{same}}(p)$, so by Lemma 5.1(2)
   $$
   \mu_p'(\omega^r) = -\omega^{-r} \frac{\langle \tilde{\ell}_p, \sum_{s=1}^\infty 3s \widehat{F}_{3s}^{\mathrm{same}}(p) \tilde{r}_p \rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle} = -3\omega^{-r}\big(1 + O(e^{-c_6 p})\big),
   $$
   and hence $1 - \mu_p(\omega^r(1+\epsilon)) = 3\epsilon(1 + O(e^{-c_6 p})) + O(\epsilon^2)$.
2. By Lemma 6.1(2) and $\omega^{-2r} = \omega^{-5r} = \omega^r$,
   $$
   \frac{\langle \tilde{\ell}_p,\, \widehat{D}_p^{\pm}(\omega^r(1+\epsilon)) \tilde{r}_p \rangle}{\langle \tilde{\ell}_p, \tilde{r}_p \rangle} = e^{-p\Delta}\Big(\omega^r(c_A + c_B) + O(|\epsilon|) + o(1)\Big).
   $$
3. By (5.6) and (6.1), the last term of (6.5) is bounded by
   $$
   C\big(|\epsilon|+e^{-0.95p\Delta}\big)^2 .
   $$

By Rouché's theorem comparing $g_p^\pm$ with $1-z^{-3}$ on $|z-\omega^r|=r_*$, there is exactly one zero, counted with multiplicity. On $|\epsilon|=e^{-p\Delta/2}$ the bounds above show $g_p^\pm=3\epsilon+o(|\epsilon|)$ uniformly. A second application gives $|\epsilon_{\pm,r}|\le e^{-p\Delta/2}$ for this simple zero. In the scalar equation the $O(|\epsilon|^2)$ and $O(|\epsilon|e^{-0.95p\Delta})$ terms are then $o(1)|\epsilon|$ and the pure quadratic perturbation is $o(e^{-p\Delta})$. Consequently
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
Taking the trace norm and applying Lemma 1.2(3) ($\|\widetilde{U}_p^4\|_1 \le h^4 p^{-4} e^{-4 p f(0)} \le 1$) and Theorem 6.2(2) ($\|(\lambda I - \widetilde{U}_p)^{-1}\| \le C_4 e^{9p}$), together with $\Lambda(p)^{-3} \le C p^6 e^{3 p \ell_*} \le e^{2p}$ for large $p$, yields
$$
\big|\operatorname{Tr}(R_p^N)\big| \le \|R_p^N\|_1 \le \rho_1^{N - 3} \Lambda(p)^{N - 3} \cdot 1 \cdot C_4 e^{9p} \le C_5\, e^{11p}\, \rho_1^N\, \Lambda(p)^N. \tag{7.1}
$$
Hence, for every even $N \ge 6$ and all sufficiently large $p$:
$$
Z_N(p) = \operatorname{Tr}(\widetilde{U}_p^N) = \Lambda(p)^N \left(\sum_{s \in \{+, -\}} \sum_{r=0}^2 \left(\frac{\lambda_{s, r}(p)}{\Lambda(p)}\right)^N + O\!\big(e^{11p} \rho_1^N\big)\right). \tag{7.2}
$$

Now fix any real $x \in \mathbb{R}$, let $k \to \infty$, and set
$$
p = p_k := \frac{\log(6k) + x}{\Delta}, \qquad \text{so } e^{-p_k \Delta} = \frac{e^{-x}}{6k}.
$$
Let $N = 6k + 2j$ with $j \in \{0, 1, 2, 3\}$.
1. **Remainder term:** Since $\rho_1 \in (0, 1)$ is fixed independently of $p$ and $k$,
   $$
   e^{11 p_k} \rho_1^{6k + 2j} = e^{11x/\Delta}\,(6k)^{11/\Delta}\,\rho_1^{6k + 2j} \longrightarrow 0 \qquad \text{exponentially fast as } k \to \infty.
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
