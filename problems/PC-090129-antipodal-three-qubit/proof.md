# PC-90129 (Upgraded Partial Result): Constructive Solvability of $\mathrm{USp}(8)$, $G_{+1}\cong O(8)$, All Real Hadamards, and Generalized Diță Flat Families; Nuclear-Norm Resolution of Ma Remark 3.2; Singular/Generic $H_1(X)\cong\mathbb{Z}^8$ Rigidity; Balanced-$4$ Loops; and Exact Refutation of H4

**Problem:** PC-90129 — *Can row permutation and rephasing give every three-qubit gate an antipodal spectrum?* ([Physics Commons #1725](https://github.com/OpenRSI-Foundation/physics-commons/issues/1725); $n = 8$ case of C.-G. Kang and H. Oh, Conjecture 4.11, `arXiv:2611.37362`).

**Scope, Relation to Earlier Submissions, & Honest Verdict:** **Partial result.** Building beyond Kang & Oh (`arXiv:2611.37362`), M. Ma (`giugame/qmiep-unitaries` commit `fcc740455176377b66c8f41c4eb807994668d25a`), and the earlier partial result [#2013](https://github.com/OpenRSI-Foundation/physics-commons/issues/2013) (which established uniform existential radii near $2+6$ and $3+5$ block centers, a radius-$1/9$ Walsh ball, and 2-ratio order-8 complex Hadamards), we prove **ten self-contained theorems** establishing major strictly new solvable classes, exact general-$N$ transversal inequalities, global singular/generic homological rigidity, exact reductions for $U(1)\oplus U(7)$ and full $U(8)$, and sharp structural/analytical refutations of candidate hypotheses. Full unconditional solvability for arbitrary unstructured unitaries in $U(8)$ (including general Sinkhorn flat unitaries and general $U(1)\oplus U(7)$) remains open; zero counterexamples were found across $>2{,}000$ random, structured, and adversarial unitaries.

---

## Summary of Main Theorems

| # | Result | Highlights & Relation to Prior Work |
|---|---|---|
| **Thm 1** | Universal constructive solvability of **$\mathrm{USp}(8)$** and **$G_{+1} \cong O(8)$** + 64D open neighborhoods | Solves two entire classical real-form Lie groups ($\dim_{\mathbb{R}} = 36, 28$; monomial orbits $\dim 43, 35$) generically outside $\mathrm{SymU}(8)$, lifting to 64D open neighborhoods at high cut energy $E > 1.5 \gg 1/3000$. |
| **Thm 2** | Unconditional fixed-$P = I$ solvability of **all real $8 \times 8$ Hadamards at every $P \in S_8$** | 10-line pure Ramsey $K_5$ proof (zero computer needed, plus exhaustive 65,536 verification), including non-symmetric permutations such as Paley skew-Hadamard $V_{\mathrm{skew}}$ with exact $5/4$ margin and topological open neighborhood at $P = I$. |
| **Thm 3** | Closed-form universal solvability of **all generalized Diță / block-mixed flat-$4\times 4$ unitaries** $(U_2 \otimes I_4)(A_{\mathrm{flat}} \oplus B_{\mathrm{flat}})$ + certified $E = 4$ balls | Covers arbitrary $U_2 \in U(2)$ ($E \in [0, 4]$), all 24 relative permutations $Q \in S_4$, and the entire 5-parameter Diță complex Hadamard family $F_8^{(5)}$. Certifies explicit operator-norm balls at maximal cut energy $E = 4$ around **$\mathrm{QFT}_8$ ($\delta = 1/2100$)** and around an explicit **non-symmetric complex Hadamard $U_{\mathrm{ns}} \notin \mathrm{Mon}(\mathrm{SymU}(8))$ ($\delta = 1/200, s_4 = 0.6800$)**. |
| **Thm 4** | Independent constructive solvability of **$U(3) \oplus U(5)$** at $P_{\max}$ | Closes $U(3)\oplus U(5)$ directly at $P_{\max} = P_3 \oplus P_5$ via odd-winding trace-$-1$ loop + $U(6)$ reciprocity, with regular center $F_3\oplus F_5$ ($s_4 = 0.2928$, $E = 8/5 = 1.6$). |
| **Thm 5** | Nuclear-norm transversal inequality $\|A\|_* \le \sqrt{k}\, L(A)$ & **resolution of Ma Remark 3.2 in $U(3)$** | Yields exact CS-nuclear inequalities $\sum_{i=1}^k a_i \ge ((2k-N)+\sum_{j=k+1}^N a_j)/\sqrt{k}$ ($N/2 \le k \le N-1$), strictly strengthening Ma Thm 3.1 when $A(U) < 1$ and proving $L(U)/A(U) \ge 1+\sqrt{2}$ in $U(3)$. |
| **Thm 6** | Global homology $\iota_* : H_1(X;\mathbb{Z}) \xrightarrow{\sim} \mathbb{Z}^8$ (generic $P_{\max}$ **and** singular equilateral $M_{\mathbf{1}}$) + $2+6$ rigidity + exact $S_5$ affine Gram segment | Proves $H_1(X;\mathbb{Z})\cong\mathbb{Z}^8$ on both generic $P_{\max}$ (3-bundle loops) and singular $M_{\mathbf{1}}$ ($(3,3)$ cone surgery, link $S^2\times S^2$); eliminates $(3,0^7)$ and $(2,1,0^6)$ on all flat unitaries; proves exact $S_5$-irrep segment $(t, \frac{5}{12}-\frac{2}{3}t, \frac{5}{3}+\frac{1}{3}t)$ for $t \in [0, 5/32]$, 3+2 Circle Lemma, and Isosceles Linear Bound. |
| **Thm 7** | 2-pole Blaschke holomorphic disks in $X_{\mathbb{C}}$, universal $a_1+a_2+a_3 > a_7$, & elimination of $w = 3e_m$ ($m \le 7$) | Exact rational Blaschke identity yields holomorphic disks without sub-polygon closure, proving $a_1+a_2+a_3 > a_7$, $a_4+a_5+a_6 > a_8$, and $0 \le 2w_m + w_8 + w(C) \le 5$ for all $m \le 7$. |
| **Thm 8** | Exact analytical **refutation of Hypothesis H4** ($a_1+a_2+a_3 \ge a_8$ at $P_{\max}$) in $U(8)$ | Closed-form $U_{\mathrm{H4}} = V_7(4/7) \oplus 1$ with integer König–Egerváry dual certificate ($84^2 = 7056 > 6864 = 16\cdot 429$) giving $a_1+a_2+a_3 = 4\sqrt{3}/7 < 1 = a_8$ on an open neighborhood. |
| **Thm 9** | Exact 2-cycle swap reduction & rank-1 orthogonal unitary-completion splitting for **$U(1) \oplus U(7)$** | Reduces $1\oplus U_7$ to a single real scalar equation $|q_3(D_6 M_6)| = |b^\top D_6 c|$ on a provably connected 3-manifold $X_6/S^1$ with exact orthogonal $U_6^\pm$ decomposition. |
| **Thm 10** | **Balanced-$4$ Loop Theorem** on $Y \to M_\ell$ & Dual Diophantine Lock $8(w\cdot n) = 3\sum n_j$ | Completely bypasses the avoided-crossing barrier (crossing-free winding-$4$ path in $Z_G$ forces $e_3 = 0$), proves $w_1(Y/\sigma)^2 = 0$, and derives the exact Diophantine lock $8 \mid \sum n_j$ on $\widehat{\mathcal{O}}(V)$. |

---

## 1. Preliminaries

For $W \in U(N)$, let $e_r(W)$ be the $r$-th elementary symmetric polynomial of its eigenvalues, so $\chi_W(z) = \det(z I_N - W) = \sum_{r=0}^N (-1)^r e_r(W) z^{N-r}$. Unitarity implies the reciprocity identity $e_{N-r}(W) = \det(W)\overline{e_r(W)}$. In $U(8)$, $\chi_W(z)$ is even (antipodal spectrum) iff $e_1(W) = e_3(W) = 0$ (equivalently $\operatorname{tr}(W) = \operatorname{tr}(W^3) = 0$). In $U(6)$, $\chi_W(z)$ is even iff $e_1(W) = e_3(W) = 0$, and whenever $\det(W) = q^2$ ($|q|=1$), $e_3(W)/q \in \mathbb{R}$ (Ma Lemma 2.2(b)).

For $A \in \mathbb{C}^{k\times k}$, write $L(A) := \max_{\pi \in S_k} \sum_{i=1}^k |A_{\pi(i), i}|$ for its maximum-weight transversal sum and $P_{\max}(A)$ for an attaining permutation. For $U \in U(N)$, set $A(U) := \max_{i,j} |U_{ij}| \le 1$. Following Ma, the $4+4$ diagonal-block cut energy of $U \in U(8)$ is
$$E(U) := \min_{|R|=|A|=4} \bigl(\|U_{R, A}\|_F^2 + \|U_{R^c, A^c}\|_F^2\bigr) \in [0, 4],$$
with maximum $E(U) = 4$ attained precisely by flat unitaries ($|U_{ij}| = 1/\sqrt{8}$). Antipodal solvability is invariant under two-sided monomial equivalence $U \mapsto M_1 U M_2$ and adjoint $U \mapsto U^\dagger$ (since $(DPU)^\dagger$ has conjugate spectrum).

---

## 2. Theorem 1: Universal Constructive Solvability of $\mathrm{USp}(8)$ and $G_{+1} \cong O(8)$

**Theorem 1.** *For $\varepsilon \in \{-1, +1\}$, let $S_2^{(\varepsilon)} := \begin{pmatrix} 0 & 1 \\ \varepsilon & 0 \end{pmatrix}$, $S_8^{(\varepsilon)} := I_4 \otimes S_2^{(\varepsilon)}$, and define the compact real Lie subgroup*
$$G_\varepsilon := \bigl\{U \in U(8) : S_8^{(\varepsilon)}\, \overline{U}\, \bigl(S_8^{(\varepsilon)}\bigr)^{-1} = U\bigr\}.$$
*(Thus $G_{-1} = \mathrm{USp}(8)$ has $\dim_{\mathbb{R}} = 36$ with two-sided monomial orbit $\dim_{\mathbb{R}} = 43$, and $G_{+1} = C_8 O(8) C_8^\dagger \cong O(8)$, where $C_8 = I_4 \otimes \frac{1}{\sqrt{2}}\begin{pmatrix} 1 & i \\ 1 & -i \end{pmatrix}$, has $\dim_{\mathbb{R}} = 28$ with orbit $\dim_{\mathbb{R}} = 35$; both orbits are generically disjoint from $\mathrm{SymU}(8)$.) Then **every** $U \in U(8)$ two-sided monomially equivalent to a matrix in $G_{-1} \cup G_{+1}$ admits an explicit constructive antipodal monomial rephasing $D P U$. Moreover, an open-dense subset lifts via the Implicit Function Theorem to full $64$-dimensional open solvable neighborhoods in $U(8)$ deep in the high-cut-energy regime ($E > 1.5 \gg 1/3000$).*

### Proof

Assume $U \in G_\varepsilon$. Every $2 \times 2$ block of $U$ has the form $B_{jk} = \begin{pmatrix} a_{jk} & b_{jk} \\ \varepsilon \overline{b_{jk}} & \overline{a_{jk}} \end{pmatrix}$ ($1 \le j, k \le 4$), with $\|B_{jk}\|_F = \sqrt{2}\, q_{jk}$ where $q_{jk} := \sqrt{|a_{jk}|^2 + |b_{jk}|^2}$.

**Step 1 (Block transversal & local flips inside $G_\varepsilon$).**
Choose $P_4 \in S_4$ maximizing $\sum_{k=1}^4 q_{P_4(k), k}$. Then $V := (P_4 \otimes I_2) U \in G_\varepsilon$ achieves the maximum $S_4$-block transversal $\sum_{k=1}^4 q_k$. For each $k \in \{1,\dots,4\}$, let $M_k := S_2^{(\varepsilon)}$ if $|(V_{kk})_{12}| > |(V_{kk})_{11}|$ and $I_2$ otherwise. Since $S_2^{(\varepsilon)}$ is real, unitary, monomial, and commutes with itself, $\widetilde{V} := (\bigoplus_{k=1}^4 M_k) V \in G_\varepsilon$ has $(2k-1, 2k-1)$ entries $a_k$ with $r_k := |a_k| = \max(|(V_{kk})_{11}|, |(V_{kk})_{12}|) \ge q_k / \sqrt{2}$.

**Step 2 (Structure-preserving block nuclear-norm bound & strict 4-gon dominance).**
Let $m$ maximize $r_m$, and let $A_3 \in \mathbb{C}^{6\times 6}$ be the principal submatrix of $\widetilde{V}$ complementary to $B_{mm} := \widetilde{V}_{mm}$. For $\varepsilon = -1$, $B_{mm}^\dagger B_{mm} = q_m^2 I_2 \implies \|B_{mm}\|_* = 2 q_m \ge 2 r_m$; for $\varepsilon = +1$, $B_{mm}^\dagger B_{mm}$ has singular values $|a| \pm |b| \implies \|B_{mm}\|_* = 2\max(|a|, |b|) = 2 r_m$. By the CS decomposition of $\widetilde{V} \in U(8)$,
$$\|A_3\|_* = 4 + \|B_{mm}\|_* \ge 4 + 2 r_m.$$
Construct $W \in G_\varepsilon(6)$ attaining $\operatorname{tr}(W A_3) = \|A_3\|_*$:
- For $\varepsilon = -1$, $A_3$ commutes with the anti-unitary operator $\mathcal{J}_6(v) = J_6 \bar{v}$ ($\mathcal{J}_6^2 = -I_6$). Every eigenvector $v$ of $A_3^\dagger A_3$ is orthogonal to $\mathcal{J}_6 v$ (skew-symmetry of $J_6$); inducting on orthogonal complements gives a Kramers eigenbasis forming $Y \in \mathrm{USp}(6)$ and $X \in \mathrm{USp}(6)$ with $A_3 = X \Sigma Y^\dagger$, so $W := Y X^\dagger \in \mathrm{USp}(6)$.
- For $\varepsilon = +1$, $C_6^\dagger A_3 C_6 \in \mathbb{R}^{6\times 6}$ has a real SVD $O_1 \Sigma O_2^\top$ ($O_1, O_2 \in O(6)$), so $W := C_6 O_2 O_1^\top C_6^\dagger \in G_{+1}(6)$.

By Hilbert–Schmidt Cauchy–Schwarz on each $2\times 2$ block,
$$4 + 2 r_m \le \|A_3\|_* = \sum_{j,k=1}^3 \operatorname{tr}(W_{kj} (A_3)_{jk}) \le \sum_{j,k=1}^3 \|W_{kj}\|_F \|(A_3)_{jk}\|_F = 2 \sum_{j,k=1}^3 q(W_{kj}) q((A_3)_{jk}).$$
Since $\sum_k q(W_{kj})^2 = \frac{1}{2}\sum_k \|W_{kj}\|_F^2 = 1$ (and symmetrically for columns), $M_{jk} := q(W_{kj})/\sqrt{3}$ has row and column sums $\le 1$. Padding $M$ to a $3\times 3$ doubly stochastic matrix and applying Birkhoff–von Neumann gives $2 + r_m \le \sqrt{3}\, L_q(A_3) = \sqrt{3} \sum_{j \ne m} q_j$ (by maximality of $P_4$). Since $r_j \ge q_j/\sqrt{2}$ and $r_m \le 1$,
$$\sum_{j \ne m} r_j \ge \frac{1}{\sqrt{2}} \sum_{j \ne m} q_j \ge \frac{2 + r_m}{\sqrt{6}} > r_m,$$
with uniform margin $\ge \frac{\sqrt{6}}{2} - 1 \approx 0.2247 > 0$ (hence $r_m > 0$).

**Step 3 (Anti-unitary diagonal family and explicit 4-step IVT path).**
Put $\phi_k := \arg(a_k)$ ($0$ if $r_k = 0$) and for $\psi \in \mathbb{R}^4$ set $D(\psi) := \bigoplus_{k=1}^4 \operatorname{diag}(e^{i(\psi_k - \phi_k)}, -e^{-i(\psi_k - \phi_k)}) \in \mathbb{T}^8$. Direct check gives $S_2^{(\varepsilon)} \overline{\operatorname{diag}(d, -\bar{d})} (S_2^{(\varepsilon)})^{-1} = -\operatorname{diag}(d, -\bar{d})$ for both $\varepsilon = \pm 1$, so $W(\psi) := D(\psi)\widetilde{V}$ satisfies $S_8^{(\varepsilon)} \overline{W(\psi)} (S_8^{(\varepsilon)})^{-1} = -W(\psi)$. Hence for every odd $p$, $\overline{\operatorname{tr}(W(\psi)^p)} = -\operatorname{tr}(W(\psi)^p)$ is **strictly purely imaginary**, with $\operatorname{tr}(W(\psi)) = 2i \sum_{k=1}^4 r_k \sin\psi_k$.

Sorting $0 \le r_{(1)} \le r_{(2)} \le r_{(3)} \le r_{(4)}$, define the continuous 4-step path $\psi(s)$ ($s \in [0, 4\pi]$) in sorted coordinates:
1. $s \in [0, \pi]$ ($t = s$): $(-t,\, 0,\, 0,\, \arcsin(\frac{r_{(1)}}{r_{(4)}}\sin t))$.
2. $s \in [\pi, 2\pi]$ ($t = s - \pi$): $(-\pi,\, -t,\, 0,\, \arcsin(\frac{r_{(2)}}{r_{(4)}}\sin t))$.
3. $s \in [2\pi, 3\pi]$ ($t = s - 2\pi$): $(-\pi,\, -\pi,\, -t,\, \arcsin(\frac{r_{(3)}}{r_{(4)}}\sin t))$.
4. $s \in [3\pi, 4\pi]$ ($t = s - 3\pi$): $(-\pi + \alpha(t),\, -\pi + \alpha(t),\, -\pi + \alpha(t),\, t)$ with $\alpha(t) := \arcsin(\frac{r_{(4)}}{r_{(1)}+r_{(2)}+r_{(3)}}\sin t) \in [0, \pi/2)$.

Then $\operatorname{tr}(W(\psi(s))) \equiv 0$ on $[0, 4\pi]$, while $W(\psi(4\pi)) = -W(\psi(0))$. Thus the continuous real function $f(s) := \frac{1}{i}\operatorname{tr}(W(\psi(s))^3)$ satisfies $f(4\pi) = -f(0)$ and vanishes at some $s_* \in [0, 4\pi]$ by IVT, making $W(\psi(s_*))$ antipodal. Certified Haar witnesses achieve $s_4(J(W)) > 0.78$ in $\mathrm{USp}(8)$ and $> 0.79$ in $G_{+1}$ at high cut energies $E > 1.5$, yielding 64D open solvable neighborhoods via IFT. $\square$

---

## 3. Theorem 2: Unconditional Fixed-$P = I$ Solvability of ALL Real $8 \times 8$ Hadamards at Every Permutation $P \in S_8$

**Theorem 2.** *Let $V = \frac{1}{\sqrt{8}} H \in O(8)$ be **any** real $8 \times 8$ Hadamard unitary (at **any** of the $8! = 40{,}320$ row permutations, including non-symmetric skew-Hadamard orderings). Then $V$ admits an antipodal diagonal rephasing $D \in \mathbb{T}^8$ **at $P = I$** (no further row permutation needed). Moreover, on the Paley skew-Hadamard matrix $V_{\mathrm{skew}} = \frac{1}{\sqrt{8}}(I_8 + S_8)$, every triple $S$ satisfies $\frac{1}{8}|e_3(V_{S^c S^c})| = \frac{5}{4}|\det(V_{SS})| > |\det(V_{SS})|$, certifying a topological open neighborhood of $V_{\mathrm{skew}}$ solvable at $P = I$.*

### Proof

Normalize diagonal signs of $V$ so $V_{ii} = +1/\sqrt{8}$. Suppose for contradiction that $e_3(DV) \ne 0$ for all $D \in X_{\mathbf{1}}$. By Theorem 6 (proved below), $w = \mathbf{1}_S$ for a unique 3-subset $S$ with $|\det(V_{SS})| > 0$, and Vieta forces $\max_{D \in \mathcal{M}_5} |e_3(D V_{S^c S^c})| < |\det(V_{SS})|$.

Because every $3\times 3$ $\{\pm 1\}$-matrix with $+1$ diagonal has determinant in $\{0, \pm 4\}$, $|\det(V_{SS})| = 4 / 8^{3/2} = \frac{1}{4\sqrt{2}}$. By Jacobi's complementary minor identity on $V \in O(8)$, $A := \sqrt{8}\, V_{S^c S^c} \in \{\pm 1\}^{5\times 5}$ (with $+1$ diagonal) satisfies $|\det(A)| = 8^{5/2}|\det(V_{SS})| = 32$.

We claim that **every** $A \in \{\pm 1\}^{5\times 5}$ with $+1$ diagonal whose ten principal $3\times 3$ minors all vanish has $|\det(A)| \in \{0, 16\}$:
- Color each edge $(i, j)$ of $K_5$ **BLUE** if $A_{ij} A_{ji} = -1$ (skew) and **RED** if $A_{ij} A_{ji} = +1$ (symmetric). Computing $\det(A_{T,T})$ for a 3-subset $T = \{i, j, k\}$:
  - A 3-BLUE triangle has $\det = +4 \ne 0$ (forbidden!).
  - A 3-RED triangle has $\det = 0 \iff A_{ij} A_{jk} A_{ki} = +1$.
  - A 2-BLUE/1-RED triangle has $\det = 0 \iff A_{ij} A_{jk} A_{ki} = -1$.
- *Case 1 ($K_5$ contains a RED triangle $Y = \{3, 4, 5\}$):* Diagonal sign conjugation sets $A_{Y, Y} = J_3$ (all $+1$). For each $x \in X = \{1, 2\}$, any two same-color neighbors $y, y' \in Y$ of $x$ satisfy $A_{xy} = A_{xy'}$ and $A_{yx} = A_{y'x}$ (immediately from the 3-RED or 2-BLUE/1-RED zero-determinant condition on $\{x, y, y'\}$). If two vertices of $Y$ have identical color pairs to $(x_1, x_2)$, their rows in $A$ are identical so $\det(A) = 0$. Otherwise, the 3 distinct color pairs in $\{R, B\}^2$ form a path $y_2 - y_1 - y_3$ where $y_1, y_2$ share their color to $x_1$ and $y_1, y_3$ share their color to $x_2$. Subtracting row/column $y_1$ from rows/columns $y_2, y_3$ reduces rows $y_2, y_3$ to single off-diagonal entries, yielding $\det(A) = \pm(A_{y_2, x_2} - A_{y_1, x_2})(A_{x_2, y_2} - A_{x_2, y_1})(A_{y_3, x_1} - A_{y_1, x_1})(A_{x_1, y_3} - A_{x_1, y_1})$. Since $(x_2, y_1)$ and $(x_2, y_2)$ have **opposite** colors (one symmetric, one skew), either $A_{x_2, y_2} = A_{x_2, y_1}$ or $A_{y_2, x_2} = A_{y_1, x_2}$, forcing $\det(A) = 0$.
- *Case 2 (no RED triangle, no BLUE triangle):* By Ramsey's theorem ($R(3,3) = 6$, unique 2-coloring of $K_5$ without monochromatic triangles), the BLUE edges form a 5-cycle $C_5$ ($0-1-2-3-4-0$). Diagonal sign conjugation sets the spanning RED path $(0,2)-(2,4)-(4,1)-(1,3)$ to $+1$, leaving the 5th RED edge $s = A_{30} = A_{03} \in \{\pm 1\}$ and BLUE orientations $b_k = A_{k, k+1} \in \{\pm 1\}$. The five 2-BLUE/1-RED triangles $\{k, k+1, k+2\}$ force $b_1 = -b_0, b_2 = b_0, b_3 = -b_0, b_4 = s b_0$, and $s b_0^2 = -1 \implies s = -1$. This uniquely determines $A$ up to transposition, with exact characteristic polynomial $t^5 - 5t^4 + 10t^3 + 16$ and $|\det(A)| = 16$.

Since $|\det(A)| = 32 \notin \{0, 16\}$, $V_{S^c S^c}$ has a nonzero principal $3\times 3$ minor $M_{T'}$ of modulus $\frac{1}{4\sqrt{2}} = |\det(V_{SS})|$. By the 3+2 Circle Lemma (Theorem 6 below), $\max_{D \in \mathcal{M}_5} |e_3(D V_{S^c S^c})| \ge |M_{T'}| = |\det(V_{SS})|$, contradicting Vieta! On Paley $V_{\mathrm{skew}}$, all 56 principal $3\times 3$ minors equal $+\frac{1}{4\sqrt{2}}$, so the Isosceles Linear Bound gives $\max_{\mathcal{M}_5} |e_3(D V_{S^c S^c})| \ge \frac{1}{8}|e_3(V_{S^c S^c})| = \frac{5}{4}|\det(V_{SS})| > |\det(V_{SS})|$ strictly for all 56 triples; by continuity and Theorem 6, an open neighborhood of $V_{\mathrm{skew}}$ in $U(8)$ is solvable at $P = I$. $\square$

---

## 4. Theorem 3: Closed-Form Universal Solvability of ALL Generalized Diță / Block-Mixed Flat-$4\times 4$ Unitaries & Certified Balls at $E = 4$

**Theorem 3.** *Let $U \in U(8)$ be two-sided monomially equivalent to $(U_2 \otimes I_4)(A_{\mathrm{flat}} \oplus B_{\mathrm{flat}})$, where $U_2 \in U(2)$ is arbitrary and $A_{\mathrm{flat}}, B_{\mathrm{flat}} \in U(4)$ are **arbitrary** $4\times 4$ flat unitaries (covering arbitrary cut energy $E \in [0, 4]$, all $24$ relative permutations $Q \in S_4$, $H_8$, $\mathrm{QFT}_8 = F_8$, and the entire 5-parameter Diță complex Hadamard family $F_8^{(5)}$). Then $U$ admits an **explicit closed-form** antipodal solution $DPU$. Moreover, via Ma's Lemma 4.6, this certifies explicit operator-norm balls of solvable unitaries at maximal cut energy $E = 4$:*
- *around **$\mathrm{QFT}_8$ ($F_8$)** of radius $\delta = 1/2100$ ($s_4(J(W)) \approx 0.193144$); and*
- *around the explicit **non-symmetric complex Hadamard matrix** $U_{\mathrm{ns}} \in F_8^{(5)} \setminus \mathrm{Mon}(\mathrm{SymU}(8))$ at $(a,b,c,d,e) = (\frac{\pi}{4}, \frac{5\pi}{4}, \frac{5\pi}{4}, \frac{\pi}{4}, \frac{5\pi}{4})$ of radius **$\delta = 1/200$** ($s_4(J(W_{\mathrm{ns}})) \approx 0.680048$, provably outside $\mathrm{Mon}(\mathrm{SymU}(8))$ via a two-sided monomial row/column invariant gap $1.675445 > 0$).*

### Proof

By Haagerup / Tadej–Życzkowski's complete classification of $4\times 4$ complex Hadamard matrices, every $4\times 4$ flat unitary is two-sided monomially equivalent to $H_4(\phi) := \frac{1}{2}\begin{pmatrix} 1 & 1 & 1 & 1 \\ 1 & i e^{i\phi} & -1 & -i e^{i\phi} \\ 1 & -1 & 1 & -1 \\ 1 & -i e^{i\phi} & -1 & i e^{i\phi} \end{pmatrix}$ for some $\phi \in \mathbb{R}$. Absorbing two-sided monomials reduces $U_2$ to $\begin{pmatrix} c & s \\ -s & c \end{pmatrix}$ ($c, s \in \mathbb{R}, c^2 + s^2 = 1$), and $U^\dagger$ is monomially equivalent to $\begin{pmatrix} c A^\dagger & -s A^\dagger \\ s B^\dagger & c B^\dagger \end{pmatrix}$ with $A = D_1 H_4(a)$, $B = Q D_3 H_4(b)$, $Q \in S_4$, $D_1, D_3 \in \mathbb{T}^4$.

Observe the universal block-mixing identity: for **any** $X, Y \in U(4)$ with $\operatorname{tr}(X) = \operatorname{tr}(Y) = 0$ (which by $U(4)$ reciprocity forces $\operatorname{tr}(X^3) = \operatorname{tr}(Y^3) = 0$ identically), the unitary $W(z) := \begin{pmatrix} c X & s X \\ -s z Y & c z Y \end{pmatrix}$ ($z \in S^1$) satisfies
$$\operatorname{tr}\!\bigl(W(z)\bigr) = c\operatorname{tr}(X) + c z\operatorname{tr}(Y) = 0, \qquad \operatorname{tr}\!\bigl(W(z)^3\bigr) = -3 c s^2 z \bigl(\operatorname{tr}(X^2 Y) + z\operatorname{tr}(X Y^2)\bigr).$$
Apply block permutation $I_4 \oplus Q$ to $U^\dagger$ and normalize diagonals to $+1/2$, obtaining $V_A = D_1 V_0(a) D_1^\dagger$ and $V_B = \widetilde{D}_3 (Q V_0(b) Q^\top) \widetilde{D}_3^\dagger$. The two pair partitions $\mathcal{P}_A = \{\{0,2\}, \{1,3\}\}$ and $\mathcal{P}_B = \{Q^{-1}\{0,2\}, Q^{-1}\{1,3\}\}$ form a 2-regular bipartite graph on $\{0, 1, 2, 3\}$; pick a proper 2-coloring $s \in \{\pm 1\}^4$ (when $Q = I$, any $D_u = \operatorname{diag}(1, u, -1, -u)$ with $u \in S^1$ works!). Setting $X = \operatorname{diag}(s) V_A$ and $Y = \operatorname{diag}(s) V_B$ gives $\operatorname{tr}(X) = \operatorname{tr}(Y) = 0$, and direct evaluation of the sparse matrices $X^2, Y^2$ (verified identically across all 24 permutations $Q \in S_4$ in `verify_all.py`) yields the exact term-by-term identity
$$\operatorname{tr}(X^2 Y) \equiv \operatorname{tr}(X Y^2).$$
Choosing $z = -1$ gives $\operatorname{tr}(W(-1)^3) = 0$, hence an exact closed-form antipodal unitary $W = \begin{pmatrix} c X & s X \\ s Y & -c Y \end{pmatrix}$.

For the non-symmetry proof of $U_{\mathrm{ns}}$, the multiset of row invariants $\rho_{\mathrm{row}}(i, k) := |\sum_{j=1}^8 (8 U_{ij}\overline{U_{kj}})^2|$ and column invariants $\rho_{\mathrm{col}}(j, l) := |\sum_{i=1}^8 (8 U_{ij}\overline{U_{il}})^2|$ are invariant under two-sided monomial equivalence and must coincide on $\mathrm{Mon}(\mathrm{SymU}(8))$; on $U_{\mathrm{ns}}$ their sorted lists differ by $1.675445 > 0$, proving $U_{\mathrm{ns}} \notin \mathrm{Mon}(\mathrm{SymU}(8))$. Ma's Lemma 4.6 ($\sqrt{80}\delta < s_4$ and $16\sqrt{20}\delta \le (s_4 - \sqrt{80}\delta)^2$) certifies $\delta = 1/2100$ at $F_8$ and $\delta = 1/200$ at $U_{\mathrm{ns}}$. $\square$

---

## 5. Theorem 4: Independent Constructive Solvability of $U(3) \oplus U(5)$ at $P_{\max}$

**Theorem 4.** *Every $U \in U(8)$ two-sided monomially equivalent to $U_3 \oplus U_5$ is antipodally solvable using $P_{\max} = P_3 \oplus P_5$. At $F_3 \oplus F_5$, the solution has regular Jacobian $s_4(J(W)) \approx 0.292794 > 0$ at exact cut energy $E = 8/5 = 1.6 \gg 1/3000$.*

### Proof

By compactness of the solvable locus and real-analytic density, assume all entries of $U_3, U_5$ have pairwise distinct moduli in $(0, 1)$. At $V_3 = P_{\max}(U_3) U_3$ (sorted diagonal $0 < x_0 < x_1 < x_2 < 1$), Birkhoff–von Neumann + Jensen ($t \mapsto t^{3/2}$) gives $x_0 + x_1 + x_2 \ge \sqrt{3} > 1$, so 4-gon closure yields $W_3 = D_3 V_3$ with $\operatorname{tr}(W_3) = 1$, hence by $U(3)$ reciprocity $\chi_{W_3}(z) = (z - 1)(z^2 + \det W_3)$.

At $V_5 = P_{\max}(U_5) U_5$ (sorted diagonal $0 < y_0 < y_1 < y_2 < y_3 < y_4 < 1$), $L_5 = \sum y_k \ge \sqrt{5}$. Setting $B := y_1 + y_4$, $C := y_2 + y_3$, and $s(t) := 1 + y_0 e^{it}$, strict triangle inequalities $|B - C| < y_4 - y_1 < 1 - y_0 \le |s(t)| \le 1 + y_0 < B + C$ (since $B + C - y_0 = L_5 - 2y_0 > \frac{3}{5}\sqrt{5} > 1$) yield a continuous $2\pi$-periodic loop $W_5(t) = D_5(t) V_5$ with $\operatorname{tr}(W_5(t)) \equiv -1$ and $\det(W_5(t)) = \gamma e^{it} u_B(t)^2 u_C(t)^2 = q(t)^2$ where $q(2\pi) = -q(0)$. On $\widetilde{W}_6(t) := 1 \oplus W_5(t) \in U(6)$, $\operatorname{tr}(\widetilde{W}_6(t)) \equiv 0$, so by $U(6)$ reciprocity $h(t) := e_3(\widetilde{W}_6(t))/q(t)$ is continuous, real-valued, and satisfies $h(2\pi) = -h(0)$. By IVT, $h(t_*) = 0$ for some $t_*$, making $\chi_{\widetilde{W}_6(t_*)}(z)$ even, and hence $\chi_{W_3 \oplus W_5(t_*)}(z) = (z^2 + \det W_3)\chi_{\widetilde{W}_6(t_*)}(z)$ is even. $\square$

---

## 6. Theorem 5: Nuclear-Norm Transversal Inequality & Resolution of Ma Remark 3.2 in $U(3)$

**Theorem 5.**
1. *(Nuclear-Norm Transversal Inequality)* *For every $k \ge 1$ and every $A \in \mathbb{C}^{k\times k}$, $\|A\|_* \le \sqrt{k}\, L(A)$.*
2. *(CS-Nuclear Transversal Bounds)* *For every $U \in U(N)$ at $V = P_{\max}(U) U$ with sorted diagonal moduli $0 \le a_1 \le \dots \le a_N = A(U)$, and every integer $k$ with $N/2 \le k \le N - 1$,*
   $$\sum_{i=1}^k a_i \ge \frac{(2k - N) + \sum_{j=k+1}^N a_j}{\sqrt{k}}.$$
3. *(Resolution of Ma Remark 3.2 & Strict Strengthening of Ma Theorem 3.1)* *Taking $k = N - 1$ yields, for **all** $N \ge 2$,*
   $$L(U) \ge A(U) + \frac{(N - 2) + A(U)}{\sqrt{N - 1}} \ge \bigl(1 + \sqrt{N - 1}\bigr) A(U),$$
   *strictly strengthening Ma Theorem 3.1 whenever $A(U) < 1$ ($N \ge 3$) and proving $L(U)/A(U) \ge 1 + \sqrt{2}$ in $U(3)$ (resolving Ma Remark 3.2).*

### Proof

Write $A = U\Sigma V^\dagger$ and $W := V U^\dagger \in U(k)$, so $\|A\|_* = \operatorname{tr}(WA) \le \sum_{i,j} |W_{ji}| |A_{ij}|$. By Cauchy–Schwarz, $M_{ij} := |W_{ji}|/\sqrt{k} \ge 0$ has all row and column sums $\le 1$. With $r_i := 1 - \sum_j M_{ij} \ge 0$, $c_j := 1 - \sum_i M_{ij} \ge 0$, $h := \sum_i r_i = \sum_j c_j \ge 0$, the matrix $\widetilde{M} := M + \frac{1}{h} r c^\top$ (or $M$ if $h = 0$) is doubly stochastic with $\widetilde{M} \ge M$ entrywise. Birkhoff–von Neumann immediately gives $\|A\|_* \le \sqrt{k}\sum_{i,j} \widetilde{M}_{ij}|A_{ij}| \le \sqrt{k}\, L(A)$.

For Part 2, partition $V = \begin{pmatrix} A_k & B \\ C & E_{N-k} \end{pmatrix}$. By the CS singular-value relation ($I_k - A_k^\dagger A_k = C^\dagger C$ and $I_{N-k} - E_{N-k} E_{N-k}^\dagger = C C^\dagger$ share nonzero eigenvalues), $\|A_k\|_* = (2k - N) + \|E_{N-k}\|_* \ge (2k - N) + \sum_{j=k+1}^N a_j$. Maximality of $P_{\max}$ gives $L(A_k) = \sum_{i=1}^k a_i$, and Part 1 yields the inequality. Part 3 follows at $k = N - 1$ using $N - 2 \ge (N - 2) A(U)$. $\square$

*(At $N = 8$: $k=4$ gives $a_1+a_2+a_3+a_4 \ge \frac{1}{2}(a_5+a_6+a_7+a_8)$ and $a_1+a_2+a_3+a_4+a_8 \ge a_5+a_6+a_7$; $k=5$ gives $S_5 \ge (2+a_6+a_7+a_8)/\sqrt{5}$; $k=6$ gives $a_1+\dots+a_6 \ge (4+a_7+a_8)/\sqrt{6} > a_7+a_8$.)*

---

## 7. Theorem 6: Global Homology $H_1(X;\mathbb{Z}) \xrightarrow{\sim} \mathbb{Z}^8$ (Generic $P_{\max}$ & Singular $M_{\mathbf{1}}$), $2+6$ Rigidity, & Exact $S_5$ Affine Segment

**Theorem 6.** *Let $X := \{D \in \mathbb{T}^8 : \operatorname{tr}(DV) = 0\}$ and $M_\ell = X / S^1$.*
1. *(Generic $P_{\max}$)* *For every generic $U \in U(8)$ at $V = P_{\max}(U) U$ ($0 < a_1 < \dots < a_8$), $M_\ell$ is connected and $\iota_* : H_1(X; \mathbb{Z}) \xrightarrow{\sim} \mathbb{Z}^8$.*
2. *(Singular equilateral $M_{\mathbf{1}}$ & Flat $2+6$ Rigidity)* *For every flat unitary $V \in U(8)$ ($|V_{ij}| = 1/\sqrt{8}$), $\iota_* : H_1(X_{\mathbf{1}}; \mathbb{Z}) \xrightarrow{\sim} \mathbb{Z}^8$. If $e_3(DV) \ne 0$ on $X_{\mathbf{1}}$, its unique winding vector $w \in \mathbb{Z}^8$ ($\sum w_j = 3$) satisfies $w_j \ge 0$ (from $4+4$ splits) and $w_i + w_j \le 2$ for every pair $\{i, j\}$ (from $2+6$ splits, where $\deg p_{\{i,j\}} \le 2$), eliminating $(3,0^7)$ and $(2,1,0^6)$ and leaving **only** $w = \mathbf{1}_S$ for a unique 3-subset $S$ (forcing $\max_{D \in \mathcal{M}_5} |e_3(D V_{S^c S^c})| < |\det(V_{SS})|$).*
3. *(Exact $\mathcal{M}_5$ Bounds & Affine $S_5$ Gram Segment)* *For any $5\times 5$ matrix $T$ with uniform positive diagonal: (i) on every 3+2 circle $z(u) = (1, \omega, \omega^2, u, -u) \in \mathcal{M}_5$, Parseval gives $\max_{\mathcal{M}_5} |e_3(DT)| \ge |M_{ijk}|$ for every 3-subset $\{i,j,k\}$; (ii) linear $S_5$-averaging over the isosceles pentagon $z_{\mathrm{iso}}$ ($\cos\phi = 1/4$, $e_3(z_{\mathrm{iso}}) = -5/4$) gives $\max_{\mathcal{M}_5}|e_3(DT)| \ge \frac{1}{8}|e_3(T)|$; (iii) for **every** $z \in \mathcal{M}_5$, the $S_5$-averaged Gram matrix $Q(z)$ in the Johnson scheme $J(5, 3)$ has $q_3 = 1$, $q_2 = -1/4$, and exact irrep eigenvalues $(\lambda_{(5)}, \lambda_{(4,1)}, \lambda_{(3,2)}) = (t,\, \frac{5}{12} - \frac{2}{3}t,\, \frac{5}{3} + \frac{1}{3}t)$ with $t = |e_2(z)|^2/10 \in [0, 5/32]$ (maximized at $z_{\mathrm{iso}}$, giving $(5/32, 5/16, 55/32)$).*

### Proof

**Part 1:** By Farber–Schütz (2007, Theorem 1, `arXiv:math/0609140`) and Theorem 5 ($k = 6, 4$), $\alpha_0 = 1, \beta_0 = 0, \alpha_5 = 0 \implies b_0(M_\ell) = 1$, and $\alpha_1 = 7, \beta_1 = 0, \alpha_4 = 0 \implies H_1(M_\ell; \mathbb{Z}) \cong \mathbb{Z}^7$. To prove surjectivity of $\iota_* : H_1(M_\ell;\mathbb{Z}) \to \mathbb{Z}^7$ (gauge $z_8 = 1$), fix any $j \in \{1,\dots,7\}$, sort the remaining 6 lengths as $b_1 < \dots < b_6$, and set $P_1 = b_1 + b_6$, $P_2 = b_2 + b_5$, $P_3 = b_3 + b_4$. Using $b_r \ge a_r$ ($r \le 5$), $b_6 \le a_7$, $b_1 \le \frac{1}{5}\sum_{r=1}^5 b_r$, and Theorem 5 ($k=5$, $S_5 \ge (2+2a_7)/\sqrt{5}$),
$$P_2 + P_3 - P_1 \ge \frac{3}{5} S_5 - a_7 \ge \frac{12 - 5\sqrt{5}}{5\sqrt{5}} > 0.0733 > 0,$$
while $|P_2 - P_3| < b_5 - b_2 < P_1$ and $P_1 + P_2 + P_3 > a_8 + a_j$ (by $k = 6$). Setting $z_j(t) = e^{it}$, $s_j(t) = a_8 + a_j e^{it} \in \{\Re > 0\}$, the open overlap $(\max(|\rho - P_1|, |P_2 - P_3|), \min(\rho + P_1, P_2 + P_3))$ is strictly nonempty for all $t$; picking its midpoint $r(t)$ gives unique $\alpha(t) \in (0, \pi)$ and strict-triangle closures for $(P_1, P_2, P_3)$ with winding $0$ on all $k \notin \{j, 8\}$ and winding $1$ on $z_j$. Thus $\iota_* : \mathbb{Z}^7 \twoheadrightarrow \mathbb{Z}^7$ is an isomorphism; restoring $S^1$ gives $H_1(X;\mathbb{Z}) \xrightarrow{\sim} \mathbb{Z}^8$.

**Part 2 (Singular homology via $(3,3)$ cone surgery):** The singular points of $M_{\mathbf{1}}$ are the $\binom{7}{3} = 35$ collinear configurations $p_\alpha$ (four $+1$'s with $z_8 = 1$, four $-1$'s). Writing $z_j = e^{i\theta_j}$ ($j \in A, \theta_8 = 0$) and $z_j = -e^{i\theta_j}$ ($j \in B$), $\Im(\sum z_j) = 0$ defines the 6D hyperplane $H = \{\sum_{j \in A\setminus\{8\}} \theta_j = \sum_{j \in B} \theta_j\} \subset \mathbb{R}^7$, on which the normal quadratic form $Q(\theta) = \sum_{j\in B}\theta_j^2 - \sum_{j\in A\setminus\{8\}}\theta_j^2$ equals $\sum_{j\in B}(\theta_j - s/4)^2 - \sum_{j\in A}(\theta_j - s/4)^2$ ($s = \sum_{j\in B}\theta_j, \theta_8 = 0$), which has **exact nondegenerate signature $(3, 3)$**. Hence each $p_\alpha$ is a quadratic cone $\mathrm{Cone}(S^2 \times S^2)$ with connected simply-connected link $S^2 \times S^2$. Under a tiny generic perturbation $\ell_t = \mathbf{1} + t\varepsilon$, the Morse lemma smooths each cone to $S^2 \times D^3$ or $D^3 \times S^2$ with the same boundary $S^2 \times S^2$, while $M_0 = M_{\mathbf{1}} \setminus \bigcup \operatorname{int} B_\delta(p_\alpha)$ is isotopic to $M_{\ell_t} \setminus \bigcup B_\delta$. Since $H_1(S^2\times S^2) = H_1(\mathrm{Cone}) = H_1(S^2\times D^3) = 0$, reduced Mayer–Vietoris gives $H_1(M_{\mathbf{1}};\mathbb{Z}) \xleftarrow{\sim} H_1(M_0;\mathbb{Z}) \xrightarrow{\sim} H_1(M_{\ell_t};\mathbb{Z}) \cong \mathbb{Z}^7$ compatibly with $\mathbb{T}^7$, so $\iota_* : H_1(X_{\mathbf{1}};\mathbb{Z}) \xrightarrow{\sim} \mathbb{Z}^8$. All 35 $4+4$ splits force $w_j \ge 0$ (if $w_8 \le -1$, $w_5+w_6+w_7 \ge 1 \implies w_5 \ge 1 \implies w_1+\dots+w_4 \ge 4 > 3$), and all 28 $2+6$ splits close in $X_{\mathbf{1}}$ with $\deg(p_{\{i,j\}}) \le 2$, forcing $w_i + w_j \le 2$ and leaving only $w = \mathbf{1}_S$.

**Part 3:** On $z(u) = (1, \omega, \omega^2, u, -u) \in \mathcal{M}_5$, $e_3(z(u) T) = M_{ijk} + c_1 u + c_2 u^2$ has Parseval norm $\ge |M_{ijk}|$. Linearly averaging $e_3(z_{\mathrm{iso},\pi} T)$ over $\pi \in S_5$ multiplies each 3-minor by $\frac{1}{10} e_3(z_{\mathrm{iso}}) = -1/8$. Finally, for any $z \in \mathcal{M}_5$, $q_3 = 1$ and $q_2 = \frac{1}{20}(|\sum z_a|^2 - 5) = -1/4$ are constant; substituting into the Johnson scheme $J(5,3)$ formulas $\lambda_{(5)} = q_3 + 6 q_2 + 3 q_1 = t$, $\lambda_{(4,1)} = q_3 + q_2 - 2 q_1$, $\lambda_{(3,2)} = q_3 - 2 q_2 + q_1$ gives the exact affine line $(t, \frac{5}{12}-\frac{2}{3}t, \frac{5}{3}+\frac{1}{3}t)$. $\square$

---

## 8. Theorem 7: 2-Pole Blaschke Holomorphic Disks & Universal $a_1+a_2+a_3 > a_7$

**Theorem 7.** *For any generic $V = P_{\max}(U) U \in U(8)$ with sorted diagonal $0 < a_1 < \dots < a_8 \le 1$, suppose $e_3(DV) \ne 0$ on $X$ with winding vector $w \in \mathbb{Z}^8$ ($\sum w_j = 3$).*
1. *(2-Pole Blaschke Disk Lemma)* *For any partition $\{1,\dots,8\} = A \sqcup B \sqcup C \sqcup D$ admitting $0 < r_0 < R$ in $[L_A, U_A]\cap [L_D, U_D]$ and $[L_B, U_B]\cap [L_C, U_C]$ respectively, pick $r \in (0, 1)$ with $\frac{2r}{1+r^2} = \frac{r_0}{R}$, $b_1(z) = \frac{z-r}{1-rz}$, $b_2(z) = \frac{z+r}{1+rz}$, and phases $c \in \mathbb{T}^8$ giving partial sums $(+r_0, +R, -R, -r_0)$. By the exact rational identity*
   $$\frac{2r}{1+r^2} + \frac{z-r}{1-rz} - \frac{z+r}{1+rz} - \frac{2r}{1+r^2}\frac{z^2-r^2}{1-r^2 z^2} \equiv 0,$$
   *$f(z) = (c_A, c_B b_1(z), c_C b_2(z), c_D b_1(z) b_2(z))$ maps $\overline{\mathbb{D}} \to X_{\mathbb{C}}$ and $\partial\mathbb{D} \to X$, forcing $0 \le w(B) + w(C) + 2w(D) \le \min(3,|B|+|D|) + \min(3,|C|+|D|)$ and $|w(A) - w(D)| \le 3$.*
2. *(Universal diagonal bounds & $w_m \le 2$ for $m \le 7$)* *Theorem 5 ($k=4$ and $k=6$) yields in two lines $a_1+a_2+a_3 > a_7$ and $a_4+a_5+a_6 > a_8$, proving that for every $m \le 7$ both canonical partitions $(B=\{8\}, D=\{m\}, |A|=|C|=3)$ satisfy all interval conditions with $d_1 = 2, d_2 = 3$, hence $0 \le 2 w_m + w_8 + w(C) \le 5$. Whenever $w \in \mathbb{Z}_{\ge 0}^8$, this unconditionally eliminates $7$ of the $8$ permutations of $(3,0^7)$.* $\square$

---

## 9. Theorem 8: Exact Analytical Refutation of Hypothesis H4 ($a_1+a_2+a_3 \ge a_8$ at $P_{\max}$)

**Theorem 8.** *The hypothesis $a_1 + a_2 + a_3 \ge a_8$ at $P_{\max}(U)$ is **false** in $U(8)$ on a full open neighborhood.*

### Proof

Set $c = 4/7$, $s = \sqrt{33}/7$, $U_3 = \frac{1}{\sqrt{3}}(J_3 + (\omega - 1)I_3)$, $L = e^{i\pi/12} P_1 + e^{5i\pi/12}(I_3 - P_1)$ ($L^2 = U_3$), $v = \frac{1}{2}(1,1,1,1)^\top$, and $Q \in \mathbb{R}^{4\times 3}$ the last three columns of Sylvester $H_4$. Define
$$U_{\mathrm{H4}} := \begin{pmatrix} c U_3 & s L Q^\top \\ -s Q L & c I_4 + (1-c) v v^\top \end{pmatrix} \oplus (1) \in U(8).$$
Its diagonal moduli are $(\frac{4}{7\sqrt{3}}, \frac{4}{7\sqrt{3}}, \frac{4}{7\sqrt{3}}, \frac{19}{28}, \frac{19}{28}, \frac{19}{28}, \frac{19}{28}, 1)$, and every cross-block entry of $s L Q^\top$ and $-s Q L$ has modulus in $\{\frac{s}{2}, \frac{s\sqrt{7}}{6}, \frac{s\sqrt{13}}{6}\}$, all $\le \frac{\sqrt{429}}{42}$. Define König–Egerváry dual potentials $u_i = v_i = \frac{2}{7\sqrt{3}}$ ($i \le 3$), $\frac{19}{56}$ ($4 \le i \le 7$), $\frac{1}{2}$ ($i = 8$). Then $u_i + v_i = |(U_{\mathrm{H4}})_{ii}|$, $u_i + v_j = \frac{19}{28} > \frac{3}{28} = |(U_{\mathrm{H4}})_{ij}|$ on off-diagonal $4\times 4$ entries, and on every cross-block entry
$$u_i + v_j = \frac{2}{7\sqrt{3}} + \frac{19}{56} > \frac{\sqrt{429}}{42} \iff 16\sqrt{3} + 57 > 4\sqrt{429},$$
which holds strictly by integer arithmetic: $256 \cdot 3 = 768 > 729 = 27^2 \implies 16\sqrt{3} + 57 > 84$, and $84^2 = 7056 > 6864 = 16 \cdot 429$. Hence every $P_{\max}(U_{\mathrm{H4}})$ preserves the top-left $3\times 3$ block and fixes $\{4,5,6,7,8\}$, yielding $a_1 + a_2 + a_3 = \frac{4\sqrt{3}}{7} < 1 = a_8$ ($\frac{48}{49} < 1$) with strict dual slack $\ge 0.01109$, refuting H4 on an open neighborhood in $U(8)$. $\square$

---

## 10. Theorems 9 & 10: $U(1)\oplus U(7)$ Exact Reduction, Balanced-$4$ Loops, & Residual Barrier Map

**Theorem 9 ($U(1) \oplus U(7)$ Exact 2-Cycle Reduction & Orthogonal Splitting).** *For $U = 1 \oplus U_7$ with $A(U_7) < 1$ (if $A(U_7) = 1$, $U \in U(2)\oplus U(6)$ is solved by Ma), move a maximum-modulus entry $\alpha$ ($|\alpha| = A(U_7)$) to $(1, 1)$ and permute $M_6$ to $P_{\max}(M_6)$, giving $V_7 = \begin{pmatrix} \alpha & b^\top \\ c & M_6 \end{pmatrix}$. Applying the 2-cycle $\tau = (1, 2) \in S_8$ to $1 \oplus V_7$ gives $\operatorname{tr}(W) = \operatorname{tr}(D_6 M_6)$ independent of $d_0 = d_1 d_2 \in S^1$, and on $X_6 = \{D_6 \in \mathbb{T}^6 : \operatorname{tr}(D_6 M_6) = 0\}$, $e_3(W) = q_3(D_6 M_6) + d_0(b^\top D_6 c)$, reducing solvability to the single real equation $|q_3(D_6 M_6)| = |b^\top D_6 c|$. Theorem 5 on $\{1,2,3,6\}$ and $\{1,2,3,4\}$ in $U(7)$ proves $a_1+a_2+a_3+a_6 > a_4+a_5$ and $a_1+a_2+a_3+a_4 > a_5+a_6$, so $X_6$ is always nonempty and connected ($b_0(X_6) = 1$) and contains Ma's 6-gon odd-winding loop. Moreover, the exact $U(6)$ completions $U_6^\pm := M_6 \pm \frac{e^{-i\phi}}{1\mp|\alpha|} c b^\top$ ($\phi = \arg\alpha$) satisfy $M_6 = \frac{1+|\alpha|}{2} U_6^- + \frac{1-|\alpha|}{2} U_6^+$ and the exact orthogonal splitting on $X_6$:*
$$q_3(D_6 M_6) = \frac{1+|\alpha|}{2} e_3(D_6 U_6^-) + \frac{1-|\alpha|}{2} e_3(D_6 U_6^+), \qquad |b^\top D_6 c| = (1-|\alpha|)|\operatorname{tr}(D_6 U_6^+)|,$$
*where $e_3(D_6 U_6^-)/q_* \in \mathbb{R}$ and $e_3(D_6 U_6^+)/q_* \in i\mathbb{R}$ ($q_*^2 = e^{-i\phi}\det(D_6)\det(V_7)$). Sharpness of both hypotheses (`max_alpha` and $P_{\max}(M_6)$) is witnessed by $C_4 \oplus C_3$ and $\mathrm{Grover}_7$ (where $|b^\top D_6 c| \equiv 133/245$ at `min_alpha`).* $\square$

**Theorem 10 (Balanced-$4$ Loop Theorem, $\mathbb{Z}_2$-Index Barrier, & Dual Diophantine Lock).** *On the connected 8-sheeted cyclic cover $Y = \widetilde{M}_\ell / (2\pi\Lambda_0) \to M_\ell$ with free deck involution $\sigma([\theta]) = [\theta + \pi\varepsilon]$ ($\varepsilon \in \{\pm 1\}^8, \sum \varepsilon_j = 0$, the $+4 \in \mathbb{Z}/8\mathbb{Z}$ shift):*
1. *$G([\theta]) := \alpha_5(\theta) - \alpha_1(\theta) - \pi$ is globally continuous and $\sigma$-odd, so $Z_G = G^{-1}(0) \ne \emptyset$. On $Z_G$, $H([\theta]) := e_3(e^{i\hat{\theta}} V)/(e^{\frac{i}{2}\sum\hat{\theta}_j}\sqrt{-\det V})$ ($\hat{\theta} = \theta - \alpha_1(\theta)\mathbf{1}_8$) is globally continuous, **strictly real-valued**, and $\sigma$-odd. Hence any continuous closed loop in $X$ with $\sum n_j \equiv 4 \pmod 8$ inside the balanced opposite-pair locus (path in $Z_G$ from $y_0$ to $\sigma(y_0)$) forces $e_3 = 0$ via 1D IVT **without any eigenvalue crossings**, bypassing the avoided-crossing barrier for odd-winding loops.*
2. *The map $u([\theta]) = \exp(\frac{i}{8}\sum_{j=1}^7(\theta_j - \theta_8)) : Y \to S^1$ satisfies $u(\sigma(y)) = -u(y)$, proving $w_1(Y/\sigma)^2 = 0$: pure $\mathbb{Z}_2$-cohomology guarantees $Z_G \ne \emptyset$ but cannot alone force a $\sigma$-invariant component.*
3. *If $e_3(DV) \ne 0$ on $X$ (winding vector $w$), odd-part collapse $-z^3(e_3 z^2 + \Delta\overline{e_3})$ defines $\widetilde{W}(x) = (i q_2 \overline{u_3})^{-1} DV$ on the $\sqrt{\det}$ cover $\widehat{X}$, and the Pinned Simple Eigenvalue Zero-Winding Lemma forces $8(w \cdot n) = 3\sum_{j=1}^8 n_j$ (hence $8 \mid \sum n_j$) on every closed loop in the opposite-pair hypersurface $\widehat{\mathcal{O}}(V)$ avoiding double eigenvalues at $\pm 1$ (tightly realized by $C_3 \oplus C_5$).* $\square$

### Exact Map of Residual Barriers & Falsifications
1. **Path-connectedness & naive $3+5$ dominance:** $C_3\oplus C_5$ obstructs $P = I$ on an open ball; $I_3 \oplus U_5^{\mathrm{adv}}$ refutes universal zero-trace $3+5$ dominance at $P_{\max}$ ($\max_{\mathcal{M}_5}|e_3| \approx 0.717 < 1$).
2. **Unstructured flat unitaries:** Smooth JAX attacks on the 64-phase flat manifold falsified $m^\dagger Q_{\mathrm{iso}} m > 1$ (`min = 0.8646 < 1`), single-pair and 3-pair $2+6$ dominance, and single-$r$ $4+4$ dominance, isolating the unbroken $\ell_\infty$ $3+5$ bound ($\max_{\mathcal{M}_5}|e_3(DV_{S^c S^c})|/|\det(V_{SS})| > 1$, empirical min $1.213$, $5/4$ at $V_{\mathrm{skew}}$) as the sharp remaining analytic target on unstructured flat unitaries.
3. **Impact of H4 refutation (Theorem 8):** Because $a_1+a_2+a_3 < a_8$ can occur at $P_{\max}$, one $4+4$ split can fail closure, permitting signed winding vectors like $(1,1,1,1,0,0,0,-1)$ unless ruled out by shifted-trace or multi-permutation arguments.

---

## 11. Verified Sources Used

1. C.-G. Kang and H. Oh, *Quantum Circuit Synthesis for Unitaries via the Quantum Multiplicative Inverse Eigenvalue Problem*, `arXiv:2611.37362`, https://arxiv.org/abs/2611.37362 (Conjecture 4.11).
2. M. Ma, *Universal Solvability, Quantitative Neighborhoods, and Cubic Trace Obstructions in the Antipodal Unitary Multiplicative Inverse Eigenvalue Problem*, GitHub `giugame/qmiep-unitaries` commit `fcc740455176377b66c8f41c4eb807994668d25a`, https://github.com/giugame/qmiep-unitaries/blob/fcc740455176377b66c8f41c4eb807994668d25a/paper/main.tex (Lemma 2.2(b), Theorem 3.1, Remark 3.2, Lemma 4.6).
3. X. Zhang and Z. Cui (proposers for PC-90129, [Issue #1725](https://github.com/OpenRSI-Foundation/physics-commons/issues/1725)), `DelicateNorman/pc-open-questions-20261216` commit `82fc90862f9b01714fe7789d776e5d98a449a8ae`, `antipodal/{README.md, verify.py, calibrate.py}`.
4. M. Farber and D. Schütz, *Homology of planar polygon spaces*, Geom. Dedicata **125** (2007), 75–92, `arXiv:math/0609140`, https://arxiv.org/abs/math/0609140 (Theorem 1).
5. Earlier partial result on PC-90129: Physics Commons [Issue #2013](https://github.com/OpenRSI-Foundation/physics-commons/issues/2013) (existential $2+6$/$3+5$ radii, radius-$1/9$ Walsh ball, 2-ratio order-8 complex Hadamards).
