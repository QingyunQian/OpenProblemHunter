# Optimal Random-Unitary Realizations of Symmetric Werner–Holevo Channels in Every Odd Dimension

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons `PC-090296` (Issue `#2869`)

---

## Main Theorem

Let $d \ge 2$ be an integer, and let $\Phi_d : M_d(\mathbb{C}) \to M_d(\mathbb{C})$ denote the symmetric Werner–Holevo channel
$$
\Phi_d(X) = \frac{\operatorname{Tr}(X)\, I_d + X^T}{d + 1}.
$$
Its Choi matrix is $J(\Phi_d) = \frac{2}{d+1} \Pi_{\mathrm{sym}}$, where $\Pi_{\mathrm{sym}}$ is the orthogonal projection onto the symmetric subspace $\operatorname{vec}(\mathcal{S}_d) \subset \mathbb{C}^d \otimes \mathbb{C}^d$ of dimension
$$
r_d = \binom{d+1}{2} = \frac{d(d+1)}{2},
\qquad
\mathcal{S}_d = \{U \in M_d(\mathbb{C}) : U^T = U\}.
$$
Girard, Leung, Levick, Li, Paulsen, Poon, and Watrous (2022, Theorem 19) proved that the mixed-unitary rank of $\Phi_d$ equals its Choi rank $r_d$ if and only if $\mathcal{S}_d$ admits an **orthogonal symmetric unitary basis** $\mathrm{OSUB}(d)$—that is, $r_d$ matrices $U_1, \dots, U_{r_d} \in M_d(\mathbb{C})$ satisfying
$$
U_j^T = U_j,
\qquad
U_j^\dagger U_j = I_d,
\qquad
\operatorname{Tr}(U_j^\dagger U_k) = d\,\delta_{jk}
\qquad (1 \le j, k \le r_d),
$$
in which case $\Phi_d(X) = \frac{1}{r_d} \sum_{j=1}^{r_d} U_j X U_j^\dagger$ is achieved with uniform weights $p_j = 1/r_d$. Girard et al. established $\mathrm{OSUB}(d)$ for every even $d \ge 2$ and for $d = 3$, and conjectured that it holds for every odd integer $d \ge 3$.

**Theorem 1 (Universal Resolution of `PC-090296`).** *For every odd integer $d \ge 3$ (and hence for every integer $d \ge 2$), the space $\mathcal{S}_d$ of complex symmetric $d \times d$ matrices admits an orthogonal unitary basis $\mathrm{OSUB}(d)$. Equivalently, the symmetric Werner–Holevo channel $\Phi_d$ has minimal mixed-unitary rank equal to its Choi rank $r_d = d(d+1)/2$, achieved with uniform probabilities.*

### Architecture of the Proof (Zero Gaps, Zero Conjectures, Zero Non-Effective Thresholds)

Unlike asymptotic approaches relying on non-effective hypergraph design existence theorems or the Hadamard conjecture, our proof is **completely effective and constructive across all odd $d \ge 3$**, combining three self-contained ingredients:

1. **Three Exact Operator Gluing Lemmas (Section 2):** Elementary closed-form constructions (Lemmas A, B, and C) convert graph decompositions of $K_d$ into $C_4$-factors, paired $C_6$'s, and $K_3 \sqcup 2 K_{4,4}$ bridges directly into mutually orthogonal symmetric unitary subspaces spanning $\mathcal{S}_d$.
2. **Elementary $C_4$-Frame Theorems + 7 Explicit Combinatorial Base Blocks + Analytic Strong Induction (Sections 3–4):** Using only König's bipartite edge-coloring theorem (1916), an explicit 4-line 1-factorization of $C_m[2]$ (odd $m \ge 3$), Bose–Shrikhande–Parker's $\mathrm{TD}(4, n)$ for $n \ge 3, n \ne 6$ (1960), finite-field affine planes $\mathrm{TD}(5, q)$ ($q \ge 4$ a prime power), Wilson's Fundamental Construction (1972), and 7 explicitly verified combinatorial base blocks (`K_17`, `K_25`, `K_41`, `K_21`, `HF3(12)`, `HF3(20)`, `HF3(24)`), strong induction covers **every odd $d \ge 3$** except a finite explicit set of 61 odd dimensions (all $\le 391$).
3. **Exact Algebraic & Certified Resolution of All 61 Remaining Dimensions (Sections 5–6):**
   - **2 exact algebraic reductions:** $d = 3$ (Girard et al., 2022, Theorem 23) and $d = 117 = 9 \cdot 13$ (Di, `#4157`, Lemmas 1–2 over $\mathbb{F}_{13}$, reducing $117$ to $13$).
   - **24 exact integer Hadamard pairs ($d \equiv 7 \pmod 8$, all $\le 391$):** Zhang & Cui (`#3010`, Theorem A), with all 24 pairs $(H_m, S_{2m})$ constructed explicitly from Paley Type I/II, Sylvester/skew doubling, Kronecker products, and an explicit verified Williamson matrix $W_{92}$ ($H_{184} = H_2 \otimes W_{92}$ for $d = 367$).
   - **35 exact integer-interval Banach contraction certificates (24 odd prime powers $\le 211$ and 11 composites $\le 259$):** Using Ma's $\mathbb{F}_q$ chirped-circulant reduction generalized to all odd prime powers $q = p^r$ (including $9, 27, 125$) and a new **Burnside square-system reduction** for any odd-order subgroup $K \le \mathbb{Z}_d^\times$, together with a universal analytic global Hessian bound $H = 16$ in quadrant-optimal Cayley coordinates, certified in pure Python 3 stdlib $10^{36}$-scaled exact integer interval arithmetic with contraction margins $\ge 4.4 \times 10^{10}\times$.

| Residue class mod 8 | Infinite frame induction covers | Exact finite exceptions | How every exception is resolved |
|---|---|---|---|
| $d \equiv 1 \pmod 8$ | All $d \ge 17$ except $\{33, 57\}$ (strong induction $M \ge 32$) | 3 values: $\{9, 33, 57\}$ | 1 prime power ($\mathbb{F}_9$) + 2 composites (`33, 57`) |
| $d \equiv 5 \pmod 8$ | All $d \ge 181$ plus 8 smaller values (strong induction $M \ge 88$) | 14 values (all $\le 173$) | `117 = 9·13` (Di Lemma 2) + 11 prime powers ($\mathbb{F}_q$) + 2 composites (`45, 77`) |
| $d \equiv 3 \pmod 8$ | All $d \ge 267$ plus 9 smaller values including `187` via $20^8 24^1$ (strong induction $K \ge 171$) | 20 values (all $\le 259$) | `3` (Girard Thm 23) + 12 prime powers ($\mathbb{F}_q$) + 7 composites (`35, 51, 91, 115, 155, 235, 259`) |
| $d \equiv 7 \pmod 8$ | All $d \ge 399$ plus 26 smaller values (strong induction $K \ge 171$) | 24 values (all $\le 391$) | All 24 via exact integer Hadamard pairs $(H_m, S_{2m})$ (Zhang–Cui `#3010` Thm A) |

*(Total across all four residue classes: $3 + 14 + 20 + 24 = 61 = 2$ exact algebraic cases $\{3, 117\} + 24$ exact integer Hadamard pairs $+ 24$ odd prime powers $+ 11$ odd composites.)*

---

## 1. Preliminaries and Orthogonal Subspace Decomposition

Equip $M_d(\mathbb{C})$ with the Hilbert–Schmidt inner product $\langle A, B \rangle = \operatorname{Tr}(A^\dagger B)$. For a simple graph $G = (V, E)$ on vertex set $V = \{0, \dots, d-1\}$, define the zero-diagonal symmetric edge subspace
$$
\mathcal{S}(G) = \operatorname{span}_{\mathbb{C}}\{ E_{uv} + E_{vu} : \{u, v\} \in E \} \subset \mathcal{S}_d,
$$
and for $A \subseteq V$ define the diagonal subspace $\mathcal{D}_A = \operatorname{span}_{\mathbb{C}}\{ E_{vv} : v \in A \}$ (writing $\mathcal{D}_d = \mathcal{D}_V$). Whenever $E(K_d) = E_1 \sqcup \dots \sqcup E_s$ and $V = A_1 \sqcup \dots \sqcup A_s$, the symmetric space decomposes as an orthogonal direct sum
$$
\mathcal{S}_d = \bigoplus_{p=1}^{s} \bigl(\mathcal{D}_{A_p} \oplus \mathcal{S}(G_p)\bigr)
$$
(more generally, $\mathcal{D}_d$ may also be decomposed orthogonally into non-coordinate diagonal subspaces such as $\mathcal{D}_6^- \oplus \mathcal{D}_6^+$ in Lemma B). If each orthogonal summand $W_p$ of dimension $n_p$ admits an orthogonal family of $n_p$ symmetric unitary matrices $U \in W_p \cap U(d)$ (unitary on the *entire* space $\mathbb{C}^d$), then their union is an $\mathrm{OSUB}(d)$ of size $\sum_p n_p = r_d$.

**Remark on naive tensor products.** As noted by Ma (2026, Section 5.1), raw tensor products $\mathrm{OSUB}(a) \otimes \mathrm{OSUB}(b)$ do *not* yield $\mathrm{OSUB}(ab)$ for odd $a, b$, because $\mathcal{S}_{ab} = (\mathcal{S}_a \otimes \mathcal{S}_b) \oplus (\mathcal{K}_a \otimes \mathcal{K}_b)$ and skew-symmetric matrices of odd order are singular (so $\mathcal{K}_a$ contains no unitaries). Our constructions avoid this obstruction entirely by decomposing $\mathcal{S}_d$ directly via graph frames, complex diagonal congruences, and subgroup-equivariant chirped circulants.

---

## 2. Three Universal Operator Gluing Lemmas

Throughout this section, let $d \ge 3$ be odd and set $\omega = e^{2\pi i / d}$.

### Lemma A (Effective-Degree-2 $C_4$-Factor + Diagonal)

*Let $V = A \sqcup V(F)$ be a partition of $\{0, \dots, d-1\}$ into a set $A$ of size $a \ge 0$ and $k \ge 0$ vertex-disjoint $4$-cycles $F = C_4^{(0)} \sqcup \dots \sqcup C_4^{(k-1)}$ ($a + 4k = d$). Then the $d$-dimensional subspace $\mathcal{D}_A \oplus \mathcal{S}(F)$ admits an orthogonal basis of $d$ symmetric unitaries in $U(d)$.*

**Proof.** Index the $d$ frequencies $\{0, 1, \dots, d-1\}$ as one frequency $f_v$ for each $v \in A$ and four consecutive frequencies $(f_s, f_s+1, f_s+2, f_s+3)$ for each $4$-cycle $C_4^{(s)} = (x_s, y_s, z_s, w_s)$ (with bipartition $\{x_s, z_s\} \times \{y_s, w_s\}$). For each $j \in \mathbb{Z}_d$, define $U_j \in \mathcal{D}_A \oplus \mathcal{S}(F)$ by:
- $(U_j)_{vv} = \omega^{f_v j}$ for $v \in A$;
- on the $4$-cycle $C_4^{(s)}$, place the symmetric $4 \times 4$ block $\begin{pmatrix} 0 & W_s(j) \\ W_s(j)^T & 0 \end{pmatrix}$ between $\{x_s, z_s\}$ and $\{y_s, w_s\}$, where
$$
W_s(j) = \frac{1}{\sqrt{2}} \begin{pmatrix} \omega^{f_s j} & \omega^{(f_s + 1) j} \\ -\omega^{(f_s + 2) j} & \omega^{(f_s + 3) j} \end{pmatrix}.
$$
Each $U_j$ is clearly symmetric. Its diagonal entries on $A$ have modulus $1$, and each $W_s(j)$ is unitary because its row norms equal $\frac{1}{2} + \frac{1}{2} = 1$ and the inner product of its two rows is
$$
\frac{1}{2}\Bigl(-\omega^{(f_s - (f_s + 2)) j} + \omega^{((f_s + 1) - (f_s + 3)) j}\Bigr) = \frac{1}{2}\bigl(-\omega^{-2j} + \omega^{-2j}\bigr) = 0.
$$
Hence $U_j \in U(d)$ for all $j \in \mathbb{Z}_d$. Finally, every frequency $f \in \mathbb{Z}_d$ occurs with total squared-modulus weight $1$ (weight $1$ on $A$, and weight $2 \cdot \frac{1}{2} = 1$ per unordered edge of each $C_4^{(s)}$), so
$$
\operatorname{Tr}(U_j^\dagger U_{j'}) = \sum_{f=0}^{d-1} \omega^{f(j' - j)} = d\,\delta_{j, j'}. \qquad \square
$$

---

### Lemma B (Paired Half-$C_6$ + $C_4$-Factor + Diagonal)

*Let $d \ge 7$ be odd, and let $C_6 = (v_0, v_1, v_2, v_3, v_4, v_5)$ be a $6$-cycle in $K_d$ with edge partition $E(C_6) = M_1 \sqcup M_2$, where $M_1 = \{\{v_0, v_1\}, \{v_2, v_3\}, \{v_4, v_5\}\}$ and $M_2 = \{\{v_1, v_2\}, \{v_3, v_4\}, \{v_5, v_0\}\}$. Decompose $\mathcal{D}_{V(C_6)} = \mathcal{D}_6^- \oplus \mathcal{D}_6^+$ orthogonally by*
$$
\mathcal{D}_6^\mp = \operatorname{span}_{\mathbb{C}}\bigl\{ E_{v_0 v_0} \mp E_{v_1 v_1},\; E_{v_2 v_2} \mp E_{v_3 v_3},\; E_{v_4 v_4} \mp E_{v_5 v_5} \bigr\}.
$$
*Suppose $V \setminus V(C_6)$ admits two partitions $A_0 \sqcup V(F_0)$ and $A_1 \sqcup V(F_1)$ into diagonal sets $A_0, A_1$ (with $|A_1| \ge 1$) and $C_4$-factors $F_0, F_1$ ($|A_t| + 6 + 4|F_t| = d$). Then:*
1. *$\mathcal{D}_{A_0} \oplus (\mathcal{D}_6^- \oplus \mathcal{S}(M_1)) \oplus \mathcal{S}(F_0)$ admits an orthogonal basis of $d$ symmetric unitaries;*
2. *$\mathcal{D}_{A_1} \oplus (\mathcal{D}_6^+ \oplus \mathcal{S}(M_2)) \oplus \mathcal{S}(F_1)$ admits an orthogonal basis of $d$ symmetric unitaries.*

**Proof.**
**(1) Half 0 ($\mathcal{D}_6^- \oplus \mathcal{S}(M_1)$):** On each edge $e_r = \{v_{2r}, v_{2r+1}\} \in M_1$ ($r = 0, 1, 2$), the two real symmetric orthogonal matrices
$$
B_1 = \frac{1}{\sqrt{2}} \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix},
\qquad
B_2 = \frac{1}{\sqrt{2}} \begin{pmatrix} 1 & -1 \\ -1 & -1 \end{pmatrix}
$$
span $\operatorname{span}\{E_{v_{2r}, v_{2r}} - E_{v_{2r+1}, v_{2r+1}},\, E_{v_{2r}, v_{2r+1}} + E_{v_{2r+1}, v_{2r}}\}$, are orthogonal ($\operatorname{Tr}(B_1^\dagger B_2) = 0$), and satisfy $B_1 B_2^\dagger = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix} = -B_2 B_1^\dagger$. Assign two distinct frequencies $p_r = 2r, q_r = 2r + 1$ ($r = 0, 1, 2$, covering $\{0, 1, 2, 3, 4, 5\}$) and set on block $e_r$:
$$
M_r(j) = \alpha_r(j) B_1 + \beta_r(j) B_2,
\qquad
\alpha_r(j) = \frac{\omega^{p_r j} + \omega^{q_r j}}{2},
\qquad
\beta_r(j) = \frac{\omega^{p_r j} - \omega^{q_r j}}{2 i}.
$$
Writing $\phi = \pi (p_r + q_r) j / d$ and $\theta = \pi (p_r - q_r) j / d$, we have $\alpha_r(j) = e^{i\phi} \cos\theta$ and $\beta_r(j) = e^{i\phi} \sin\theta$, so $|\alpha_r(j)|^2 + |\beta_r(j)|^2 = 1$ and $\alpha_r(j)\overline{\beta_r(j)} \in \mathbb{R}$. Because $B_1 B_2^\dagger + B_2 B_1^\dagger = 0$, it follows that $M_r(j) M_r(j)^\dagger = (|\alpha_r(j)|^2 + |\beta_r(j)|^2) I_2 + (\alpha_r(j)\overline{\beta_r(j)} - \beta_r(j)\overline{\alpha_r(j)}) B_1 B_2^\dagger = I_2$. Moreover,
$$
\operatorname{Tr}\bigl(M_r(j)^\dagger M_r(j')\bigr) = 2\bigl(\overline{\alpha_r(j)}\alpha_r(j') + \overline{\beta_r(j)}\beta_r(j')\bigr) = \omega^{p_r(j' - j)} + \omega^{q_r(j' - j)}.
$$
Assigning the remaining $d - 6$ consecutive frequencies $\{6, \dots, d-1\}$ to $A_0$ and $F_0$ exactly as in Lemma A yields $d$ symmetric unitaries in $\mathcal{D}_{A_0} \oplus \mathcal{D}_6^- \oplus \mathcal{S}(M_1) \oplus \mathcal{S}(F_0)$ with $\operatorname{Tr}(U_j^\dagger U_{j'}) = \sum_{f=0}^{d-1} \omega^{f(j'-j)} = d\,\delta_{j, j'}$.

**(2) Half 1 ($\mathcal{D}_6^+ \oplus \mathcal{S}(M_2)$):** Set $(f_0, f_1, f_2) = (0, 1, 3)$. For each $j \in \mathbb{Z}_d$, define the $C_6$ block of $U_j$ by:
- diagonal entries $(U_j)_{v_{2r}, v_{2r}} = (U_j)_{v_{2r+1}, v_{2r+1}} = \frac{1}{\sqrt{2}} \omega^{2 f_r j}$ for $r = 0, 1, 2$ (strictly in $\mathcal{D}_6^+$);
- off-diagonal entries on $M_2$: $(U_j)_{v_1 v_2} = (U_j)_{v_2 v_1} = \frac{i}{\sqrt{2}} \omega^{(f_0 + f_1) j}$, $(U_j)_{v_3 v_4} = (U_j)_{v_4 v_3} = \frac{i}{\sqrt{2}} \omega^{(f_1 + f_2) j}$, and $(U_j)_{v_5 v_0} = (U_j)_{v_0 v_5} = \frac{i}{\sqrt{2}} \omega^{(f_2 + f_0) j}$.

On each edge $\{v_{2r+1}, v_{2r+2}\} \in M_2$ (indices mod 6), the $2 \times 2$ symmetric block is $\frac{1}{\sqrt{2}} \begin{pmatrix} \omega^{2 f_r j} & i \omega^{(f_r + f_{r+1}) j} \\ i \omega^{(f_r + f_{r+1}) j} & \omega^{2 f_{r+1} j} \end{pmatrix}$, whose rows have squared norm $1$ and inner product $\frac{1}{2}(-i \omega^{(f_r - f_{r+1}) j} + i \omega^{(f_r - f_{r+1}) j}) = 0$, so it is unitary! The six frequencies used on $C_6$ are $\{2 f_0, 2 f_1, 2 f_2, f_0 + f_1, f_1 + f_2, f_2 + f_0\} = \{0, 2, 6, 1, 4, 3\}$, which are **pairwise distinct modulo every odd $d \ge 7$**, each occurring with total squared-modulus weight $2 \cdot \frac{1}{2} = 1$. Since $|A_1| \ge 1$, assign the isolated remaining frequency $5$ to one vertex of $A_1$, and assign the contiguous block $\{7, 8, \dots, d-1\}$ to the remaining $|A_1| - 1$ vertices of $A_1$ and all $C_4$'s of $F_1$ as in Lemma A. This yields $d$ orthogonal symmetric unitaries spanning $\mathcal{D}_{A_1} \oplus \mathcal{D}_6^+ \oplus \mathcal{S}(M_2) \oplus \mathcal{S}(F_1)$. $\square$

---

### Lemma C (Universal Degree-4 Bridge)

*Let $d = 19 + 4r$ with $r = 0$ or $r \ge 2$ (equivalently $d \equiv 3 \pmod 4$, $d = 19$ or $d \ge 27$). Partition $V = \{0, \dots, d-1\}$ into a $3$-vertex clique $T$, two vertex-disjoint $8$-vertex bipartite graphs $K_1 = K_{4,4}(A_1, B_1)$ and $K_2 = K_{4,4}(A_2, B_2)$, and the remaining $4r$ vertices $W$. Let $E_0, E_1$ be any two edge-disjoint $C_4$-factors on $W$ (empty when $r = 0$). Then the $2d$-dimensional subspace*
$$
\mathcal{S}_3(T) \oplus \mathcal{S}(K_1) \oplus \mathcal{S}(K_2) \oplus \mathcal{S}(E_0) \oplus \mathcal{S}(E_1)
$$
*(where $\mathcal{S}_3(T) = \mathcal{D}_T \oplus \mathcal{S}(K_3(T))$) admits an orthogonal basis of $2d$ symmetric unitaries in $U(d)$ over $\mathbb{Q}(\zeta_d, i, \sqrt{2}, \sqrt{7})$.*

**Proof.** Let $z = \frac{-1 + i\sqrt{7}}{4}$ ($|z|^2 = 1/2$, $2\operatorname{Re}(z) = -1/2$), so the $3 \times 3$ symmetric matrix $A_3 = (z - \frac{1}{2}) I_3 + \frac{1}{2} J_3$ is unitary (diagonal modulus$^2 = 1/2$, off-diagonal modulus$^2 = 1/4$). Let $H_4 = \frac{1}{2} \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix}^{\otimes 2}$ be the normalized real $4 \times 4$ Sylvester Hadamard matrix (all entries have modulus$^2 = 1/4$). Specify the exact frequency labels and fourth-root-of-unity twist phases:
- On $T$ ($3$ vertices): $\alpha = (1, 4, 6)$, $D_\theta = (-1, i, -1)$.
- On $K_1 = (A_1, B_1)$: $X_1 = (1, 4, 11, 11)$, $Y_1 = (0, 5, 6, 8)$, $L_1 = (-i, -1, -1, 1)$, $R_1 = (-1, -i, -i, 1)$.
- On $K_2 = (A_2, B_2)$: $X_2 = (1, 2, 3, 6)$, $Y_2 = (0, 2, 12, 12)$, $L_2 = (-i, -1, i, 1)$, $R_2 = (1, 1, -1, 1)$.

For each $b \in \{0, 1\}$ and $j \in \mathbb{Z}_d$, define $U_{b, j} \in U(d)$ blockwise:
- On $T$: $(U_{b, j})_{T_u, T_v} = (A_3)_{uv}\, \omega^{(\alpha_u + \alpha_v) j}\, (D_\theta[u] D_\theta[v])^b$.
- On $K_m$ ($m \in \{1, 2\}$): $(U_{b, j})_{A_{m, u}, B_{m, v}} = (U_{b, j})_{B_{m, v}, A_{m, u}} = (H_4)_{uv}\, \omega^{(X_{m, u} + Y_{m, v}) j}\, (L_m[u] R_m[v])^b$.
- On $W$: place the Lemma A $C_4$-factor construction on $E_b$ using the $4r$ frequencies $\{20, 21, \dots, 19 + 4r\} \equiv \{20, \dots, d-1, 0\} \pmod d$ (disjoint from $\{1, \dots, 19\}$!).

Because diagonal congruence preserves symmetry and unitarity on every block, every $U_{b, j}$ is symmetric and unitary. To verify orthogonality $\operatorname{Tr}(U_{b, j}^\dagger U_{b', j'}) = d\,\delta_{b, b'}\delta_{j, j'}$, note that each entry on $T$ (diagonal: weight $1/2$; unordered off-diagonal pair: weight $2 \cdot \frac{1}{4} = 1/2$) and each unordered edge of $K_1, K_2$ (weight $2 \cdot \frac{1}{4} = 1/2$) contributes $1/2$ to its frequency sum $f \in \{1, \dots, 19\}$ and $\frac{1}{2} \chi(u)\chi(v)$ to the cross-channel $(b=0, b'=1)$ frequency sum. Direct enumeration across all 19 frequencies $f \in \{1, \dots, 19\}$ gives **exact total weight $1$** and **exact cross-weight $0$** at every single $f$:

| Freq $f$ | Two weight-$\frac{1}{2}$ contributors (with twist product $\chi(u)\chi(v)$) | Sum of weights | Cross sum |
|---:|---|---:|---:|
| $1$ | $K_1(0,0): i$,\; $K_2(0,0): -i$ | $1$ | $0$ |
| $2$ | $T(0,0): +1$,\; $K_2(1,0): -1$ | $1$ | $0$ |
| $3$ | $K_2(2,0): +i$,\; $K_2(0,1): -i$ | $1$ | $0$ |
| $4$ | $K_1(1,0): +1$,\; $K_2(1,1): -1$ | $1$ | $0$ |
| $5$ | $T(0,1): -i$,\; $K_2(2,1): +i$ | $1$ | $0$ |
| $6$ | $K_1(0,1): -1$,\; $K_2(3,0): +1$ | $1$ | $0$ |
| $7$ | $T(0,2): +1$,\; $K_1(0,2): -1$ | $1$ | $0$ |
| $8$ | $T(1,1): -1$,\; $K_2(3,1): +1$ | $1$ | $0$ |
| $9$ | $K_1(0,3): -i$,\; $K_1(1,1): +i$ | $1$ | $0$ |
| $10$ | $T(1,2): -i$,\; $K_1(1,2): +i$ | $1$ | $0$ |
| $11$ | $K_1(2,0): +1$,\; $K_1(3,0): -1$ | $1$ | $0$ |
| $12$ | $T(2,2): +1$,\; $K_1(1,3): -1$ | $1$ | $0$ |
| $13$ | $K_2(0,2): +i$,\; $K_2(0,3): -i$ | $1$ | $0$ |
| $14$ | $K_2(1,2): +1$,\; $K_2(1,3): -1$ | $1$ | $0$ |
| $15$ | $K_2(2,2): -i$,\; $K_2(2,3): +i$ | $1$ | $0$ |
| $16$ | $K_1(2,1): +i$,\; $K_1(3,1): -i$ | $1$ | $0$ |
| $17$ | $K_1(2,2): +i$,\; $K_1(3,2): -i$ | $1$ | $0$ |
| $18$ | $K_2(3,2): -1$,\; $K_2(3,3): +1$ | $1$ | $0$ |
| $19$ | $K_1(2,3): -1$,\; $K_1(3,3): +1$ | $1$ | $0$ |

Since $E_0$ and $E_1$ are edge-disjoint, the $W$-blocks contribute $\sum_{f=20}^{19+4r} \omega^{f(j'-j)}$ when $b = b'$ and $0$ when $b \ne b'$. Hence:
- for $b = b'$: $\operatorname{Tr}(U_{b, j}^\dagger U_{b, j'}) = \sum_{f=1}^{19} \omega^{f(j'-j)} + \sum_{f=20}^{d} \omega^{f(j'-j)} = d\,\delta_{j, j'}$;
- for $b \ne b'$: $\operatorname{Tr}(U_{0, j}^\dagger U_{1, j'}) = \sum_{f=1}^{19} 0 \cdot \omega^{f(j'-j)} + 0 = 0$. $\square$

---

## 3. Elementary $C_4$-Frame Theorems and Paired-$K_{4,4}$ Gluing

### Definitions

1. **($C_4$-frame):** A *$C_4$-frame* of type $g_1, \dots, g_t$ ($4 \mid g_i$) is an edge-decomposition of the complete multipartite graph $K_{g_1, \dots, g_t}$ on groups $G_1, \dots, G_t$ into holey parallel classes: for each $i \in \{1, \dots, t\}$, there are $g_i / 2$ edge-disjoint $C_4$-factors covering $V \setminus G_i$.
2. **(Paired-$K_{4,4}$ $C_4$-frame):** A $C_4$-frame is *paired-$K_{4,4}$* if for every group $G_i$, its $g_i / 2 = 2(g_i / 4)$ holey $C_4$-factors partition into $g_i / 4$ pairs $(F_{i, 2r}, F_{i, 2r+1})$ whose union $F_{i, 2r} \cup F_{i, 2r+1}$ contains at least two vertex-disjoint copies of $K_{4,4}$.
3. **(4-ARCS for $d = 8M + 1$):** An edge-decomposition of $K_{8M+1}$ into $4M$ almost-parallel $C_4$-factors (each missing one distinct vertex) plus one half-parallel $C_4$-factor (covering $4M$ vertices and missing the remaining $4M + 1$ vertices). By Lemma A applied to each of the $4M + 1$ classes, a $4$-ARCS of $K_{8M+1}$ immediately yields $\mathrm{OSUB}(8M + 1)$.
4. **($C_6$-modified 4-ARCS for $d = 8M + 5$):** An edge-decomposition of $K_{8M+5} \setminus E(C_6)$ into $4M + 1$ almost-parallel $C_4$-factors (each missing one vertex outside $V(C_6)$) plus two paired $C_4$-factors missing $V(C_6) \cup A_0$ and $V(C_6) \cup A_1$ ($|A_0| = |A_1| = 3$, disjoint from each other and from the $4M + 1$ singletons). By Lemma A on the $4M + 1$ classes and Lemma B on the paired class, this immediately yields $\mathrm{OSUB}(8M + 5)$.
5. **($\mathrm{HF}_3(4k)$ block with hole $I$ and $c \in \{0, 1, 2\}$ leftover $K_{4,4}$'s):** On $G \cup I$ ($|G| = 4k$, $|I| = 3$), an edge-decomposition of $K_{4k+3} \setminus E(K_3(I))$ into:
   - $2k$ internal $C_4$-classes (partitioned into pairs missing internal $K_3$'s for Lemma C, pairs missing an internal $C_6 \cup \{x\}, C_6 \cup \{y\}$ for Lemma B, and singletons missing $3$-sets for Lemma A) whose missed diagonal sets partition $G$ with multiplicity $1$, together with the removed internal $K_3$'s and $C_6$'s;
   - plus a *shared-hole contribution* covering all of $G$ and missing $I$, consisting of $c$ vertex-disjoint $K_{4,4}$'s (each splitting into two $C_4$-factors if excess) and two edge-disjoint $C_4$-factors on the remaining $4k - 8c$ vertices of $G$.

### Building Block: 4-Line 1-Factorization of $C_m[2]$ for Odd $m \ge 3$

Let a $4$-block $B = \{b_0, b_1, b_2, b_3\}$ be split into two pairs $B^0 = \{b_0, b_1\}$ and $B^1 = \{b_2, b_3\}$. Any complete bipartite graph $K_{4,4}(A, B)$ decomposes into two complementary $2 C_4$-halves: the **EVEN** half $K_{2,2}(A^0, B^0) \sqcup K_{2,2}(A^1, B^1)$ and the **ODD** half $K_{2,2}(A^0, B^1) \sqcup K_{2,2}(A^1, B^0)$.

**Proposition 3.1 (Odd Cycle of Full $K_{4,4}$'s).** *For any odd $m \ge 3$ and any cycle of $m$ disjoint $4$-blocks $(B_0, \dots, B_{m-1})$ with full $K_{4,4}$ between $B_r$ and $B_{r+1 \bmod m}$, the $16m$ edges decompose into $4$ edge-disjoint $C_4$-factors of $\bigcup_{r=0}^{m-1} B_r$.*

**Proof.** Viewing each pair $(r, s) \in \mathbb{Z}_m \times \{0, 1\}$ as a vertex of the $4$-regular graph $C_m[2]$, the four edge-disjoint perfect matchings
- $M_0$: $\{(0,0)-(1,0)\} \cup \{(r, r\bmod 2)-(r+1, r\bmod 2) : 1 \le r \le m-2\} \cup \{(m-1, 0)-(0, 1)\}$,
- $M_1$: $\{(0,0)-(1,1)\} \cup \{(r, (r-1)\bmod 2)-(r+1, (r-1)\bmod 2) : 1 \le r \le m-2\} \cup \{(m-1, 1)-(0, 1)\}$,
- $M_2$: $\{(0,1)-(1,1)\} \cup \{(r, 0)-(r+1, 1) : 1 \le r \le m-2\} \cup \{(m-1, 0)-(0, 0)\}$,
- $M_3$: $\{(0,1)-(1,0)\} \cup \{(r, 1)-(r+1, 0) : 1 \le r \le m-2\} \cup \{(m-1, 1)-(0, 0)\}$

cover all $2m$ vertices each and partition all $4$ edges on every step $r \to r+1$. Replacing each edge $(r, s)-(r+1, s')$ by $K_{2,2}(B_r^s, B_{r+1}^{s'})$ gives $4$ edge-disjoint $C_4$-factors. $\square$

---

### Theorem F1 (Universal Odd-$u$ Elementary $C_4$-Frame)

*For every odd $u \ge 3$, every $a \ge 1$, and every $b$ satisfying either (i) $b = 0$, (ii) $a \le b \le (u-1)a$, or (iii) $a$ even and $0 < b < a$, there exists an explicit $C_4$-frame of type $(4a)^u (4b)^1$ constructed solely via König's theorem (1916) and Proposition 3.1.*

**Proof.** Partition each group $H_i$ ($i \in \mathbb{Z}_u$) into $a$ disjoint $4$-blocks $H_i[x]$ ($x \in \mathbb{Z}_a$) and $H_u$ into $b$ disjoint $4$-blocks $H_u[y]$ ($y \in \mathbb{Z}_b$). Set $t = (u-1)/2$.
- **Case $b = 0$:** For each $j \in \mathbb{Z}_u$, the near-1-factor $\{\{j+s, j-s\} : 1 \le s \le t\}$ of $K_u \setminus \{j\}$ decomposes into $2a$ holey $C_4$-factors by pairing $H_{j+s}[x]$ with $H_{j-s}[(x + m) \bmod a]$ ($m \in \mathbb{Z}_a$, parity $p \in \{0, 1\}$).
- **Case $a \le b \le (u-1)a$:** Write $b = \sum_{s=1}^t b_s$ with each $b_s \in \{0\} \cup [a, 2a]$ (possible by taking $q = \lceil b / (2a) \rceil \le t$ active terms). Partition the $ab$ edges of $K_{a, b}$ into $t$ subgraphs $E_s = \{(x, (x + \mathrm{off}) \bmod b) : x \in \mathbb{Z}_a,\; \mathrm{off} \in [\text{pref}_{s-1}, \text{pref}_s)\}$, so every $x \in \mathbb{Z}_a$ has degree $b_s$ in $E_s$ and every $y \in \mathbb{Z}_b$ has $\sum_s \deg_{E_s}(y) = a$.
  - *Missing $H_j$ ($j \in \mathbb{Z}_u$):* Inactive steps ($b_s = 0$) contribute $2a$ full $C_4$-factors directly on $(H_{j+s}, H_{j-s})$. On active steps ($b_s > 0$) plus $H_u$, 2-color $H_u$ and $H_{j+s}$ with color $0$ (putting $B^0 \in L, B^1 \in R$) and $H_{j-s}$ with color $1$ (putting $B^1 \in L, B^0 \in R$). Place $E_s$ ODD halves on $(H_{j+s}, H_u)$, $E_s$ EVEN halves on $(H_{j-s}, H_u)$, and $2a - b_s \in [0, a]$ EVEN circulant matchings ($m = 0, \dots, 2a - b_s - 1$) on $(H_{j+s}, H_{j-s})$. Every edge goes between $L$ and $R$, and every vertex has degree $2a$ ($b_s + (2a - b_s) = 2a$ on $H_{j \pm s}$; $2 \sum_s \deg_{E_s}(y) = 2a$ on $H_u$). By König's theorem, this decomposes into $2a$ holey $C_4$-factors.
  - *Missing $H_u$:* For each active step $s$, the leftover edges along the step-$2s$ $u$-cycle of $K_u$ consist of $2a - b_s$ ODD circulant matchings (each a $2$-regular bipartite graph between $\{B^0\}$ and $\{B^1\}$, splitting into $2$ $C_4$-factors by König) and $b_s - a$ FULL $K_{4,4}$ circulant matchings (each a disjoint union of cycles of full $K_{4,4}$'s, splitting into $4$ $C_4$-factors by alternating edges on even cycles and Proposition 3.1 on odd cycles). Total: $\sum_s (2(2a - b_s) + 4(b_s - a)) = 2 \sum_s b_s = 2b$ factors!
- **Case $a$ even, $0 < b < a$:** Put $m = a - b$ and define the $m$-matching on $\mathbb{Z}_a \times \mathbb{Z}_a$ by $y_k = k$ ($0 \le k < m$) and $x_k = 2k \bmod a$ for $k < a/2$, $x_k = (2k + 1) \bmod a$ for $k \ge a/2$. Both $\{x_k\}$ and the difference set $D = \{(y_k - x_k) \bmod a\}$ have exact size $m$ (for $k < a/2$, $x_k$ is even and $y_k - x_k \equiv -k \in \{0, a-1, \dots, a/2+1\}$; for $k \ge a/2$, $x_k$ is odd and $y_k - x_k \equiv -k-1 \in \{a-m, \dots, a/2-1\}$, disjoint from the first set). Order the complement $X_{\mathrm{rem}} = \mathbb{Z}_a \setminus \{x_k\}$ as $\{2m - a + 1 + 2i\}_{0 \le i < b}$ if $m \ge a/2$, or $\{2m + 2i\}_{0 \le i < a/2 - m} \cup \{1 + 2r\}_{0 \le r < a/2}$ if $m < a/2$, paired with $Y_{\mathrm{rem}} = \{m, \dots, a-1\}$; all $b$ differences $(Y_{\mathrm{rem}}[i] - X_{\mathrm{rem}}[i]) \bmod a$ are pairwise distinct!
  - *Missing $H_j$:* Steps $s \ge 2$ supply $2a$ full $C_4$-factors directly. On $(H_{j+1}, H_{j-1}, H_u)$, for $s = 0, \dots, a/2 - 1$ (Type I) and $s = a/2, \dots, a - 1$ (Type I'), cyclic shifts $+s$ of $(x_k, y_k)$ consume all $m$ ODD differences $D$ on $(H_{j+1}, H_{j-1})$ while shifts of $(X_{\mathrm{rem}}, Y_{\mathrm{rem}})$ consume $a/2$ disjoint edges per half-type on the remaining bipartite pairs. Removing these $a$ explicit factors leaves an $a$-regular bipartite graph between $L = \{H_{j+1}^0, H_{j-1}^1, H_u^0\}$ and $R = \{H_{j+1}^1, H_{j-1}^0, H_u^1\}$, which splits into $a$ more $C_4$-factors by König.
  - *Missing $H_u$:* The $b$ unused ODD differences $\mathbb{Z}_a \setminus D$ along the step-$2$ $u$-cycle are $b$ $2$-regular bipartite graphs between $\{B^0\}$ and $\{B^1\}$, giving $2b$ $C_4$-factors! $\square$

---

### Theorem F2 (Four-Group Elementary $C_4$-Frames $(4a)^4$ and $(4a)^4 (4b)^1$)

*For every $a \ge 1$, there exists an explicit $C_4$-frame of type $(4a)^4$, and for every $a \le b \le 2a$, an explicit $C_4$-frame of type $(4a)^4 (4b)^1$.*

**Proof.**
- **Type $(4a)^4$:** On $K_4$ with vertices $\{0, 1, 2, 3\}$, assign EVEN/ODD edge parities to the four missing-vertex triangles as:
  - Missing $0$ ($\{1, 2, 3\}$, colors $0, 1, 1$): $(1,2)_E, (1,3)_E, (2,3)_O$;
  - Missing $1$ ($\{0, 2, 3\}$, colors $1, 0, 1$): $(0,2)_E, (2,3)_E, (0,3)_O$;
  - Missing $2$ ($\{0, 1, 3\}$, colors $0, 1, 1$): $(0,1)_E, (0,3)_E, (1,3)_O$;
  - Missing $3$ ($\{0, 1, 2\}$, colors $0, 0, 0$): $(0,1)_O, (1,2)_O, (0,2)_O$.
  Each of the $6$ edges of $K_4$ is used once EVEN and once ODD, and each triangle yields a $2a$-regular bipartite multigraph splitting into $2a$ $C_4$-factors by König.
- **Type $(4a)^4 (4b)^1$ ($a \le b \le 2a$):** Set $c_2 = \lfloor b/2 \rfloor$, $c_3 = \lceil b/2 \rceil$, $w_{12} = a - c_2$, $w_{31} = a - c_3$ (note $2 w_{31} \le a$). Split the EVEN edges of $K_{a, b}$ into $E_{c_2}$ ($c_2$ cyclic diagonals) and $E_{c_3}$ ($c_3$ cyclic diagonals). For each Missing $H_i$ ($i \in \mathbb{Z}_4$, $g_r = (i+r) \bmod 4$), color $H_4$ and $H_{g_1}$ by $0$ and $H_{g_2}, H_{g_3}$ by $1$; place all $ab$ ODD edges on $(H_{g_1}, H_4)$, $E_{c_2}$ EVEN on $(H_{g_2}, H_4)$, $E_{c_3}$ EVEN on $(H_{g_3}, H_4)$, $w_{12}$ EVEN matchings on $(H_{g_1}, H_{g_2})$, all $a$ ODD matchings on $(H_{g_2}, H_{g_3})$, and $w_{31}$ EVEN matchings on the diagonal $(H_{g_1}, H_{g_3})$ (using indices $0 \dots w_{31}-1$ for $i \in \{0, 1\}$ and $w_{31} \dots 2w_{31}-1$ for $i \in \{2, 3\}$). Every vertex has degree $2a$, giving $2a$ factors by König. For Missing $H_4$, the remaining $a - 2 w_{31}$ EVEN diagonal matchings on $(H_0, H_2) \sqcup (H_1, H_3)$ give $a - 2 w_{31}$ direct factors, and the remaining $c_2$ EVEN 4-cycle matchings plus $a$ ODD diagonal matchings form a $(2c_2 + a)$-regular bipartite graph (colors $0, 1, 0, 1$), yielding $(a - 2w_{31}) + (2c_2 + a) = 2b$ factors by König. $\square$

---

### Theorems F3, F4, and F5 (Special $K_{4,4}$-Rich Frames $8^3 4^1$, $8^4 4^1$, and $20^8 24^1$)

- **Theorem F3 ($8^3 4^1$, Missing $4$-group = $3$ full $K_{4,4}$'s):** Label the $4$-blocks as $A_i, B_i \subset H_i$ ($i \in \mathbb{Z}_3$) and $C = H_3$. Missing $H_3$ takes the $3$ full $K_{4,4}$'s $(A_0, A_1), (B_1, B_2), (A_2, B_0)$ ($2$ $C_4$-factors). Missing $H_0, H_1, H_2$ apply Proposition 3.1 to the three edge-disjoint $5$-cycles of full $K_{4,4}$'s: $(C, B_1, A_2, A_1, B_2)$, $(C, A_2, A_0, B_2, B_0)$, and $(C, A_0, B_1, B_0, A_1)$.
- **Theorem F4 ($8^4 4^1$, Missing $4$-group = $4$ full $K_{4,4}$'s):** Label $A_i, B_i \subset H_i$ ($i \in \mathbb{Z}_4$) and $C = H_4$. Missing $H_4$ takes the $4$ full $K_{4,4}$'s $(A_i, B_{i+1 \bmod 4})$. Missing $H_0, H_1$ decompose into a $4$-cycle $(C, A_{i+2}, A_{i+1}, B_{i+3})$ plus a $3$-cycle $(B_{i+1}, B_{i+2}, A_{i+3})$ (Proposition 3.1); Missing $H_2, H_3$ apply Proposition 3.1 to the $7$-cycles $(C, A_0, A_3, A_1, B_0, B_3, B_1)$ and $(C, A_1, A_0, A_2, B_1, B_0, B_2)$.
- **Theorem F5 (100% Paired-$K_{4,4}$ $20^8 24^1$, resolving $d = 187$):** On groups $H_0, \dots, H_7$ (each $5$ blocks of $4$) and $H_8$ ($6$ blocks of $4$):
  - *Missing $H_8$ ($12$ factors = $6$ full $K_{4,4}$-factors):* All $5$ circulant matchings of Step-4 pairs $\{(r, r+4)\}$ plus $1$ matching of `M_1A` $= \{(0,1), (2,3), (4,5), (6,7)\}$ ($20$ disjoint $K_{4,4}$'s per pair!).
  - *Missing $H_j$ ($j \in \mathbb{Z}_8$, $10$ factors = $5$ pairs):* Take the untouched Step-2 pair $(H_{j+1}, H_{j+3})$ as $5$ full $K_{4,4}$-factors ($5$ disjoint $K_{4,4}$'s per pair!). On the remaining $5$ groups $V_j = (H_{j+2}, H_{j+4}, H_{j+5}, H_{j+6}, H_{j+7})$ and $H_8$, use coloring $\mathrm{col}_j = (0, 0, 0, 0, 1) \oplus \mathrm{flip}_j$ with $\mathrm{flip} = (1, 0, 1, 1, 0, 1, 0, 0)$, Step-1/Step-3 weights $w_{\text{even}} = (4, 1, 4, 5, 0, 5)$ (for $j$ even) and $w_{\text{odd}} = (4, 0, 5, 5, 0, 5)$ (for $j$ odd) on the 6 remaining edges $\{(1,2),(2,3),(3,4),(0,2),(0,4),(1,4)\}$ of $V_j$, and $(V_j, H_8)$ diagonal counts $d_{8,\text{even}} = (5, 1, 0, 5, 1)$, $d_{8,\text{odd}} = (5, 1, 1, 5, 0)$. Splitting each $j$'s two `(5, 1)` pairs into two degree-$6$ nodes yields a $6$-regular bipartite multigraph whose König $6$-coloring assigns the $6$ cyclic diagonals of $K_{5,6}$ so every block of $H_8$ has degree exactly $10$ in every $j$, and König's theorem extracts $10$ $C_4$-factors per $j$. All $15,040$ edges and $\ge 5$ disjoint $K_{4,4}$'s per pair are verified constructively in `verify_all.py`.

---

### Corollary 3.2 (Families of 100% Paired-$K_{4,4}$ $C_4$-Frames)

1. **2-Blowups:** Replacing each vertex $v$ of any $C_4$-frame by $\{v^{(0)}, v^{(1)}\}$ replaces every $4$-cycle $(x, y, z, w)$ by $K_{4,4}(\{x^{(0)}, x^{(1)}, z^{(0)}, z^{(1)}\}, \{y^{(0)}, y^{(1)}, w^{(0)}, w^{(1)}\})$, producing a 100% paired-$K_{4,4}$ $C_4$-frame with doubled group sizes. Applying this to the near-1-factorization of $K_u$ blown up by $2a$ (odd $u \ge 3$, $a \ge 1$) gives paired-$K_{4,4}$ $(4a)^u$; applying it to Theorems F1 and F2 gives paired-$K_{4,4}$ $(8a)^u (8b)^1$ and $(8a)^4 (8b)^1$.
2. **Wilson's Fundamental Construction on $\mathrm{TD}(4, n)$ ($n \ge 3, n \ne 6$, Bose–Shrikhande–Parker 1960):** For every $0 \le m \le 2n$, write $m = 2q + r$ with $r \in \{0, 1\}$ and $q + r \le n$. Give weight $8$ to all points of groups $1, 2, 3$; in group $4$, give weight $8$ to $q$ points, weight $4$ to $r$ points, and weight $0$ to $n - q - r$ points. Replace every block by the small frame $8^3$ (2-blowup of $4^3$), $8^4$ (2-blowup of $4^4$), or $8^3 4^1$ (Theorem F3). Every point in groups $1, 2, 3$ lies in $n \ge 3$ blocks of which at least $n - 1 \ge 2$ have type $8^3$ or $8^4$, so every pair of holey classes contains $\ge 4$ disjoint $K_{4,4}$'s. Every nonzero point of group $4$ lies in $n \ge 3$ blocks of type $8^4$ or $8^3 4^1$ (where Missing $4$-group is $3$ full $K_{4,4}$'s), giving $\ge 9$ disjoint $K_{4,4}$'s per pair. Thus $(8n)^3 (4m)^1$ is **100% paired-$K_{4,4}$** for all $n \ge 3$ ($n \ne 6$) and all $0 \le m \le 2n$.
3. **Wilson's Fundamental Construction on Affine Planes $\mathrm{TD}(5, q)$ (prime power $q \ge 4$):** Identically, taking $5$ parallel classes of lines in $\mathbb{F}_q^2$ with input frames $8^4$, $8^5$, and $8^4 4^1$ (Theorem F4) yields a **100% paired-$K_{4,4}$** $C_4$-frame of type $(8q)^4 (4m)^1$ for every prime power $q \ge 4$ and every $0 \le m \le 2q$.

### Proposition 3.3 (Gluing $\mathrm{HF}_3$ Blocks into Paired-$K_{4,4}$ Frames)

*Suppose an ordinary $C_4$-frame on groups of sizes $4k_1, \dots, 4k_s$ is filled with $\mathrm{HF}_3(4k_i)$ blocks having shared-hole $K_{4,4}$-counts $c_i$. Then this produces an ordinary $\mathrm{HF}_3(4 \sum k_i)$ block with shared-hole count $\min(2, \sum c_i)$.*

*Moreover, if a **paired-$K_{4,4}$** $C_4$-frame on groups of sizes $4k_1, \dots, 4k_t$ ($K = \sum k_i$) satisfies $K - k_i \ge 4$ for every $i$ (so $|V \setminus G_i| \ge 16$) and $\sum_{i=1}^t c_i \ge 2$ when each group $G_i$ is filled by an ordinary $\mathrm{HF}_3(4k_i)$, then $\mathrm{OSUB}(4K + 3)$ exists.*

**Proof.** Expand each ordinary $\mathrm{HF}_3(4k_i)$ down to its constituent base blocks $\mathrm{HF}_3(12), \mathrm{HF}_3(20), \mathrm{HF}_3(24)$. For each top-level group $G_i$, its $2k_i$ holey classes in the paired-$K_{4,4}$ top-level frame partition into $k_i$ pairs, each containing $\ge 2$ vertex-disjoint $K_{4,4}$'s on $V \setminus G_i$. Distribute these pairs among the base sub-blocks of $G_i$: every internal Lemma C pair receives a paired-$K_{4,4}$ top-level pair (supplying its two required $K_{4,4}$'s plus external $C_4$-factors on $V \setminus G_i$, combined with internal ordinary sub-frame $C_4$-factors), every internal Lemma B pair receives a pair of $C_4$-factors, and every internal Lemma A singleton receives one $C_4$-factor. Finally, on the shared hole $I$, the union of the shared-hole contributions across all groups contains $\sum c_i \ge 2$ vertex-disjoint $K_{4,4}$'s (splitting any excess $K_{4,4}$ beyond $2$ into two $C_4$-factors) plus two edge-disjoint $C_4$-factors on the remaining vertices, forming one final Lemma C block covering $\mathcal{S}_3(I)$. Every edge of $K_{4K+3}$ and every diagonal of $\{0, \dots, 4K+2\}$ is covered **exactly once**, yielding an $\mathrm{OSUB}(4K + 3)$. $\square$

---

## 4. The 7 Verified Base Blocks and Analytic Strong Induction to $\infty$

We found and explicitly verified $7$ compact combinatorial base blocks (stored verbatim in `data/base_blocks/` and verified edge-by-edge in `verify_all.py`):

| Base Block | Order $d$ | Structure / Symmetry | Classes | $C_4$'s | Edges covered |
|---|---:|---|---:|---:|---:|
| $K_{17}$ $4$-ARCS | 17 | $8$ almost-parallel + $1$ half-parallel | 9 | 34 | 136 |
| $K_{25}$ $4$-ARCS | 25 | $\mathbb{Z}_3$-cyclic ($4$ base orbits + $H$) | 13 | 75 | 300 |
| $K_{41}$ $4$-ARCS | 41 | $\mathbb{Z}_5$-cyclic ($4$ base orbits + $H$) | 21 | 205 | 820 |
| $K_{21}$ ($5 \pmod 8$) | 21 | $C_6$-modified $4$-ARCS ($1$ $C_6$ pair + $9$ Lemma A) | 11 | 51 | 204 |
| $\mathrm{HF}_3(12)$ | 15 | $2$ Lemma C pairs + $2$ Lemma A + $2$ hole-$I$ ($0$ $K_{4,4}$) | 8 | 24 | 96 |
| $\mathrm{HF}_3(20)$ | 23 | $4$ Lemma C + $1$ Lemma B ($C_6$) + $1$ $K_{4,4}$ for $I$ | 12 | 54 | 216 |
| $\mathrm{HF}_3(24)$ | 27 | $\mathbb{Z}_3$-cyclic: $4$ Lemma C + $4$ Lemma A + $3$ $K_{4,4}$ for $I$ | 12 | 72 | 288 |

For concreteness, $\mathrm{HF}_3(12)$ on $\{0, \dots, 14\}$ with $K_3$'s $\{0,1,2\}, \{3,4,5\}, I = \{12,13,14\}$ consists of the 8 classes:
1. `(3,9,7,14),(4,11,6,13),(5,8,10,12)` and `(3,10,7,12),(4,6,9,14),(5,11,8,13)` [miss `{0,1,2}`]
2. `(0,12,11,14),(1,9,13,10),(2,6,8,7)` and `(0,6,12,9),(1,7,11,13),(2,8,14,10)` [miss `{3,4,5}`]
3. `(0,11,3,13),(1,12,2,14),(4,9,5,10)` [miss `{6,7,8}`] and `(0,4,12,8),(1,5,14,6),(2,3,7,13)` [miss `{9,10,11}`]
4. `(0,5,6,7),(1,3,8,4),(2,9,10,11)` and `(0,3,6,10),(1,8,9,11),(2,4,7,5)` [miss `I = {12,13,14}`].

### Theorem 4.1 (Complete Analytic Strong Induction Across All Four Odd Residue Classes)

1. **$d = 8M + 1$ ($1 \pmod 8$):** Let $S_1$ be the set of $M \ge 1$ admitting a $4$-ARCS of $K_{8M+1}$. Starting from $\{2, 3, 5\} \subset S_1$ and closing under Theorems F1 and F2 (verified in `verify_all.py`), every integer $M \in \{2, 3, 5, 6\} \cup [8, 32]$ belongs to $S_1$.
   - *Strong induction for all $M \ge 32$:* Given $M \ge 32$, set $k = \lfloor (M - 8)/3 \rfloor$ and $r = M - 3k$. Then $r \in \{8, 9, 10\}$, $k \ge \lfloor 24/3 \rfloor = 8$, $k < M$, and $r \le 10 < 16 \le 2k$. By induction $k, r \in S_1$, and Theorem F1 ($u = 3$, even $a = 2k$, $b = 2r \le 4k$) yields a $C_4$-frame $(8k)^3 (8r)^1$, proving $M = 3k + r \in S_1$.
   - **Exact exceptions in $1 \pmod 8$:** $\{9, 33, 57\}$ ($M \in \{1, 4, 7\}$).

2. **$d = 8M + 5$ ($5 \pmod 8$):** Let $S_5$ be the set of $M \ge 0$ admitting a $C_6$-modified $4$-ARCS of $K_{8M+5}$. Starting from $\{2\} \subset S_5$ and closing under Theorems F1, F2, and $\mathrm{TD}(5, q)$ ($q \ge 4$ prime power, $q \in S_1$), every integer $M \in [22, 88]$ belongs to $S_5$.
   - *Strong induction for all $M \ge 88$:* Given $M \ge 88$, set $k = \lfloor (M - 22)/3 \rfloor$ and $r = M - 3k$. Then $r \in \{22, 23, 24\}$, $k \ge 22 \ge 8$ (so $k \in S_1$ by Part 1), $r < M$ (so $r \in S_5$ by induction), and $2r + 1 \le 49 \le 88 \le 4k$. Theorem F1 ($u = 3$, even $a = 2k$, odd $b = 2r + 1 \le 4k$) yields $(8k)^3 (8r + 4)^1$, proving $M = 3k + r \in S_5$.
   - **Exact exceptions in $5 \pmod 8$ (14 values, all $\le 173$):** $\{5, 13, 29, 37, 45, 53, 61, 77, 109, 117, 125, 149, 157, 173\}$.

3. **$d = 4K + 3$ (BOTH $3 \pmod 8$ and $7 \pmod 8$):** Let $H_3$ be the set of $k \ge 1$ admitting an ordinary $\mathrm{HF}_3(4k)$ block with shared-hole count $c = 2$. Starting from $\{3 (c=0), 5 (c=1), 6 (c=2), 46 (c=2\text{ via Theorem F5})\}$ and closing under Theorems F1, F2, $\mathrm{TD}(4, n)$ ($n \ge 3, n \ne 6$), and $\mathrm{TD}(5, q)$ ($q \ge 4$ prime power), every integer $k \in [39, 171]$ belongs to $H_3$.
   - *Strong induction for all $K \ge 171$ ($d \ge 687$):* Given $K \ge 171$, set $n = \lfloor (K - 39)/6 \rfloor$ and $m = K - 6n$. Then $m \in \{39, 40, 41, 42, 43, 44\}$, $n \ge \lfloor 132/6 \rfloor = 22$ (so $n \ge 3, n \ne 6$, hence $\mathrm{TD}(4, n)$ exists by Bose–Shrikhande–Parker 1960), $2n \ge 44 \ge m \ge 39$, and $2n, m < K$. By induction $2n, m \in H_3$. By Corollary 3.2(2), Wilson's construction on $\mathrm{TD}(4, n)$ produces a **100% paired-$K_{4,4}$** $C_4$-frame of type $(8n)^3 (4m)^1$ (with $K - 2n = 4n + m > 4$, $K - m = 6n > 4$, and total shared-hole count $\ge 8 \ge 2$). By Proposition 3.3, this simultaneously proves $K \in H_3$ **and** $\mathrm{OSUB}(4K + 3)$ exists!
   - *Below $K = 171$:* Exhaustive verification in `verify_all.py` using Corollary 3.2(1)–(3) and Theorem F5 (`20^8 24^1` for $K = 46, d = 187$) yields the **exact finite exception sets**:
     - **$3 \pmod 8$ (20 values, all $\le 259$):** $\{3, 11, 19, 27, 35, 43, 51, 59, 67, 83, 91, 107, 115, 131, 139, 155, 163, 211, 235, 259\}$;
     - **$7 \pmod 8$ (24 values, all $\le 391$):** $\{7, 15, 23, 31, 39, 47, 55, 71, 79, 111, 119, 127, 135, 151, 159, 167, 175, 199, 215, 271, 295, 319, 367, 391\}$. $\square$

---

## 5. Exact Algebraic Resolution of $d = 3$, $d = 117$, and All 24 Remaining $d \equiv 7 \pmod 8$

1. **$d = 3$:** Girard et al. (2022, Theorem 23) give the explicit 6 symmetric unitaries with $\alpha = \frac{3 + i\sqrt{15}}{8}$ and $\zeta = e^{2\pi i / 3}$: $\operatorname{diag}(1, \zeta, \zeta^2)$, $\operatorname{diag}(1, \zeta^2, \zeta)$, and the four sign-conjugated copies of $\frac{1}{2} I_3 - \alpha (J_3 - I_3)$ by $\operatorname{diag}(1, \pm 1, \pm 1)$ (verified directly in `verify_all.py`).

2. **$d = 117 = 9 \cdot 13$:** Di (`#4157`, Lemmas 1–2) proves that for any odd prime power $a \ge 9$, $\mathrm{OSUB}(a)$ implies $\mathrm{OSUB}(9a)$ explicitly: glue 9 copies of $\mathrm{OSUB}(a)$ on the 9 parts of $K_9[a]$, and decompose the cross-part edges into $a$ $K_9$-factors $\{(i, v + i u) : 0 \le i < 9\}$ ($u, v \in \mathbb{F}_a$), applying the zero-diagonal complex conference seed $A_9$ with abelian character group $B = \mathbb{F}_2^2 \times \mathbb{Z}_a \times \mathbb{F}_3^2$ to each factor. Both the $13$-factorization of $K_9[13]$ and the 468 unique edge sums are verified explicitly in `verify_all.py`, reducing $d = 117$ directly to our certified $\mathrm{OSUB}(13)$.

3. **All 24 Remaining $d \equiv 7 \pmod 8$ ($\le 391$):** By Zhang & Cui (`#3010`, Theorem A), for $d = 2m - 1 \equiv 7 \pmod 8$, the existence of a real Hadamard matrix $H_m$ of order $m$ and a symmetric ($S^T = S$) or skew ($S + S^T = 2I_{2m}$) real Hadamard matrix $S_{2m}$ of order $2m$ yields an explicit $\mathrm{OSUB}(d)$. For every one of the 24 remaining values of $d$, we construct $(H_m, S_{2m})$ explicitly in exact integer arithmetic (with **zero** reliance on external Hadamard censuses):
   - **23 values** ($d \ne 367$): elementary constructions via Paley Type I (skew, $q+1$ for prime power $q \equiv 3 \pmod 4$; Paley 1933), Paley Type II (symmetric, $2(q+1)$ for prime power $q \equiv 1 \pmod 4$), skew doubling $B \mapsto \begin{pmatrix} B & B \\ -B^T & B^T \end{pmatrix}$, symmetric doubling $B \mapsto \begin{pmatrix} B & B \\ B & -B \end{pmatrix}$, and Kronecker products.
   - **$d = 367$ ($m = 184, 2m = 368$):** $S_{368}$ is Paley Type I skew (since $367$ is prime $\equiv 3 \pmod 4$), and $H_{184} = H_2 \otimes W_{92}$ where $W_{92}$ is the explicit Williamson array (Williamson 1944) built from the four symmetric $\pm 1$ circulants of length $23$ whose first rows are:
     - $X_0 = (+,-,+,+,+,-,-,+,+,-,+,-,-,+,-,+,+,-,-,+,+,+,-)$,
     - $X_1 = (+,-,+,-,-,+,+,+,+,+,-,-,-,-,+,+,+,+,+,-,-,+,-)$,
     - $X_2 = (+,-,-,+,+,-,+,-,+,-,-,-,-,-,-,+,-,+,-,+,+,-,-)$,
     - $X_3 = (+,+,+,+,+,-,+,+,-,-,-,+,+,-,-,-,+,+,-,+,+,+,+)$.
   All 24 pairs $(H_m, S_{2m})$ are verified in exact integer arithmetic ($H H^T = n I_n$ and exact symmetry/skewness) in `verify_all.py`.

---

## 6. Subgroup-Symmetric Chirped Circulants and Exact Integer Banach Certification of the Final 35 Dimensions

The remaining $35$ odd dimensions consist of **$24$ odd prime powers** ($\{5, 9, 11, 13, 19, 27, 29, 37, 43, 53, 59, 61, 67, 83, 107, 109, 125, 131, 139, 149, 157, 163, 173, 211\}$) and **$11$ odd composites** ($\{33, 35, 45, 51, 57, 77, 91, 115, 155, 235, 259\}$).

### 6.1 Unified Chirped-Circulant Framework

Let $(R, +, \cdot)$ be either a finite field $\mathbb{F}_q$ (for odd prime power $d = q = p^r$, with additive character $\psi(x) = e^{2\pi i \operatorname{tr}_{\mathbb{F}_q/\mathbb{F}_p}(x)/p}$) or the modular ring $\mathbb{Z}_d$ (for odd composite $d$, with $\psi(x) = e^{2\pi i x / d}$). Let $\mathcal{F}_{x, l} = \frac{1}{\sqrt{d}} \psi(x l)$ be the unitary Fourier transform on $R$. For any subset $\mathcal{C} \subset R$ of size $(d+1)/2$ and symmetric unimodular multipliers $\rho_c : R \to S^1$ ($\rho_c(-l) = \rho_c(l)$, $\rho_c(0) = 1$), define the $r_d = d(d+1)/2$ symmetric unitary matrices
$$
(U_{c, b})_{x, y} = \psi\bigl(c(x^2 + y^2) + b(x + y)\bigr)\, g_c(x - y),
\qquad
g_c(u) = \frac{1}{d} \sum_{l \in R} \rho_c(l)\,\psi(l u)
\qquad (c \in \mathcal{C},\; b \in R).
$$
Substituting $u = x - y$ and $v = x + y$ (a bijection on $R \times R$ since $2 \in R^\times$ is invertible) factorizes the Hilbert–Schmidt inner product cleanly:
$$
\operatorname{Tr}(U_{c, b}^\dagger U_{c', b'}) = \left(\sum_{u \in R} \overline{g_c(u)}\, g_{c'}(u)\, \psi\bigl(2^{-1}(c' - c) u^2\bigr)\right) \left(\sum_{v \in R} \psi\bigl(2^{-1}(c' - c) v^2 + (b' - b) v\bigr)\right).
$$
- For $c = c'$: the second factor equals $d\,\delta_{b, b'}$ and the first equals $\sum_u |g_c(u)|^2 = 1$ (Parseval), so $\operatorname{Tr}(U_{c, b}^\dagger U_{c, b'}) = d\,\delta_{b, b'}$ automatically.
- For $c \ne c'$: the family $\{U_{c, b}\}$ is an $\mathrm{OSUB}(d)$ whenever the **shift-independent** equation
$$
\Phi(c, c') := \sum_{u \in R} \overline{g_c(u)}\, g_{c'}(u)\, \psi\bigl(2^{-1}(c' - c) u^2\bigr) = 0
$$
holds for every unordered pair $\{c, c'\} \subset \mathcal{C}$ ($c \ne c'$).

For any unit $k \in R^\times$, permuting coordinates by $x \mapsto kx$ maps $U_{c, b}$ to $U_{k^2 c, k b}$ with multiplier $\rho_c \circ k^{-1}$ (i.e., $g_{k^2 c}(u) = g_c(k u)$) and leaves $\Phi$ invariant: $\Phi(k^2 c, k^2 c') = \Phi(c, c')$.

### 6.2 Exact Square-System Reductions

**Theorem 6.1 (Odd Prime Power $\mathbb{F}_q$ Reduction — Generalizing Ma 2026, Prop. 12).** *For any odd prime power $q = p^r$, take $S = (\mathbb{F}_q^\times)^2$ and $\mathcal{C} = \{0\} \cup S$. Requiring $g_{k^2}(u) = g_1(k u)$ and $g_0(k u) = g_0(u)$ for all $k \in \mathbb{F}_q^\times$ reduces all $\binom{(q+1)/2}{2}$ complex orthogonality conditions to an exact square system of $N = (q + 1)/2$ real equations in $N$ real phase parameters:*
- *1 variable for $c = 0$ ($\rho_0(l) = \rho_0(1)$ constant on $\mathbb{F}_q^\times$) and $(q-1)/2$ variables for $c = 1$ (on $(\mathbb{F}_q^\times)/\{\pm 1\}$);*
- *2 real equations from $\Phi(0, 1) = 0$, $2 \lfloor (q-3)/4 \rfloor$ real equations from $\Phi(1, s) = 0$ ($s \in S \setminus \{1, -1\}$ modulo $s \sim s^{-1}$), and (when $q \equiv 1 \pmod 4$, so $-1 \in S$) 1 real equation $\operatorname{Re}\Phi(1, -1) = 0$ (since multiplication by $-1 \in S$ swaps $(1, -1) \mapsto (-1, 1)$, forcing $\Phi(1, -1) = \overline{\Phi(1, -1)} \in \mathbb{R}$).*

**Theorem 6.2 (Burnside Square-System Identity for Odd Composites).** *Let $d \ge 3$ be any odd integer and let $K \le \mathbb{Z}_d^\times$ be any subgroup of **odd order**. Because $|K|$ is odd, $k \mapsto k^2$ is a bijection on $K$, $-1 \notin K$, and $\gcd(k + 1, d) = 1$ for every $k \in K$. Partition $\mathbb{Z}_d \setminus \{0\}$ into disjoint pairs $\{\mathcal{O}, -\mathcal{O}\}$ of $K$-orbits, and form $\mathcal{C}$ of size $(d+1)/2$ from $\{0\}$ plus one orbit from each pair. Imposing $g_{k^2 c}(u) = g_c(ku)$ for all $k \in K$ yields an exact $N \times N$ square real system with*
$$
\#\text{variables} = \#\text{equations} = N(d, K) = \frac{1}{4 |K|} \sum_{k \in K} \bigl(\gcd(k - 1, d)^2 - 1\bigr).
$$

**Proof.** Let $N_k = \#\{l \in \mathbb{Z}_d : k l \equiv l \pmod d\} = \gcd(k - 1, d)$ (odd). Since $\gcd(k + 1, d) = 1$, no $l \ne 0$ satisfies $k l \equiv -l \pmod d$. For each orbit representative $c \in \mathcal{C}_{\mathrm{reps}}$, its stabilizer in $\langle K, -1 \rangle$ is $\operatorname{Stab}_K(c) \times \{\pm 1\}$, so by Burnside's lemma the number of nonzero multiplier orbits (free real phases, fixing $\rho_c(0) = 1$) is $\frac{1}{2|\operatorname{Stab}_K(c)|} \sum_{k \in \operatorname{Stab}_K(c)} (N_k - 1)$. Summing over $c \in \mathcal{C}$ weighted by $1/|\mathcal{O}_c| = |\operatorname{Stab}_K(c)|/|K|$ gives
$$
\#\text{variables} = \frac{1}{2|K|} \sum_{k \in K} \#\{c \in \mathcal{C} : k c \equiv c\}\,(N_k - 1).
$$
Since $\mathcal{C}$ contains $0$ and exactly half of $\{l \ne 0 : kl \equiv l\}$, we have $\#\{c \in \mathcal{C} : k c \equiv c\} = (N_k + 1)/2$, hence $\#\text{variables} = \frac{1}{4|K|} \sum_{k \in K} (N_k^2 - 1)$. Conversely, since $|K|$ is odd, no unordered pair $\{c_1, c_2\} \subset \mathcal{C}$ is swapped by $K$, so each $K$-orbit of unordered pairs gives $2$ real equations, meaning $\#\text{equations}$ equals the number of $K$-orbits of *ordered* pairs $(c_1 \ne c_2) \in \mathcal{C}^2$:
$$
\#\text{equations} = \frac{1}{|K|} \sum_{k \in K} \frac{N_k + 1}{2}\left(\frac{N_k + 1}{2} - 1\right) = \frac{1}{4|K|} \sum_{k \in K} (N_k^2 - 1) = \#\text{variables}. \qquad \square
$$
We apply Theorem 6.2 with the maximal odd-order subgroup $K = K_{\mathrm{odd}} \le \mathbb{Z}_d^\times$ for all 10 squarefree composites $\{33, 35, 51, 57, 77, 91, 115, 155, 235, 259\}$ (reducing $N$ to $\le 650$ in every case), and with $K = \{1\}$ ($N = 506$) for the non-squarefree composite $d = 45 = 9 \cdot 5$.

### 6.3 Universal Analytic Hessian Bound and Exact Integer Banach Contraction Criterion

Parameterize each free multiplier $\rho_\beta \in S^1$ ($\beta = 0, \dots, N-1$) in quadrant-optimal Cayley coordinates
$$
\rho_\beta(s_\beta) = i^{q_\beta} \frac{1 + i s_\beta}{1 - i s_\beta},
\qquad
q_\beta \in \{0, 1, 2, 3\}, \qquad s_\beta \in \mathbb{R},
$$
choosing $q_\beta$ at the approximate root $s^*$ so that $|s_\beta^*| \le \tan(\pi/8) = \sqrt{2} - 1 < 0.415$. Let $F : \mathbb{R}^N \to \mathbb{R}^N$ be the real equation map with components $\operatorname{Re}\Phi(c_1, c_2), \operatorname{Im}\Phi(c_1, c_2)$.

**Lemma 6.3 (Global Analytic Hessian Bound $H = 16$).** *For every odd prime power $q$ (Theorem 6.1) and every odd composite $d$ with odd-order subgroup $K$ (Theorem 6.2), every point $s \in \mathbb{R}^N$, and all vectors $u, w \in \mathbb{R}^N$,*
$$
\|D^2 F(s)[u, w]\|_\infty \le 16\, \|u\|_\infty \|w\|_\infty.
$$

**Proof.** Let $f(t) = \frac{1 + i t}{1 - i t}$; direct differentiation yields $|f'(t)| = \frac{2}{1 + t^2} \le 2$ and $|f''(t)| = \frac{4}{(1 + t^2)^{3/2}} \le 4$ for all $t \in \mathbb{R}$. Writing $\hat{\rho}_c = \frac{1}{\sqrt{d}} \rho_c \in \mathbb{C}^d$ (a unit vector in $\ell^2$) and $Q_\Delta = \mathcal{F} \operatorname{diag}(\psi(2^{-1} \Delta u^2)) \mathcal{F}^\dagger \in U(d)$, we have $\Phi(c_1, c_2) = \langle \hat{\rho}_{c_1}, Q_{c_2 - c_1} \hat{\rho}_{c_2} \rangle$. Because each coordinate $l \in R$ of $\hat{\rho}_c$ belongs to at most one parameter orbit $\beta(c, l)$ (and $\rho_c(0) = 1$ is constant), Parseval gives
$$
\|\partial_u \hat{\rho}_c\|_2^2 \le \frac{1}{d} \sum_{l \in R} \bigl(2 \|u\|_\infty\bigr)^2 = 4 \|u\|_\infty^2,
\qquad
\|\partial_u \partial_w \hat{\rho}_c\|_2^2 \le \frac{1}{d} \sum_{l \in R} \bigl(4 \|u\|_\infty \|w\|_\infty\bigr)^2 = 16 \|u\|_\infty^2 \|w\|_\infty^2.
$$
By the product rule, Cauchy–Schwarz, and unitarity of $Q_{c_2 - c_1}$ (valid even when $c_1, c_2$ lie in the same orbit),
$$
|\partial_u \partial_w \Phi(c_1, c_2)| \le \|\partial_u \partial_w \hat{\rho}_{c_1}\|_2 \|\hat{\rho}_{c_2}\|_2 + \|\partial_u \hat{\rho}_{c_1}\|_2 \|\partial_w \hat{\rho}_{c_2}\|_2 + \|\partial_w \hat{\rho}_{c_1}\|_2 \|\partial_u \hat{\rho}_{c_2}\|_2 + \|\hat{\rho}_{c_1}\|_2 \|\partial_u \partial_w \hat{\rho}_{c_2}\|_2
\le (4 + 4 + 4 + 4)\|u\|_\infty \|w\|_\infty = 16 \|u\|_\infty \|w\|_\infty.
$$
Taking real and imaginary parts proves the bound for every component of $F$. $\square$

**Proposition 6.4 (Exact Banach Contraction Certificate).** *Fix a rational candidate $s^* \in \mathbb{Q}^N$ and any invertible rational matrix $Y \in \mathbb{Q}^{N \times N}$ with $M_Y = \|Y\|_\infty$, $\delta \ge \|Y F(s^*)\|_\infty$, and $\varepsilon \ge \|I - Y DF(s^*)\|_\infty$. If*
$$
\varepsilon < 1
\qquad\text{and}\qquad
64\, M_Y\, \delta < (1 - \varepsilon)^2,
$$
*then setting $R = \frac{2\delta}{1 - \varepsilon}$ and $L = \varepsilon + 16 M_Y R < 1$, the Newton-like map $G(s) = s - Y F(s)$ is an $L$-contraction mapping $\overline{B_\infty(s^*, R)}$ into itself, and hence $F$ has a unique exact zero $s^{\mathrm{exact}} \in \overline{B_\infty(s^*, R)}$.*

**Proof.** For any $s \in \overline{B_\infty(s^*, R)}$ and $\|w\|_\infty \le 1$, the Mean Value Theorem and Lemma 6.3 give
$$
\|(DF(s) - DF(s^*)) w\|_\infty = \left\|\int_0^1 D^2 F(s^* + t(s - s^*))[s - s^*, w]\,dt\right\|_\infty \le 16 R,
$$
so $\|DG(s)\|_\infty \le \|I - Y DF(s^*)\|_\infty + \|Y\|_\infty \|DF(s) - DF(s^*)\|_\infty \le \varepsilon + 16 M_Y R = L$. Using $64 M_Y \delta < (1 - \varepsilon)^2$:
- $L = \varepsilon + \frac{32 M_Y \delta}{1 - \varepsilon} < \varepsilon + \frac{1 - \varepsilon}{2} = \frac{1 + \varepsilon}{2} < 1$;
- $(1 - L) R = \left(1 - \varepsilon - \frac{32 M_Y \delta}{1 - \varepsilon}\right)\frac{2\delta}{1 - \varepsilon} = 2\delta\left(1 - \frac{32 M_Y \delta}{(1-\varepsilon)^2}\right) > 2\delta \cdot \frac{1}{2} = \delta \ge \|G(s^*) - s^*\|_\infty$.
Hence for all $s \in \overline{B_\infty(s^*, R)}$, $\|G(s) - s^*\|_\infty \le \|G(s) - G(s^*)\|_\infty + \|G(s^*) - s^*\|_\infty \le L R + (1 - L) R = R$. By the Banach Fixed-Point Theorem, $G$ has a unique fixed point $s^{\mathrm{exact}} \in \overline{B_\infty(s^*, R)}$. Since $\varepsilon < 1$, $Y DF(s^*)$ is invertible, hence $Y$ is invertible, so $G(s^{\mathrm{exact}}) = s^{\mathrm{exact}} \implies F(s^{\mathrm{exact}}) = 0$. $\square$

### 6.4 Rigorous Verification of All 35 Certificates

In `verify_all.py`, every one of the 35 rational candidates $s^* \in 10^{-18} \mathbb{Z}^N$ (stored in `data/roots/`) is certified **exclusively in exact $10^{36}$-scaled Python arbitrary-precision integer interval arithmetic** (Machin's formula for $\pi$ with exact guard rounding, degree-38 Taylor enclosures for $\cos/\sin$ with rigorous $1$-ULP remainder widening, exact integer rational Cayley evaluation, and pure integer verification of $\varepsilon_{\text{num}} < Q_Y S$ and $64 M_{Y,\text{num}} \delta_{\text{num}} S < (Q_Y S - \varepsilon_{\text{num}})^2$). Every single one of the 35 cases passes with $L \le 9.61 \times 10^{-11}$, $R \le 6.36 \times 10^{-17}$, and safety margin $\frac{(1 - \varepsilon)^2}{64 M_Y \delta} \ge 4.4 \times 10^{10}\times$:

- **24 Odd Prime Powers (`FQ`, $N = (q+1)/2 \le 106$):** $d \in \{5, 9, 11, 13, 19, 27, 29, 37, 43, 53, 59, 61, 67, 83, 107, 109, 125, 131, 139, 149, 157, 163, 173, 211\}$ — all pass with $L \le 9.64 \times 10^{-12}$ and margins $2.1 \times 10^{12}\times$ to $4.5 \times 10^{15}\times$.
- **11 Odd Composites (`COMP` / `COMP1`, $N \le 650$):**
  - $d = 33$ ($N=56$, margin $1.3 \times 10^{14}\times$), $d = 35$ ($N=106$, $5.4 \times 10^{13}\times$), $d = 45$ ($N=506$, $7.0 \times 10^{12}\times$),
  - $d = 51$ ($N=650$, $2.2 \times 10^{12}\times$), $d = 57$ ($N=92$, $1.6 \times 10^{13}\times$), $d = 77$ ($N=106$, $1.0 \times 10^{13}\times$),
  - $d = 91$ ($N=242$, $5.1 \times 10^{12}\times$), $d = 115$ ($N=306$, $1.3 \times 10^{12}\times$), $d = 155$ ($N=406$, $9.3 \times 10^{11}\times$),
  - $d = 235$ ($N=606$, $4.4 \times 10^{10}\times$), $d = 259$ ($N=650$, $1.9 \times 10^{11}\times$).

Combining Theorems 4.1, Section 5, and Section 6 completes the proof of Theorem 1 for **every odd integer $d \ge 3$**. $\blacksquare$

---

## 7. Independent End-to-End Verification Summary

The self-contained pure Python 3 standard-library script `verify_all.py` (executed without `-O`, full output archived in `verification_output.txt`) independently verifies every link in the proof:
1. **Section 1:** Exact matrix check of Girard et al. Theorem 23 ($d = 3$), exact symbolic 19-frequency cancellation table and direct matrix check of Lemma C ($d \in \{19, 27, 31, 35, 39\}$), and exact $A_9$ / 468-sum / $K_9[13]$ factorization check of Di (`#4157`) Lemmas 1–2 ($d = 117$).
2. **Section 2:** Exact edge- and vertex-partition verification of all 7 combinatorial base blocks (`K_17`, `K_25`, `K_41`, `K_21`, `HF3(12)`, `HF3(20)`, `HF3(24)`).
3. **Section 3:** Constructive edge-exact verification of Theorems F1 (19 cases across all branches), F2 (10 cases including $b=0$ and $a \le b \le 2a$), F3 ($8^3 4^1$), F4 ($8^4 4^1$), and F5 (100% paired-$K_{4,4}$ $20^8 24^1$, all 15,040 edges and $\ge 5$ disjoint $K_{4,4}$'s per pair).
4. **Section 4:** Complete strong-induction base-interval verification and exhaustive partition check of every odd dimension $3 \le d \le 4003$ (zero uncovered integers).
5. **Section 5:** Exact integer verification ($H H^T = n I_n$ and exact symmetry/skewness) of all 24 Hadamard pairs $(H_m, S_{2m})$ for $d \equiv 7 \pmod 8 \le 391$ (including $W_{92} \implies H_{184}$), plus full matrix assembly of Zhang–Cui Theorem A for $d \in \{7, 15, 23\}$.
6. **Section 6:** Exact $10^{36}$-scaled pure-integer interval Banach contraction certification of all 35 remaining dimensions (24 prime powers + 11 composites).
7. **Section 7:** Full end-to-end $d \times d$ symmetric unitary matrix assembly, pairwise orthogonality, and exact Werner–Holevo channel verification ($\max |\frac{1}{r_d}\sum U_j X U_j^\dagger - \Phi_d(X)| < 10^{-14}$) across every construction family and all four odd residue classes mod 8: $d \in \{3, 5, 7, 9, 13, 15, 17, 21, 23, 25, 27, 33, 35, 63, 75, 87\}$ (including $d = 63$ via $20^3 + \mathrm{HF}_3(20)$, $d = 75$ via $24^3 + \mathrm{HF}_3(24)$, and $d = 87$ via Wilson $\mathrm{TD}(4, 3)$ $24^3 12^1 + \mathrm{HF}_3(24) + \mathrm{HF}_3(12)$).
8. **Section 8:** Four adversarial negative controls (perturbed root, flipped Hadamard sign, corrupted $K_{17}$ cycle, rank-deficient 152-unitary family), all cleanly rejected.

---

## References

1. **M. Girard, D. Leung, J. Levick, C.-K. Li, V. Paulsen, Y. T. Poon, and J. Watrous** (2022). *On the Mixed-Unitary Rank of Quantum Channels*. Communications in Mathematical Physics, 394, 919–951. DOI: `10.1007/s00220-022-04412-y` (arXiv: `2003.14405v1`).
2. **J. Levick and M. Rahaman** (2021). *An extension of Bravyi–Smolin's construction for UMEBs*. Quantum Information Processing, 20, 369. DOI: `10.1007/s11128-021-03312-9` (arXiv: `2105.00975v2`).
3. **Q. Ma** (15 November 2026). *Orthogonal bases of symmetric unitary matrices in odd dimensions and the mixed-unitary rank of the symmetric Werner–Holevo channel*. Research preprint, `hexagon:2611.00505v1` (`https://hexagonmath.org/pdf/2611.00505v1`).
4. **X. Zhang and Z. Cui** (18 December 2026). *Optimal symmetric Werner–Holevo mixtures in infinite composite families and the cost of fixed matchings*. Physics Commons `PC-090296` partial solution (Issue `#3010`).
5. **Z. Di** (19 December 2026). *Optimal Werner-Holevo mixtures for every qutrit register and all sufficiently large odd multiples of nine*. Physics Commons `PC-090296` partial solution (Issue `#4157`).
6. **R. C. Bose, S. S. Shrikhande, and E. T. Parker** (1960). *Further Results on the Construction of Mutually Orthogonal Latin Squares and the Falsity of Euler's Conjecture*. Canadian Journal of Mathematics, 12, 189–203. DOI: `10.4153/CJM-1960-016-5`.
7. **R. M. Wilson** (1972). *An existence theory for pairwise balanced designs I. Composition theorems and morphisms*. Journal of Combinatorial Theory, Series A, 13, 220–245. DOI: `10.1016/0097-3165(72)90028-3`.
8. **D. König** (1916). *Über Graphen und ihre Anwendung auf Determinantentheorie und Mengenlehre*. Mathematische Annalen, 77, 453–465. DOI: `10.1007/BF01456961`.
9. **R. E. A. C. Paley** (1933). *On Orthogonal Matrices*. Journal of Mathematics and Physics, 12, 311–320. DOI: `10.1002/sapm1933121311`.
10. **J. Williamson** (1944). *Hadamard's determinant theorem and the sum of four squares*. Duke Mathematical Journal, 11, 65–81. DOI: `10.1215/S0012-7094-44-01108-7`.
