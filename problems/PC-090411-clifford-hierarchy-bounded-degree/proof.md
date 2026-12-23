# Computational Intractability of Clifford-Hierarchy Level Determination for Bounded-Degree Permutation Gates ($`d \ge 3`$) and Structural Dichotomy at $`d = 2`$

**Problem:** Physics Commons `PC-90411` (`OpenRSI-Foundation/physics-commons#3549`)

---

## 1. Main Results and Overview

For $`n \ge 1`$, let $`\mathcal{P}_n := \{\omega P_1 \otimes \cdots \otimes P_n : \omega \in \{\pm 1, \pm i\},\, P_j \in \{I, X, Y, Z\}\}`$ be the $`n`$-qubit Pauli group. The $`n`$-qubit **Clifford hierarchy** is defined inductively by

$$
\mathcal{C}_1(n) := \mathcal{P}_n, \qquad \mathcal{C}_{k+1}(n) := \bigl\{ U \in U(2^n) : \forall P \in \mathcal{P}_n,\; U P U^\dagger \in \mathcal{C}_k(n) \bigr\} \quad (k \ge 1),
$$

with $`\mathcal{C}_\infty(n) := \bigcup_{k \ge 1} \mathcal{C}_k(n)`$ and exact hierarchy level $`\ell_n(U) := \min\{k \ge 1 : U \in \mathcal{C}_k(n)\}`$ for $`U \in \mathcal{C}_\infty(n)`$. For a bijection $`\pi : \mathbb{F}_2^n \to \mathbb{F}_2^n`$, let $`U_\pi |x\rangle := |\pi(x)\rangle`$ denote its ancilla-free permutation unitary on $`(\mathbb{C}^2)^{\otimes n}`$, and let $`\deg(\pi) := \max_{1 \le i \le n} \deg(\pi_i)`$ denote the maximum algebraic normal form (ANF) degree of its coordinates over $`\mathbb{F}_2`$.

Let $`T := \{x \mapsto x \oplus a : a \in \mathbb{F}_2^n\} \le S_{2^n}`$ be the translation subgroup, let $`\mathcal{W}_n \le S_{2^n}`$ denote the group of strictly triangular permutations

$$
\mathcal{W}_n := \bigl\{ \sigma \in S_{2^n} : \forall i \in \{1, \dots, n\},\; \sigma_i(x) = x_i \oplus f_i(x_1, \dots, x_{i-1}) \bigr\}
$$

(a Sylow $`2`$-subgroup of $`S_{2^n}`$ of order $`2^{2^n - 1}`$), and define the **permutation hierarchy** inductively by

$$
\mathcal{S}_1(n) := T, \qquad \mathcal{S}_{k+1}(n) := \bigl\{ \sigma \in S_{2^n} : \sigma T \sigma^{-1} \subseteq \mathcal{S}_k(n) \bigr\} \quad (k \ge 1), \qquad \mathcal{S}_\infty(n) := \bigcup_{k \ge 1} \mathcal{S}_k(n).
$$

Problem `PC-90411` asks whether, for every fixed integer degree bound $`d \ge 2`$ (and in particular $`d = 2`$), there exists a deterministic $`\operatorname{poly}(n)`$-time classical algorithm (uniform in the output level) that, given degree-$`\le d`$ ANFs of both $`\pi`$ and $`\pi^{-1}`$, decides $`U_\pi \in \mathcal{C}_\infty(n)`$ and outputs $`\ell_n(U_\pi)`$.

We resolve `PC-90411` **negatively** for every fixed integer $`d \ge 3`$—even on strictly triangular controlled-linear permutations guaranteed to lie in $`\mathcal{C}_\infty(n)`$—and simultaneously establish a sharp structural and complexity dichotomy illuminating the $`d = 2`$ boundary:

1. **Theorem 1 (Negative Resolution of `PC-90411` for all fixed $`d \ge 3`$; Section 2).** There is a deterministic polynomial-time reduction mapping any 3-SAT formula $`\Phi`$ with $`m \ge 1`$ variables and $`K \ge 1`$ clauses to a strictly triangular controlled-linear bijection $`\pi_\Phi \in \mathcal{W}_n`$ on $`n = O(m + K)`$ qubits (with $`O(m + K)`$ sparse monomials in both $`\pi_\Phi`$ and $`\pi_\Phi^{-1}`$) such that:
   - $`\deg(\pi_\Phi) = \deg(\pi_\Phi^{-1}) = 3`$, and $`U_{\pi_\Phi} = S R`$ factors as the product of two $`\mathcal{C}_3(n)`$ controlled-CNOT layers ($`U_{\pi_\Phi} \in \mathcal{C}_\infty(n)`$ unconditionally);
   - With $`r := 6 + \lceil \log_2(4K) \rceil \ge 8`$:

     ```math
     \Phi \text{ is unsatisfiable} \implies \ell_n(U_{\pi_\Phi}) \le r + 2, \qquad \Phi \text{ is satisfiable} \implies \ell_n(U_{\pi_\Phi}) = r + 3.
     ```

   Consequently (**Corollary 1.1**), for every fixed $`d \ge 3`$, deciding $`\ell_n(U_\pi) \ge t`$ is **$`\mathsf{NP}`$-hard**, deciding $`\ell_n(U_\pi) \le t`$ is **$`\mathsf{coNP}`$-hard**, computing $`\ell_n(U_\pi)`$ from degree-$`\le d`$ ANFs of $`(\pi, \pi^{-1})`$ is both **$`\mathsf{NP}`$-hard and $`\mathsf{coNP}`$-hard** (ruling out any $`\operatorname{poly}(n)`$ algorithm unless $`\mathsf{P} = \mathsf{NP}`$), and under the Exponential Time Hypothesis (ETH) with the Sparsification Lemma requires **$`2^{\Omega(n)}`$ time**.

2. **Theorem 2 (Exact Permutation Reduction & Sylow-Triangularization Algorithm; Section 3).** For every $`n \ge 1`$, $`k \ge 1`$, and $`\pi \in S_{2^n}`$,

   ```math
   U_\pi \in \mathcal{C}_k(n) \implies \pi \in \mathcal{S}_k(n) \implies U_\pi \in \mathcal{C}_{k + n - 1}(n),
   ```

   so $`U_\pi \in \mathcal{C}_\infty(n) \iff \pi \in \mathcal{S}_\infty(n)`$. Moreover, the subgroup $`G_1(\pi) := \langle T, \pi T \pi^{-1} \rangle \le S_{2^n}`$ is a $`2`$-group if and only if there exist $`A, C \in \mathrm{GL}(n, 2)`$ such that $`A \circ \pi \circ C \in \mathcal{W}_n`$. This condition is always sufficient for $`U_\pi \in \mathcal{C}_\infty(n)`$, necessary for $`U_\pi \in \mathcal{C}_3(n)`$ (and matches all $`2/4`$ classes at $`n = 3`$ and $`5/302`$ classes at $`n = 4`$ in $`\mathcal{C}_\infty(n)`$), and for every fixed $`d \ge 2`$ is decidable (with explicit witness $`A, C`$) in deterministic **$`O(n^{d+3})`$** time via Confluent Greedy Flag-Extraction.

3. **Theorem 3 (Exact Closed-Form Level Formula for General $`d = 2`$ & Fixed-Level $`\operatorname{poly}(n)`$ Decision; Section 4).** For *every* bijection $`\pi`$ with $`\deg(\pi) \le 2`$ and $`\deg(\pi^{-1}) \le 2`$ (with no invertibility assumption on the degree-$`1`$ part of $`\pi`$), let $`B_a, N_b \in \mathbb{F}_2^{n \times n}`$ be the linear polarization matrices of the homogeneous quadratic parts of $`\pi`$ and $`\pi^{-1}`$, and set $`M_1(a) := B_a`$, $`M_{j+1}(a; b_1, \dots, b_j) := M_j N_{b_j} M_j`$. Then for every $`k \ge 3`$,

   ```math
   U_\pi \in \mathcal{C}_k(n) \iff \pi \in \mathcal{S}_k(n) \iff \forall a, b_1, \dots, b_{k-2} \in \mathbb{F}_2^n,\quad M_{k-2}(a; b_1, \dots, b_{k-3})\, N_{b_{k-2}} = 0.
   ```

   Hence for every fixed constant $`k \ge 3`$, deciding $`U_\pi \in \mathcal{C}_k(n)`$ at $`d = 2`$ runs in deterministic polynomial time $`O(n^{2^{k-3} + k + 1})`$—in particular **$`O(n^7)`$** for $`\mathcal{C}_4(n)`$ (**Corollary 3.1**), improving exponential recursive checking to $`\operatorname{poly}(n)`$.

4. **Theorem 4 (Sharp Controlled-Affine Phase Transition $`d = 2`$ vs $`d = 3`$, and Breakdown of Multilinear Collapse for General $`d = 2`$; Section 5).**
   - *(a) Tractability of controlled-affine $`d = 2`$:* For *every* controlled-affine quadratic bijection $`\pi(c, y) = (c, (M_0 + \sum_{i=1}^m c_i A_i) y + q(c))`$ with quadratic inverse $`\pi^{-1}(c, y) = (c, (M_0^{-1} + \sum_{i=1}^m c_i B_i) y + r(c))`$ (even when the matrices $`A_i`$ do not commute, which occurs already in $`\mathrm{UT}(5, 2)`$ and $`\mathrm{GL}(4, 2)`$), the normalized operators $`C_i := \tilde{A}_i + \tilde{B}_i = \tilde{A}_i \tilde{B}_i`$ are central in $`\langle \tilde{A}_j, \tilde{B}_j \rangle`$. Via Frobenius collapse in characteristic $`2`$, both membership $`U_\pi \in \mathcal{C}_\infty(n)`$ and exact level $`\ell_n(U_\pi)`$ (bounded by $`\lceil \log_2(s+1) \rceil + 3`$ when finite) are computable in deterministic **$`O(n^4 \log n)`$** time. Contrasted with Theorem 1, controlled-affine permutations exhibit an abrupt complexity phase transition from $`O(n^4 \log n)`$ at $`d = 2`$ to $`\mathsf{NP}`$-hard / $`\mathsf{coNP}`$-hard (and $`2^{\Omega(n)}`$ under ETH) at $`d = 3`$.
   - *(b) Non-controlled-affine generating-function $`(2, 2)`$ family:* For every $`L \ge 2`$, the strictly triangular $`(2, 2)`$-bijection $`\pi_{\mathrm{GF}}^{(L)} \in \mathcal{W}_{3L+1}`$ defined over $`\mathbb{F}_2[Z]/(Z^L)`$ by $`t' = t`$, $`P' = (1 + tZ) P`$, $`V' = (1 + tZ) V`$, $`C' = (1 + tZ^2)^{-1} C + PV`$ has $`\deg(\pi_{\mathrm{GF}}^{(L)}) = \deg((\pi_{\mathrm{GF}}^{(L)})^{-1}) = 2`$. At $`L = 4`$ ($`n = 13`$), every single-basis product $`B_{e_i} N_{e_p} B_{e_i} N_{e_q}`$ vanishes identically (so every single-qubit Pauli conjugate $`U_\pi X_i U_\pi^\dagger \in \mathcal{C}_3(13)`$), yet $`\ell_{13}(U_{\pi_{\mathrm{GF}}^{(4)}}) = 5`$ solely because of the quadratic cross-term $`(B_{e_t} N_{e_t} B_{e_{P_0}} + B_{e_{P_0}} N_{e_t} B_{e_t}) N_{e_t} \ne 0`$. This demonstrates that general $`(2, 2)`$-permutations escape controlled-affine multilinear collapse and isolates the exact algebraic frontier for the residual $`d = 2`$ uniform-level subcase.

All theorems, lemmas, explicit SAT/UNSAT reductions (up to $`n = 1610`$ qubits), exact unitary-oracle cross-checks, and $`d = 2`$ constructions are independently verified by the pure-stdlib Python 3 script `verify_all.py`.

---

## 2. Proof of Theorem 1 (Hardness for Every Fixed $`d \ge 3`$)

### 2.1 Symplectic Factorization of Two-Layer Controlled-CNOT Permutations

Consider $`n = C + s`$ qubits partitioned into a control register $`c = (c_0, x_1, \dots, x_q) \in \mathbb{F}_2^C`$ ($`C = 1 + q`$) and a target register $`y \in \mathbb{F}_2^s`$. Let $`N_1 \in \mathbb{F}_2^{s \times s}`$ satisfy $`N_1^2 = 0`$, and let $`E_1, \dots, E_q \in \mathbb{F}_2^{s \times s}`$ satisfy $`E_i E_j = 0`$ for all $`i, j \in \{1, \dots, q\}`$. Define $`N_2(x) := \sum_{i=1}^q x_i E_i`$ (so $`N_2(x) N_2(x') = 0`$ for all $`x, x' \in \mathbb{F}_2^q`$), and define the two controlled-CNOT permutation unitaries

$$
R |c_0, x, y\rangle := |c_0, x,\; (I + c_0 N_1) y\rangle, \qquad S |c_0, x, y\rangle := |c_0, x,\; (I + N_2(x)) y\rangle.
$$

Because $`N_1^2 = 0`$ and $`N_2(x)^2 = 0`$, both $`R`$ and $`S`$ are involutions ($`R^2 = S^2 = I`$). Let $`U_\pi := S R`$, whose underlying permutation and inverse are

$$
\pi(c_0, x, y) = \bigl(c_0,\; x,\; (I + c_0 N_1 + N_2(x) + c_0 N_2(x) N_1) y\bigr),
$$

$$
\pi^{-1}(c_0, x, y) = \bigl(c_0,\; x,\; (I + c_0 N_1 + N_2(x) + c_0 N_1 N_2(x)) y\bigr).
$$

Clearly $`\deg(\pi) \le 3`$ and $`\deg(\pi^{-1}) \le 3`$, with equality whenever $`N_2(x) N_1 \ne 0`$ and $`N_1 N_2(x) \ne 0`$.

For any Clifford gate $`U \in \mathcal{C}_2(n)`$, let $`F(U) \in \mathrm{Sp}(2n, \mathbb{F}_2)`$ denote its symplectic matrix acting on column exponent vectors in the block Pauli basis $`(X_c;\; X_y, Z_y;\; Z_c)`$ of dimensions $`(C;\; 2s;\; C)`$ (so $`U P_v U^\dagger \propto P_{F(U) v}`$). Let $`\mathcal{I}_{3,1} \subset \mathbb{F}_2^{2n \times 2n}`$ denote the subspace of matrices supported strictly in the lower-left $`(3, 1)`$ block (rows $`Z_c`$, columns $`X_c`$).

**Lemma 1 (Exact Symplectic Factorization and Clifford-Conjugation Invariant).**
1. *(Controlled-CNOT Pauli Conjugation).* Let $`V |c, y\rangle = |c, (I + \sum_{i=0}^q c_i M_i) y\rangle`$ be any controlled-CNOT involution with $`M_i M_j = 0`$ for all $`0 \le i, j \le q`$. Then $`V \in \mathcal{C}_3(n)`$, and for every Pauli $`P = X_c^a Z_c^\alpha X_y^u Z_y^v \in \mathcal{P}_n`$ ($`a, \alpha \in \mathbb{F}_2^C`$; $`u, v \in \mathbb{F}_2^s`$), the Clifford gate $`V P V^\dagger \in \mathcal{C}_2(n)`$ has exact symplectic matrix $`F(V P V^\dagger) = I_{2n} + \widehat{M}(a, u, v)`$, where

   ```math
   \widehat{M}(a, u, v) := \begin{pmatrix} 0 & 0 & 0 \\ L(u, v) & A(a) & 0 \\ 0 & R(u, v) & 0 \end{pmatrix}, \qquad A(a) := \begin{pmatrix} M(a) & 0 \\ 0 & M(a)^T \end{pmatrix},
   ```

   $`M(a) := \sum_{i=0}^q a_i M_i`$, column $`i`$ of $`L(u, v) \in \mathbb{F}_2^{2s \times C}`$ is $`\binom{M_i u}{M_i^T v}`$, and row $`i`$ of $`R(u, v) \in \mathbb{F}_2^{C \times 2s}`$ is $`(v^T M_i,\; u^T M_i^T)`$. Moreover, for *any* two Paulis $`P, P' \in \mathcal{P}_n`$,

   ```math
   \widehat{M}(a, u, v) \cdot \widehat{M}(a', u', v') = 0 \qquad \text{(identically as } 2n \times 2n \text{ matrices)}.
   ```

2. *(Iterative Conjugation Invariant).* For any sequence of Paulis $`P_1, P_2, \dots \in \mathcal{P}_n`$, define recursively $`U_0 := U_\pi = S R`$ and $`U_j := U_{j-1} P_j U_{j-1}^\dagger`$ ($`j \ge 1`$). Setting

   ```math
   C_1 := R P_1 R^\dagger \in \mathcal{C}_2(n), \qquad Q_m := S^\dagger P_{m+1} S \in \mathcal{C}_2(n) \quad (m \ge 1), \qquad C_{m+1} := C_m Q_m C_m^\dagger \in \mathcal{C}_2(n),
   ```

   we have $`U_j = S C_j S^\dagger`$ for every $`j \ge 1`$. Writing $`F(C_1) = I + \widehat{P}`$ and $`F(Q_m) = I + \widehat{Q}_m`$ via Part 1 (with $`M^{(R)} = (N_1, 0, \dots, 0)`$ and $`M^{(S)} = (0, E_1, \dots, E_q)`$), the matrices satisfy $`\widehat{P}^2 = 0`$ and $`\widehat{Q}_a \widehat{Q}_b = 0`$ for all $`a, b \ge 1`$, and $`F(C_j)`$ obeys the exact recurrence

   ```math
   W_1 := I + \widehat{P}, \qquad W_{j+1} := W_j (I + \widehat{Q}_j) W_j \qquad \bigl(F(C_j) = W_j \text{ and } W_j^2 = I\bigr).
   ```

3. *(Criterion for $`U_j \in \mathcal{C}_2(n)`$).* For $`j \ge 2`$, define $`V_j := Q_{j-1}^\dagger C_j \in \mathcal{C}_2(n)`$ and $`K_j := F(V_j) = (I + \widehat{Q}_{j-1}) W_j`$. If $`K_j \equiv I \pmod{\mathcal{I}_{3,1}}`$, then $`U_j \in \mathcal{C}_2(n)`$.
4. *(Collapse when $`a_0 = 0`$).* If the $`X_{c_0}`$-exponent $`a_0`$ of $`P_1`$ equals $`0`$, then $`K_3 \equiv I \pmod{\mathcal{I}_{3,1}}`$, hence $`U_3 \in \mathcal{C}_2(n)`$ and therefore $`U_j \in \mathcal{C}_2(n)`$ for all $`j \ge 3`$.

*Proof.*
(1) Directly evaluating $`V = V^\dagger`$ on single-qubit Pauli factors on $`|c, y\rangle`$ using $`M_i M_j = 0`$ yields:
- $`V Z_{c_i} V^\dagger = Z_{c_i}`$;
- $`V X_{c_i} V^\dagger |c, y\rangle = |c \oplus e_i,\, (I + M(c) + M_i)(I + M(c)) y\rangle = |c \oplus e_i,\, (I + M_i) y\rangle = X_{c_i} \cdot \mathrm{CNOT}(M_i) |c, y\rangle`$;
- $`V X_y^u V^\dagger |c, y\rangle = |c,\, y \oplus (I + M(c)) u\rangle = X_y^u \prod_{i=0}^q \mathrm{CNOT}(c_i \to M_i u) |c, y\rangle`$;
- $`V Z_y^v V^\dagger |c, y\rangle = (-1)^{v^T (I + M(c)) y} |c, y\rangle = Z_y^v \prod_{i=0}^q \mathrm{CZ}(c_i, M_i^T v) |c, y\rangle`$.

Each factor lies in $`\mathcal{C}_2(n)`$, so $`V P V^\dagger \in \mathcal{C}_2(n)`$ (hence $`V \in \mathcal{C}_3(n)`$). The symplectic matrix of $`\mathrm{CNOT}(M(a))`$ is $`\operatorname{diag}(I_C, I_{2s} + A(a), I_C)`$, and because $`v^T M_i M_j u = 0`$, the gates $`\prod_i \mathrm{CNOT}(c_i \to M_i u)`$ and $`\prod_i \mathrm{CZ}(c_i, M_i^T v)`$ commute with combined symplectic matrix $`\begin{pmatrix} I_C & 0 & 0 \\ L(u, v) & I_{2s} & 0 \\ 0 & R(u, v) & I_C \end{pmatrix}`$. Multiplying these two symplectic matrices gives $`I + \widehat{M}(a, u, v)`$ since $`A(a) L(u, v) = 0`$ and $`R(u, v) A(a) = 0`$. Finally, for any $`(a, u, v)`$ and $`(a', u', v')`$, every block of $`\widehat{M}(a, u, v) \widehat{M}(a', u', v')`$ vanishes:

$$
A(a) A(a') = \begin{pmatrix} M(a) M(a') & 0 \\ 0 & (M(a') M(a))^T \end{pmatrix} = 0, \qquad A(a) L(u', v') = 0, \qquad R(u, v) A(a') = 0,
$$

$$
(R(u, v) L(u', v'))_{i, j} = v^T M_i M_j u' + u^T (M_j M_i)^T v' = 0.
$$

(2) Base case $`j = 1`$: $`U_1 = (S R) P_1 (R^\dagger S^\dagger) = S (R P_1 R^\dagger) S^\dagger = S C_1 S^\dagger`$. Induction $`j \to j + 1`$:

$$
U_{j+1} = (S C_j S^\dagger) P_{j+1} (S C_j^\dagger S^\dagger) = S C_j (S^\dagger P_{j+1} S) C_j^\dagger S^\dagger = S (C_j Q_j C_j^\dagger) S^\dagger = S C_{j+1} S^\dagger.
$$

Since $`C_1^2 \propto I`$ and $`Q_m^2 \propto I`$, by induction $`C_j^2 \propto I`$ (so $`W_j^{-1} = W_j`$), and $`F(C_{j+1}) = F(C_j) F(Q_j) F(C_j)^{-1} = W_j (I + \widehat{Q}_j) W_j`$.

(3) If $`K_j = F(V_j) = \begin{pmatrix} I_C & 0 & 0 \\ 0 & I_{2s} & 0 \\ \Delta T & 0 & I_C \end{pmatrix}`$ for some symmetric $`\Delta T \in \mathbb{F}_2^{C \times C}`$, then $`V_j`$ acts on Pauli generators as a diagonal Clifford gate $`D_{\Delta T}(c)`$ supported solely on the control register $`c`$ (a product of $`S_i`$ and $`\mathrm{CZ}_{i,j}`$ gates on $`c`$), up to a Pauli $`P_{\mathrm{err}} \in \mathcal{P}_n`$ and global phase: $`V_j \propto D_{\Delta T}(c) P_{\mathrm{err}}`$. Because $`S`$ leaves $`c`$ unchanged in the computational basis and $`D_{\Delta T}(c)`$ is diagonal depending only on $`c`$, $`S D_{\Delta T}(c) S^\dagger = D_{\Delta T}(c) \in \mathcal{C}_2(n)`$. Moreover $`S P_{\mathrm{err}} S^\dagger \in \mathcal{C}_2(n)`$ (since $`S \in \mathcal{C}_3(n)`$) and $`S Q_{j-1} S^\dagger = P_j \in \mathcal{P}_n \subset \mathcal{C}_2(n)`$. Therefore

$$
U_j = S C_j S^\dagger = S (Q_{j-1} V_j) S^\dagger \propto P_j \cdot D_{\Delta T}(c) \cdot (S P_{\mathrm{err}} S^\dagger) \in \mathcal{C}_2(n).
$$

(4) When $`a_0 = 0`$, the $`(2, 2)`$-block $`A_P`$ of $`\widehat{P}`$ vanishes. Thus $`\widehat{P} \widehat{Q}_1 \widehat{P}`$ has $`(2,2)`$-block $`0`$, $`(2,1)`$-block $`0`$, $`(3,2)`$-block $`0`$, so $`\widehat{P} \widehat{Q}_1 \widehat{P} \in \mathcal{I}_{3,1}`$. Hence $`W_2 = (I + \widehat{P})(I + \widehat{Q}_1)(I + \widehat{P}) = I + \widehat{U}_2`$ where $`\widehat{U}_2`$ has $`(2,2)`$-block $`A_{Q_1}`$, $`(2,1)`$-block $`L_{Q_1} + A_{Q_1} L_P`$, and $`(3,2)`$-block $`R_{Q_1} + R_P A_{Q_1}`$. Since $`A_{Q_1} A_{Q_2} = 0`$, $`A_{Q_1} L_{Q_2} = 0`$, $`R_{Q_1} A_{Q_2} = 0`$, $`A_{Q_2} A_{Q_1} = 0`$, $`A_{Q_2} L_{Q_1} = 0`$, and $`R_{Q_2} A_{Q_1} = 0`$, both $`\widehat{U}_2 \widehat{Q}_2 \in \mathcal{I}_{3,1}`$ and $`\widehat{Q}_2 \widehat{U}_2 \in \mathcal{I}_{3,1}`$, and $`\widehat{U}_2 \widehat{Q}_2 \widehat{U}_2 = 0`$ (as $`\mathcal{I}_{3,1} \cdot \widehat{U}_2 = 0`$). Consequently

$$
W_3 = (I + \widehat{U}_2)(I + \widehat{Q}_2)(I + \widehat{U}_2) = I + \widehat{Q}_2 + \widehat{U}_2 \widehat{Q}_2 + \widehat{Q}_2 \widehat{U}_2 \equiv I + \widehat{Q}_2 \pmod{\mathcal{I}_{3,1}},
$$

so $`K_3 = (I + \widehat{Q}_2) W_3 \equiv (I + \widehat{Q}_2)^2 = I \pmod{\mathcal{I}_{3,1}}`$ (using $`\widehat{Q}_2 \mathcal{I}_{3,1} = 0`$). By Part 3, $`U_3 \in \mathcal{C}_2(n)`$, and hence $`U_j \in \mathcal{C}_1(n) \subset \mathcal{C}_2(n)`$ for all $`j \ge 4`$. $`\square`$

---

### 2.2 Two Algebraic Lemmas in the Non-Commutative Quotient Algebra

Let $`\mathcal{A}`$ be the associative unital $`\mathbb{F}_2`$-algebra generated by non-commuting indeterminates $`P, Q_1, Q_2, \dots`$ subject to the relations

$$
P^2 = 0, \qquad Q_a Q_b = 0 \quad (\forall a, b \ge 1).
$$

Every element of $`\mathcal{A}`$ is a unique $`\mathbb{F}_2`$-linear combination of **alternating words** in $`\{P\}`$ and $`\{Q_1, Q_2, \dots\}`$. Define $`W_1 := I + P`$ and $`W_{j+1} := W_j (I + Q_j) W_j`$ for $`j \ge 1`$, and set $`K_j := (I + Q_{j-1}) W_j`$ ($`j \ge 2`$). Also define the palindromic $`PP`$-words $`A_1 := P`$ and $`A_{j+1} := A_j Q_j A_j`$ ($`j \ge 1`$), so $`\operatorname{len}(A_j) = 2^j - 1`$, and define

$$
D_j := Q_{j-1} A_{j-2} Q_{j-2} + Q_{j-2} A_{j-2} Q_{j-1} \qquad (j \ge 3),
$$

whose two words each have length $`2^{j-2} + 1`$.

**Lemma 2 (Minimum-Length Lemma).** Write $`U_j := W_j - I \in \mathcal{A}`$ and decompose $`U_j = U_j^{PP} + U_j^{PQ} + U_j^{QP} + U_j^{QQ}`$ according to the starting and ending letter type ($`P`$ or $`Q`$) of each alternating word. Then for every $`j \ge 2`$:
1. Every nonzero word in $`U_j^{PP}`$ has length $`\ge 2^j - 1`$, and its unique word of length $`2^j - 1`$ is $`A_j`$.
2. Every nonzero word in $`U_j^{PQ}`$ (resp. $`U_j^{QP}`$) has length $`\ge 2^{j-1}`$, and its unique word of length $`2^{j-1}`$ is $`A_{j-1} Q_{j-1}`$ (resp. $`Q_{j-1} A_{j-1}`$).
3. $`U_j^{QQ} = Q_{j-1} + \widetilde{U}_j^{QQ}`$, where for $`j = 2`$, $`\widetilde{U}_2^{QQ} = 0`$, and for every $`j \ge 3`$, every nonzero word in $`\widetilde{U}_j^{QQ}`$ has length $`\ge 2^{j-2} + 1`$, with exact length-$`(2^{j-2} + 1)`$ component $`D_j`$.

Consequently, for every $`r \ge 3`$, every nonzero word in $`K_r - I = (I + Q_{r-1}) W_r - I`$ has length $`\ge 2^{r-2} + 1`$, and its exact length-$`(2^{r-2} + 1)`$ component is $`D_r`$.

*Proof.* Since $`W_j^2 = I`$, we have $`U_{j+1} = W_j Q_j W_j = Q_j + U_j Q_j + Q_j U_j + U_j Q_j U_j`$. Using $`Q_a Q_b = 0`$, any product $`w Q_j`$ vanishes if $`w`$ ends in $`Q`$, and $`Q_j w`$ vanishes if $`w`$ starts with $`Q`$. Thus the four sectors satisfy the exact recurrences

$$
U_{j+1}^{PP} = U_j^{PP} Q_j U_j^{PP}, \qquad U_{j+1}^{PQ} = U_j^{PP} Q_j + U_j^{PP} Q_j U_j^{PQ}, \qquad U_{j+1}^{QP} = Q_j U_j^{PP} + U_j^{QP} Q_j U_j^{PP},
$$

$$
U_{j+1}^{QQ} = Q_j + U_j^{QP} Q_j + Q_j U_j^{PQ} + U_j^{QP} Q_j U_j^{PQ}.
$$

For $`j = 2`$: $`W_2 = (I + P)(I + Q_1)(I + P) = I + Q_1 + P Q_1 + Q_1 P + P Q_1 P`$, so $`U_2^{PP} = P Q_1 P = A_2`$ (len $`3`$), $`U_2^{PQ} = P Q_1 = A_1 Q_1`$ (len $`2`$), $`U_2^{QP} = Q_1 P = Q_1 A_1`$ (len $`2`$), and $`U_2^{QQ} = Q_1`$ ($`\widetilde{U}_2^{QQ} = 0`$).

Inducting $`j \to j + 1`$ ($`j \ge 2`$):
- From $`U_{j+1}^{PP} = U_j^{PP} Q_j U_j^{PP}`$, min length is $`(2^j - 1) + 1 + (2^j - 1) = 2^{j+1} - 1`$ with unique shortest word $`A_j Q_j A_j = A_{j+1}`$.
- From $`U_{j+1}^{PQ} = U_j^{PP} Q_j + U_j^{PP} Q_j U_j^{PQ}`$, $`U_j^{PP} Q_j`$ has min length $`(2^j - 1) + 1 = 2^j`$ (unique shortest $`A_j Q_j`$), while $`U_j^{PP} Q_j U_j^{PQ}`$ has min length $`(2^j - 1) + 1 + 2^{j-1} = 2^j + 2^{j-1} > 2^j`$. Symmetrically for $`U_{j+1}^{QP}`$.
- From $`U_{j+1}^{QQ} - Q_j = U_j^{QP} Q_j + Q_j U_j^{PQ} + U_j^{QP} Q_j U_j^{PQ}`$, the first two terms have min length $`2^{j-1} + 1`$ with exact shortest part $`Q_{j-1} A_{j-1} Q_j + Q_j A_{j-1} Q_{j-1} = D_{j+1}`$, while the third term has min length $`2^{j-1} + 1 + 2^{j-1} = 2^j + 1 > 2^{j-1} + 1`$.

Finally, for $`r \ge 3`$,

$$
K_r - I = (I + Q_{r-1})(I + U_r) - I = \bigl(U_r^{QQ} - Q_{r-1}\bigr) + U_r^{PP} + U_r^{PQ} + U_r^{QP} + Q_{r-1} U_r^{PP} + Q_{r-1} U_r^{PQ}.
$$

The minimum lengths of these six summands are respectively $`2^{r-2} + 1`$ (shortest part $`D_r`$), $`2^r - 1`$, $`2^{r-1}`$, $`2^{r-1}`$, $`2^r`$, and $`2^{r-1} + 1`$. Since $`r \ge 3 \implies 2^{r-2} + 1 < 2^{r-1}`$, every nonzero word in $`K_r - I`$ has length $`\ge 2^{r-2} + 1`$, and its exact length-$`(2^{r-2} + 1)`$ component is $`D_r`$. $`\square`$

**Lemma 3 (Alternating-$`Q_1`$ Lemma).** For every $`r \ge 2`$, in every nonzero alternating word $`w`$ appearing in $`W_r`$ or in $`K_r - I = (I + Q_{r-1}) W_r - I`$, let $`(Q_{i_1}, Q_{i_2}, \dots, Q_{i_t})`$ be the sequence of $`Q`$-letters occurring in $`w`$ from left to right. Then either $`i_s = 1`$ for every odd $`s`$, or $`i_s = 1`$ for every even $`s`$.

*Proof.* First observe by induction on $`r \ge 1`$ that

$$
W_r = (I + P) \prod_{m=1}^{2^{r-1}-1} \bigl((I + Q_{x_m})(I + P)\bigr), \qquad x_m := \nu_2(m) + 1,
$$

where $`\nu_2(m)`$ is the $`2`$-adic valuation of $`m`$. Indeed, for $`r = 1`$ the empty product gives $`W_1 = I + P`$; for $`r \to r + 1`$, $`W_{r+1} = W_r (I + Q_r) W_r`$ places $`Q_r`$ at the midpoint $`m = 2^{r-1}`$ (where $`\nu_2(2^{r-1}) + 1 = r`$) and duplicates $`x_k = \nu_2(k) + 1 = \nu_2(2^{r-1} + k) + 1`$ for $`1 \le k < 2^{r-1}`$.

Expanding $`W_r`$ by selecting the subset $`J = \{m_1 < m_2 < \dots < m_t\} \subseteq \{1, \dots, 2^{r-1} - 1\}`$ of $`Q`$-factors yields the term

$$
(I + P)^{m_1}\, Q_{x_{m_1}}\, (I + P)^{m_2 - m_1}\, Q_{x_{m_2}} \cdots Q_{x_{m_{t-1}}}\, (I + P)^{m_t - m_{t-1}}\, Q_{x_{m_t}}\, (I + P)^{2^{r-1} - m_t}.
$$

Since $`(I + P)^2 = I + P^2 = I`$, we have $`(I + P)^d = I`$ whenever $`d`$ is even and $`(I + P)^d = I + P`$ whenever $`d`$ is odd. If $`m_{s+1} - m_s`$ is even for any $`1 \le s < t`$, then $`(I + P)^{m_{s+1} - m_s} = I`$, producing $`Q_{x_{m_s}} Q_{x_{m_{s+1}}} = 0`$. Therefore every nonzero term of $`W_r`$ has indices $`m_1, m_2, \dots, m_t`$ strictly alternating in parity. Because $`x_m = \nu_2(m) + 1 = 1`$ for every odd $`m`$, every second $`Q`$-letter of every nonzero word in $`W_r`$ equals $`Q_1`$.

For $`K_r - I = (I + Q_{r-1}) W_r - I = (W_r - I - Q_{r-1}) + Q_{r-1} (W_r - I)`$, every word from $`W_r - I - Q_{r-1}`$ already satisfies the claim. In $`Q_{r-1}(W_r - I)`$, a term of $`W_r - I`$ with selected subset $`J = \{m_1 < \dots < m_t\}`$ can yield a nonzero product with $`Q_{r-1}`$ only if its leading factor $`(I + P)^{m_1}`$ contains $`P`$, which forces $`m_1`$ to be **odd**! Hence $`x_{m_1} = 1`$, $`x_{m_3} = 1`$, $`x_{m_5} = 1, \dots`$, so in $`Q_{r-1} P Q_{x_{m_1}} P Q_{x_{m_2}} P Q_{x_{m_3}} \cdots`$ the $`Q`$-letter sequence is $`(Q_{r-1}, Q_1, Q_{x_{m_2}}, Q_1, \dots)`$, where every even-indexed $`Q`$-letter equals $`Q_1`$. $`\square`$

---

### 2.3 Homogeneous Linear Clause ABP and Parity-Balanced 3-Super-Block DAG

Let $`\Phi(x_1, \dots, x_m) = \bigwedge_{j=1}^K C_j(x)`$ be any 3-SAT formula with $`m \ge 1`$ variables and $`K \ge 1`$ clauses. Introduce $`q := m + 4`$ control variables

$$
x = (x_1, \dots, x_m,\; x_{\mathrm{one}},\; x_{\mathrm{pass}},\; x_{\mathrm{start}},\; x_{\mathrm{end}}) \in \mathbb{F}_2^{m+4}
$$

together with the single bit $`c_0 \in \mathbb{F}_2`$ (so $`C = m + 5`$).

**Step 1 (Homogeneous Linear Clause ABP).** For each clause $`C_j = \ell_{j,1} \vee \ell_{j,2} \vee \ell_{j,3}`$, represent each negated literal $`\bar{\ell}_{j,u}`$ ($`u \in \{1, 2, 3\}`$) by a homogeneous linear form in $`(x_1, \dots, x_m, x_{\mathrm{one}})`$:

$$
h(\bar{\ell}) := \begin{cases} x_{\mathrm{one}} \oplus x_i & \text{if } \ell = x_i, \\ x_i & \text{if } \ell = \neg x_i. \end{cases}
$$

Set $`a = h(\bar{\ell}_{j,1})`$, $`b = h(\bar{\ell}_{j,2})`$, $`c = h(\bar{\ell}_{j,3})`$, and define the 4-matrix width-$`\le 2`$ product

$$
M_j(x) := \begin{pmatrix} x_{\mathrm{one}} & c \end{pmatrix} \begin{pmatrix} x_{\mathrm{one}} & 0 \\ 0 & b \end{pmatrix} \begin{pmatrix} x_{\mathrm{one}} & 0 \\ 0 & a \end{pmatrix} \begin{pmatrix} x_{\mathrm{one}} \\ x_{\mathrm{one}} \end{pmatrix} = x_{\mathrm{one}}^4 \oplus a b c x_{\mathrm{one}} = x_{\mathrm{one}}(1 \oplus a b c).
$$

Over $`\mathbb{F}_2`$:
- If $`x_{\mathrm{one}} = 0`$, then $`M_j(x) = 0`$.
- If $`x_{\mathrm{one}} = 1`$, then $`a, b, c`$ evaluate to $`\bar{\ell}_{j,1}, \bar{\ell}_{j,2}, \bar{\ell}_{j,3}`$, so $`M_j(x) = 1 \oplus \bar{\ell}_{j,1} \bar{\ell}_{j,2} \bar{\ell}_{j,3} = C_j(x_1, \dots, x_m)`$ (holding even if literals are repeated or contradictory, since $`z^2 = z`$ and $`z(1 \oplus z) = 0`$ over $`\mathbb{F}_2`$).

Concatenating $`M_K(x) \cdots M_1(x)`$ gives a $`Q`$-depth-$`4K`$, width-$`\le 2`$ homogeneous linear matrix chain whose product is $`x_{\mathrm{one}} \Phi(x_1, \dots, x_m)`$.

**Step 2 (Layered Parity-Balanced 3-Super-Block DAG).** Define

$$
r := 6 + \lceil \log_2(4K) \rceil \ge 8, \qquad L_\Phi := 2^{r-6} \ge 4K, \qquad Q_0 := 4 L_\Phi = 2^{r-4} \ge 16.
$$

Pad the $`4K`$-matrix chain for $`\Phi`$ with $`L_\Phi - 4K`$ scalar $`1 \times 1`$ matrices $`(x_{\mathrm{one}})`$ to obtain $`L_\Phi`$ homogeneous linear matrices $`T_1(x), \dots, T_{L_\Phi}(x)`$ of dimensions $`w_u \times w_{u-1}`$ ($`w_0 = w_{L_\Phi} = 1`$, $`w_u \in \{1, 2\}`$) satisfying

$$
T_{L_\Phi}(x) \cdots T_1(x) = \bigl( x_{\mathrm{one}} \Phi(x_1, \dots, x_m) \bigr).
$$

Construct a layered DAG on $`2^{r-1} + 2 = 8 Q_0 + 2`$ target layers indexed $`0, 1, \dots, 8 Q_0 + 1`$, with:
- **$`4 Q_0 + 1 = 2^{r-2} + 1`$ $`Q`$-edges** $`Q^{(t)}(x)`$ ($`t = 0, 1, \dots, 4 Q_0`$) mapping even layer $`2t \to`$ odd layer $`2t + 1`$, forming the block matrix $`N_2(x) = \sum_{i=1}^q x_i E_i`$ (so $`E_i E_j = 0`$ for all $`i, j`$ because every edge maps an even layer to an odd layer);
- **$`4 Q_0 = 2^{r-2}`$ $`P`$-edges** mapping odd layer $`2t + 1 \to`$ even layer $`2t + 2`$ via the identity $`I_{w_{2t+1}}`$ ($`t = 0, 1, \dots, 4 Q_0 - 1`$), forming the constant matrix $`N_1`$ (so $`N_1^2 = 0`$ because every edge maps an odd layer to an even layer).

Assign the $`4 Q_0 + 1`$ $`Q`$-edge matrices $`Q^{(t)}(x)`$ as follows:
- **Start edge ($`t = 0`$):** $`Q^{(0)}(x) := (x_{\mathrm{start}})`$ ($`1 \times 1`$).
- **Three super-blocks ($`q \in \{0, 1, 2\}`$, occupying $`t \in [q Q_0 + 1,\, (q+1) Q_0]`$):**
  - *Sub-block A* (first $`2 L_\Phi`$ $`Q`$-edges, $`t = q Q_0 + 2u - 1`$ and $`t = q Q_0 + 2u`$ for $`u = 1, \dots, L_\Phi`$):

    ```math
    Q^{(q Q_0 + 2u - 1)}(x) := T_u(x) \quad (w_{u-1} \to w_u), \qquad Q^{(q Q_0 + 2u)}(x) := x_{\mathrm{pass}} I_{w_u} \quad (w_u \to w_u).
    ```

  - *Sub-block B* (second $`2 L_\Phi`$ $`Q`$-edges, $`t = q Q_0 + 2 L_\Phi + 2u - 1`$ and $`t = q Q_0 + 2 L_\Phi + 2u`$ for $`u = 1, \dots, L_\Phi`$):

    ```math
    Q^{(q Q_0 + 2 L_\Phi + 2u - 1)}(x) := x_{\mathrm{pass}} I_{w_{u-1}} \quad (w_{u-1} \to w_{u-1}), \qquad Q^{(q Q_0 + 2 L_\Phi + 2u)}(x) := T_u(x) \quad (w_{u-1} \to w_u).
    ```

- **Tail pass-through ($`t \in [3 Q_0 + 1,\, 4 Q_0 - 1]`$):** $`Q^{(t)}(x) := (x_{\mathrm{pass}})`$ ($`1 \times 1`$).
- **End edge ($`t = 4 Q_0`$):** $`Q^{(4 Q_0)}(x) := (x_{\mathrm{end}})`$ ($`1 \times 1`$).

Notice that both $`Q_0 = 4 L_\Phi`$ and $`2 L_\Phi`$ are even, so in every super-block $`q \in \{0, 1, 2\}`$:
- Every $`T_u(x)`$ in Sub-block A sits at an **odd** global $`Q`$-edge index $`t`$, while every $`x_{\mathrm{pass}} I`$ in Sub-block A sits at an **even** global $`Q`$-edge index $`t`$;
- Every $`T_u(x)`$ in Sub-block B sits at an **even** global $`Q`$-edge index $`t`$, while every $`x_{\mathrm{pass}} I`$ in Sub-block B sits at an **odd** global $`Q`$-edge index $`t`$.

Since every layer has width $`\in \{1, 2\}`$ and $`L_\Phi < 8 K`$, the total target dimension is $`s \le 2(8 Q_0 + 2) = 64 L_\Phi + 4 < 512 K + 4`$, so the total qubit count is

$$
n = C + s = m + 5 + s < m + 512 K + 9 = O(m + K).
$$

Ordering the qubits as $`c_0, x_1, \dots, x_q, y_{\text{layer } 0}, y_{\text{layer } 1}, \dots, y_{\text{layer } 8 Q_0 + 1}`$, both $`N_1`$ and $`N_2(x)`$ are strictly lower triangular, so $`\pi_\Phi = S \circ R \in \mathcal{W}_n`$. Both $`\pi_\Phi`$ and $`\pi_\Phi^{-1} = R \circ S`$ have exact ANF degree $`3`$ and $`O(m + K)`$ total monomials, computable in deterministic $`O(m + K)`$ time.

---

### 2.4 Proof of the Exact Dichotomy ($`\ell_n \le r + 2`$ if UNSAT; $`\ell_n = r + 3`$ if SAT)

**Lemma 4 (Super-Block Pigeonhole & Dichotomy).** For the permutation $`\pi_\Phi = S \circ R`$ constructed in Section 2.3:
1. If $`\Phi`$ is **unsatisfiable**, then $`\ell_n(U_{\pi_\Phi}) \le r + 2`$.
2. For **every** $`\Phi`$ (satisfiable or unsatisfiable), $`\ell_n(U_{\pi_\Phi}) \le r + 3`$.
3. If $`\Phi`$ is **satisfiable**, then $`\ell_n(U_{\pi_\Phi}) \ge r + 3`$, and hence $`\ell_n(U_{\pi_\Phi}) = r + 3`$.

*Proof.* Recall that $`U_{\pi_\Phi} \in \mathcal{C}_{k}(n) \iff \forall (P_1, \dots, P_{k-2}) \in \mathcal{P}_n^{k-2},\; U_{k-2} \in \mathcal{C}_2(n)`$. Fix any sequence $`P_1, P_2, \dots \in \mathcal{P}_n`$, and let $`b^{(m)} \in \mathbb{F}_2^q`$ be the $`X_x`$-exponent of $`P_{m+1}`$ (so $`A_{Q_m} = \operatorname{diag}(N_2(b^{(m)}), N_2(b^{(m)})^T)`$).

**Block structure of alternating words.** By Lemma 1(1), every matrix $`\widehat{M}_k \in \{\widehat{P}, \widehat{Q}_1, \widehat{Q}_2, \dots\}`$ has the $`3 \times 3`$ block form $`\begin{pmatrix} 0 & 0 & 0 \\ L_k & A_k & 0 \\ 0 & R_k & 0 \end{pmatrix}`$. Multiplying $`L \ge 2`$ such matrices gives

$$
\widehat{M}_1 \widehat{M}_2 \cdots \widehat{M}_L = \begin{pmatrix} 0 & 0 & 0 \\ A_1 \cdots A_{L-1} L_L & A_1 \cdots A_L & 0 \\ R_1 A_2 \cdots A_{L-1} L_L & R_1 A_2 \cdots A_L & 0 \end{pmatrix},
$$

where:
- The $`(2, 2)`$-block $`A_1 \cdots A_L = \operatorname{diag}(M_1 \cdots M_L,\; (M_L \cdots M_1)^T)`$ sums alternating $`y`$-walks of length $`L`$;
- Column $`i`$ of the $`(2, 1)`$-block $`A_1 \cdots A_{L-1} L_L`$ is $`\binom{M_1 \cdots M_{L-1} E_i^{(L)} u^{(L)}}{(E_i^{(L)} M_{L-1} \cdots M_1)^T v^{(L)}}`$, where $`E_i^{(L)} \in \{N_1, E_1, \dots, E_q\}`$ replaces only the *last* factor $`M_L`$, leaving an **intact alternating matrix product $`M_1 \cdots M_{L-1}`$ of length $`L - 1`$**;
- Row $`i`$ of the $`(3, 2)`$-block $`R_1 A_2 \cdots A_L`$ is $`((v^{(1)})^T E_i^{(1)} M_2 \cdots M_L,\; (u^{(1)})^T (M_L \cdots M_2 E_i^{(1)})^T)`$, leaving an **intact alternating matrix product $`M_2 \cdots M_L`$ of length $`L - 1`$**;
- Entry $`(i, j)`$ of the $`(3, 1)`$-block $`R_1 A_2 \cdots A_{L-1} L_L`$ sums walks of total length $`L`$.

**(1) UNSAT Upper Bound ($`\ell_n(U_{\pi_\Phi}) \le r + 2`$).** Suppose $`\Phi \equiv 0`$, and fix arbitrary $`(P_1, \dots, P_r) \in \mathcal{P}_n^r`$. If $`a_0 = 0`$, Lemma 1(4) immediately gives $`U_r \in \mathcal{C}_2(n)`$ (since $`r \ge 8 \ge 3`$). Now assume $`a_0 = 1`$, and consider $`K_r - I = (I + \widehat{Q}_{r-1}) W_r - I`$. By Lemma 2, every nonzero word $`w = \widehat{M}_1 \cdots \widehat{M}_L`$ in $`K_r - I`$ has length $`L \ge 2^{r-2} + 1`$. Thus in its $`(2, 2)`$, $`(2, 1)`$, and $`(3, 2)`$ blocks, the intact alternating product of $`N_1`$ and $`N_2(b^{(m)})`$ matrices has length at least

$$
L - 1 \ge 2^{r-2} = 4 Q_0.
$$

Because every $`P`$-edge advances layer $`2t + 1 \to 2t + 2`$ by $`+1`$ and every $`Q`$-edge advances layer $`2t \to 2t + 1`$ by $`+1`$, any nonzero alternating product of $`\ge 4 Q_0`$ intact matrices traverses at least $`2 Q_0`$ consecutive $`Q`$-edges $`t_1, t_1 + 1, \dots, t_1 + 2 Q_0 - 1 \subseteq [0, 4 Q_0]`$ (for the $`X_y`$-block, and the exact reverse for the transpose $`Z_y`$-block). Since $`t_1 + 2 Q_0 - 1 \le 4 Q_0`$, we have $`t_1 \in [0, 2 Q_0 + 1]`$, and by pigeonhole:
- If $`t_1 \in [0, 1]`$, then $`[t_1, t_1 + 2 Q_0 - 1] \supseteq [1, Q_0]`$ (Super-block 0);
- If $`t_1 \in [2, Q_0 + 1]`$, then $`[t_1, t_1 + 2 Q_0 - 1] \supseteq [Q_0 + 1, 2 Q_0]`$ (Super-block 1);
- If $`t_1 \in [Q_0 + 2, 2 Q_0 + 1]`$, then $`[t_1, t_1 + 2 Q_0 - 1] \supseteq [2 Q_0 + 1, 3 Q_0]`$ (Super-block 2).

Thus every intact walk of length $`\ge 4 Q_0`$ completely traverses at least one entire super-block $`q \in \{0, 1, 2\}`$. By Lemma 3 (Alternating-$`Q_1`$), the single matrix $`Q_1 = N_2(b^{(1)})`$ (controlled by the fixed vector $`b^{(1)} \in \mathbb{F}_2^{m+4}`$) evaluates **either** all odd-indexed $`Q`$-edges **or** all even-indexed $`Q`$-edges along the intact walk:
- If $`Q_1`$ hits all odd $`Q`$-edges, then across Sub-block A of super-block $`q`$, the product of odd-indexed $`Q`$-edges is $`T_{L_\Phi}(b^{(1)}) \cdots T_1(b^{(1)}) = b^{(1)}_{\mathrm{one}} \Phi(b^{(1)}_1, \dots, b^{(1)}_m) = 0`$ (and the interleaved even $`Q`$-edges are all scalar multiples of $`I_{w_u}`$, which commute with $`T_u(b^{(1)})`$ and factor out as a scalar!).
- If $`Q_1`$ hits all even $`Q`$-edges, then across Sub-block B of super-block $`q`$, the product of even-indexed $`Q`$-edges is $`T_{L_\Phi}(b^{(1)}) \cdots T_1(b^{(1)}) = b^{(1)}_{\mathrm{one}} \Phi(b^{(1)}_1, \dots, b^{(1)}_m) = 0`$ (with interleaved odd scalar matrices $`x_{\mathrm{pass}} I_{w_{u-1}}`$ factoring out!).

The identical cancellation holds for the transposed $`Z_y`$-walk. Consequently, the $`(2, 2)`$, $`(2, 1)`$, and $`(3, 2)`$ blocks of every word in $`K_r - I`$ vanish identically! Hence $`K_r \equiv I \pmod{\mathcal{I}_{3,1}}`$, so by Lemma 1(3), $`U_r \in \mathcal{C}_2(n)`$ for all $`(P_1, \dots, P_r) \in \mathcal{P}_n^r`$. Therefore $`U_{\pi_\Phi} \in \mathcal{C}_{r+2}(n)`$, i.e., $`\ell_n(U_{\pi_\Phi}) \le r + 2`$.

**(2) Unconditional Upper Bound ($`\ell_n(U_{\pi_\Phi}) \le r + 3`$).** Fix arbitrary $`\Phi`$ and arbitrary $`(P_1, \dots, P_{r+1}) \in \mathcal{P}_n^{r+1}`$. If $`a_0 = 0`$, $`U_{r+1} \in \mathcal{C}_2(n)`$ by Lemma 1(4). If $`a_0 = 1`$, consider $`K_{r+1} - I = (I + \widehat{Q}_r) W_{r+1} - I`$. By Lemma 2, every word in $`K_{r+1} - I`$ has length $`L \ge 2^{(r+1)-2} + 1 = 2^{r-1} + 1`$. Since the DAG has total depth $`2^{r-1} + 1`$ edges (layers $`0 \to 1 \to \cdots \to 2^{r-1} + 1`$), *every* block of *every* word of length $`L \ge 2^{r-1} + 2`$ vanishes identically. Therefore

$$
K_{r+1} - I = D_{r+1} = \widehat{Q}_r \widehat{A}_{r-1} \widehat{Q}_{r-1} + \widehat{Q}_{r-1} \widehat{A}_{r-1} \widehat{Q}_r
$$

exactly. Every alternating walk of length $`2^{r-1} + 1`$ in the DAG must begin at layer $`0`$ (the unique qubit $`y_{\mathrm{src}}`$) and end at layer $`2^{r-1} + 1`$ (the unique qubit $`y_{\mathrm{snk}}`$), while its transpose maps $`y_{\mathrm{snk}} \to y_{\mathrm{src}}`$. Consequently, $`F(V_{r+1}) = K_{r+1} = I + D_{r+1}`$ fixes $`Z_c`$, fixes $`X_{y_j}`$ for $`j \ne \mathrm{src}`$ and $`Z_{y_j}`$ for $`j \ne \mathrm{snk}`$, and acts on the remaining Pauli generators as

$$
X_{y_{\mathrm{src}}} \mapsto X_{y_{\mathrm{src}}} X_{y_{\mathrm{snk}}}^\alpha Z_c^\gamma, \qquad Z_{y_{\mathrm{snk}}} \mapsto Z_{y_{\mathrm{snk}}} Z_{y_{\mathrm{src}}}^\alpha Z_c^\beta, \qquad X_{c_i} \mapsto X_{c_i} X_{y_{\mathrm{snk}}}^{\beta_i} Z_{y_{\mathrm{src}}}^{\gamma_i} Z_c^{\Delta T_{:, i}}
$$

for some $`\alpha \in \mathbb{F}_2`$, $`\beta, \gamma \in \mathbb{F}_2^C`$, and symmetric $`\Delta T \in \mathbb{F}_2^{C \times C}`$. This exact symplectic action is realized (up to a Pauli $`P_{\mathrm{err}} \in \mathcal{P}_n`$ and global phase) by the product of four commuting Clifford gates

$$
V_0 := \mathrm{CNOT}(y_{\mathrm{src}} \to y_{\mathrm{snk}})^\alpha \cdot \prod_{i=1}^C \mathrm{CNOT}(c_i \to y_{\mathrm{snk}})^{\beta_i} \cdot \prod_{i=1}^C \mathrm{CZ}(c_i, y_{\mathrm{src}})^{\gamma_i} \cdot D_{\Delta T}(c).
$$

Because $`S`$ leaves $`c`$ and $`y_{\mathrm{src}}`$ unchanged in the computational basis (layer $`0`$ has in-degree $`0`$) and never reads $`y_{\mathrm{snk}}`$ as a control (layer $`2^{r-1} + 1`$ has out-degree $`0`$, so $`S`$ only XORs into $`y_{\mathrm{snk}}`$), **all four factors of $`V_0`$ commute literally with $`S`$**. Thus

$$
U_{r+1} = S (Q_r V_{r+1}) S^\dagger \propto P_{r+1} \cdot (S V_0 P_{\mathrm{err}} S^\dagger) = P_{r+1} \cdot V_0 \cdot (S P_{\mathrm{err}} S^\dagger) \in \mathcal{C}_2(n).
$$

Since this holds for all $`(P_1, \dots, P_{r+1}) \in \mathcal{P}_n^{r+1}`$, $`U_{\pi_\Phi} \in \mathcal{C}_{r+3}(n)`$, so $`\ell_n(U_{\pi_\Phi}) \le r + 3`$.

**(3) SAT Lower Bound ($`\ell_n(U_{\pi_\Phi}) \ge r + 3`$).** Suppose $`\Phi(x^*) = 1`$ for some $`x^* \in \mathbb{F}_2^m`$. Set $`b^* := (x^*, x_{\mathrm{one}}=1, x_{\mathrm{pass}}=1, x_{\mathrm{start}}=0, x_{\mathrm{end}}=0) \in \mathbb{F}_2^{m+4}`$, and choose the $`r + 1`$ pure $`X`$-Paulis on the control register:

$$
P_1 := X_{c_0}, \qquad P_2 = \cdots = P_{r-1} := X_x^{b^*}, \qquad P_r := X_x^{e_{\mathrm{start}}}, \qquad P_{r+1} := X_x^{e_{\mathrm{end}}}.
$$

Because all $`u^{(m)} = v^{(m)} = 0`$, every $`L`$ and $`R`$ block vanishes identically, and $`Q_1 = \dots = Q_{r-2}`$ have $`X_y`$-block $`N_2(b^*)`$, $`Q_{r-1}`$ has $`X_y`$-block $`N_2(e_{\mathrm{start}})`$ (supported solely on layer $`0 \to 1`$), and $`Q_r`$ has $`X_y`$-block $`N_2(e_{\mathrm{end}})`$ (supported solely on layer $`2^{r-1} \to 2^{r-1} + 1`$). By Part 2, $`K_{r+1} - I = D_{r+1}`$ has $`X_y`$-block

$$
N_2(e_{\mathrm{end}}) A_{r-1}(N_1;\, N_2(b^*)) N_2(e_{\mathrm{start}}) + N_2(e_{\mathrm{start}}) A_{r-1}(N_1;\, N_2(b^*)) N_2(e_{\mathrm{end}}).
$$

The second term is $`0`$ (layer $`2^{r-1} + 1`$ has out-degree $`0`$), while the first term traverses the entire DAG from layer $`0`$ to layer $`2^{r-1} + 1`$ with scalar product

$$
1 \cdot 1^{Q_0 - 1} \cdot \bigl(1^{L_\Phi} \cdot \Phi(x^*)\bigr)^6 \cdot 1 = \Phi(x^*) = 1,
$$

yielding $`E_{\mathrm{snk}, \mathrm{src}} \ne 0`$! Because $`V_{r+1}`$ is a pure CNOT permutation on $`y`$ with $`X_y`$-matrix $`I + E_{\mathrm{snk}, \mathrm{src}}`$, it commutes with $`S`$, giving explicitly

$$
U_{r+1} = X_x^{e_{\mathrm{end}}} \cdot \mathrm{CNOT}(y_{\mathrm{src}} \to y_{\mathrm{snk}}) \in \mathcal{C}_2(n) \setminus \mathcal{C}_1(n).
$$

Hence $`U_{r+1} \notin \mathcal{P}_n = \mathcal{C}_1(n)`$, so $`U_{\pi_\Phi} \notin \mathcal{C}_{r+2}(n)`$, proving $`\ell_n(U_{\pi_\Phi}) \ge r + 3`$. Combined with Part 2, $`\ell_n(U_{\pi_\Phi}) = r + 3`$. $`\square`$

**Proof of Theorem 1 and Corollary 1.1.** Lemma 4 establishes the exact mapping $`\Phi \mapsto (\pi_\Phi, \pi_\Phi^{-1})`$ with $`\deg(\pi_\Phi) = \deg(\pi_\Phi^{-1}) = 3 \le d`$ for every fixed $`d \ge 3`$, $`\pi_\Phi \in \mathcal{W}_n`$ ($`U_{\pi_\Phi} \in \mathcal{C}_\infty(n)`$ unconditionally), $`n = O(m + K)`$ qubits, and deterministic $`O(m + K)`$ construction time. Since 3-SAT is $`\mathsf{NP}`$-complete and UNSAT is $`\mathsf{coNP}`$-complete, deciding $`\ell_n(U_\pi) \ge t`$ is $`\mathsf{NP}`$-hard, deciding $`\ell_n(U_\pi) \le t`$ is $`\mathsf{coNP}`$-hard, and computing $`\ell_n(U_\pi)`$ is both $`\mathsf{NP}`$-hard and $`\mathsf{coNP}`$-hard. Finally, by the Impagliazzo–Paturi–Zane Sparsification Lemma, under ETH 3-SAT cannot be decided in $`2^{o(m + K)}`$ time; since $`n = O(m + K)`$, any $`2^{o(n)}`$-time algorithm for computing $`\ell_n(U_\pi)`$ on degree-$`3`$ ANFs would refute ETH. $`\square`$

---

## 3. Proof of Theorem 2 (Exact Permutation Reduction & Sylow-Triangularization)

**Theorem 2(a) (Exact Permutation Reduction).** For every $`n \ge 1`$, $`k \ge 1`$, and $`\pi \in S_{2^n}`$,

$$
U_\pi \in \mathcal{C}_k(n) \implies \pi \in \mathcal{S}_k(n) \implies U_\pi \in \mathcal{C}_{k + n - 1}(n),
$$

and therefore $`U_\pi \in \mathcal{C}_\infty(n) \iff \pi \in \mathcal{S}_\infty(n)`$.

*Proof.*
*($`U_\pi \in \mathcal{C}_k(n) \implies \pi \in \mathcal{S}_k(n)`$).* We prove the stronger claim that if $`U_\sigma \Delta \in \mathcal{C}_k(n)`$ for some diagonal unitary $`\Delta`$, then $`\sigma \in \mathcal{S}_k(n)`$. For $`k = 1`$, $`U_\sigma \Delta \in \mathcal{P}_n`$ forces $`\sigma \in T = \mathcal{S}_1(n)`$. For $`k \to k + 1`$, if $`U_\sigma \Delta \in \mathcal{C}_{k+1}(n)`$, then for every $`a \in \mathbb{F}_2^n`$,

$$
(U_\sigma \Delta) X_a (\Delta^\dagger U_\sigma^\dagger) = U_\sigma (X_a \Delta') U_\sigma^\dagger = U_{\sigma X_a \sigma^{-1}} \Delta'' \in \mathcal{C}_k(n)
$$

where $`\Delta' = X_a \Delta X_a \Delta^\dagger`$ and $`\Delta'' = U_\sigma \Delta' U_\sigma^\dagger`$ are diagonal unitaries. By induction $`\sigma X_a \sigma^{-1} \in \mathcal{S}_k(n)`$ for all $`a \in \mathbb{F}_2^n`$, hence $`\sigma \in \mathcal{S}_{k+1}(n)`$.

*($`\pi \in \mathcal{S}_k(n) \implies U_\pi \in \mathcal{C}_{k + n - 1}(n)`$).* First observe by induction on $`\deg(f)`$ that for every Boolean function $`f : \mathbb{F}_2^n \to \mathbb{F}_2`$, the diagonal sign gate $`D_f := \sum_x (-1)^{f(x)} |x\rangle\langle x|`$ lies in $`\mathcal{C}_{\max(1, \deg(f))}(n) \subseteq \mathcal{C}_n(n)`$: for $`\deg(f) \le 1`$, $`D_f \in \mathcal{P}_n = \mathcal{C}_1(n)`$, and for $`\deg(f) = d \ge 2`$ and any $`P = X_a Z_b`$, $`D_f P D_f^\dagger = P \cdot D_{f(x \oplus a) \oplus f(x)}`$ where $`\deg(f(x \oplus a) \oplus f(x)) \le d - 1`$ (and left-multiplication by a Pauli preserves $`\mathcal{C}_{d-1}(n)`$).

Now prove by induction on $`k \ge 1`$ that $`\sigma \in \mathcal{S}_k(n)`$ implies $`U_\sigma D_f \in \mathcal{C}_{k + n - 1}(n)`$ for every $`f : \mathbb{F}_2^n \to \mathbb{F}_2`$. For $`k = 1`$, $`\sigma \in T \implies U_\sigma \in \mathcal{P}_n`$, and left-multiplying $`D_f \in \mathcal{C}_n(n)`$ by a Pauli gives $`U_\sigma D_f \in \mathcal{C}_n(n)`$. For $`k \to k + 1`$, take $`\sigma \in \mathcal{S}_{k+1}(n)`$, any $`f`$, and any Pauli $`P = X_a Z_b`$:

$$
(U_\sigma D_f) (X_a Z_b) (D_f U_\sigma^\dagger) \propto U_\sigma (X_a D_h) U_\sigma^\dagger = U_{\sigma X_a \sigma^{-1}} D_{h \circ \sigma^{-1}},
$$

where $`h(x) := b \cdot x \oplus f(x \oplus a) \oplus f(x)`$. Since $`\sigma X_a \sigma^{-1} \in \mathcal{S}_k(n)`$, the induction hypothesis gives $`U_{\sigma X_a \sigma^{-1}} D_{h \circ \sigma^{-1}} \in \mathcal{C}_{k + n - 1}(n)`$. Thus $`U_\sigma D_f \in \mathcal{C}_{k + n}(n)`$. Setting $`f = 0`$ yields $`U_\pi \in \mathcal{C}_{k + n - 1}(n)`$. $`\square`$

**Theorem 2(b) (Sylow-Triangularization).** For every bijection $`\pi \in S_{2^n}`$, $`G_1(\pi) := \langle T, \pi T \pi^{-1} \rangle \le S_{2^n}`$ is a $`2`$-group if and only if there exist $`A, C \in \mathrm{GL}(n, 2)`$ such that $`A \circ \pi \circ C \in \mathcal{W}_n`$. Moreover:
1. If $`G_1(\pi)`$ is a $`2`$-group, then $`U_\pi \in \mathcal{C}_\infty(n)`$.
2. If $`U_\pi \in \mathcal{C}_3(n)`$, then $`G_1(\pi)`$ is a $`2`$-group.

*Proof.*
*($`\Leftarrow`$).* If $`A \circ \pi \circ C = w \in \mathcal{W}_n`$, then $`\pi T \pi^{-1} = A^{-1} w (C^{-1} T C) w^{-1} A = A^{-1} (w T w^{-1}) A \subseteq A^{-1} \mathcal{W}_n A`$, and $`T = A^{-1} T A \subseteq A^{-1} \mathcal{W}_n A`$, so $`G_1(\pi) \le A^{-1} \mathcal{W}_n A`$ is a $`2`$-group.

*($`\Rightarrow`$).* Suppose $`G_1(\pi)`$ is a $`2`$-group. By Sylow's theorem, $`G_1(\pi) \le P`$ for some Sylow $`2`$-subgroup $`P \le S_{2^n}`$. Every Sylow $`2`$-subgroup of $`S_{2^n}`$ preserves a nested chain of imprimitivity block systems $`\mathcal{B}_0 \prec \mathcal{B}_1 \prec \cdots \prec \mathcal{B}_n`$ on $`\mathbb{F}_2^n`$, where each $`\mathcal{B}_k`$ partitions $`\mathbb{F}_2^n`$ into $`2^{n-k}`$ blocks of size $`2^k`$. Because $`T \le G_1(\pi) \le P`$, each $`\mathcal{B}_k`$ is $`T`$-invariant. If $`B \in \mathcal{B}_k`$ is the block containing $`0`$, then for every $`v \in B`$, the translate $`B + v`$ contains $`0 + v = v \in B`$, so by imprimitivity $`B + v = B`$; thus $`B = V_k`$ is a $`k`$-dimensional $`\mathbb{F}_2`$-linear subspace and $`\mathcal{B}_k`$ consists of the cosets of $`V_k`$. Choosing $`A \in \mathrm{GL}(n, 2)`$ mapping the complete linear flag $`\{0\} = V_0 \subset V_1 \subset \cdots \subset V_n = \mathbb{F}_2^n`$ to the standard flag $`U_k := \operatorname{span}\{e_{n-k+1}, \dots, e_n\}`$ gives $`A P A^{-1} = \mathcal{W}_n`$. Setting $`\tilde{\pi} := A \circ \pi`$, we have $`\tilde{\pi} T \tilde{\pi}^{-1} \subseteq \mathcal{W}_n`$, so $`T`$ preserves the pulled-back block systems $`\mathcal{B}'_k := \tilde{\pi}^{-1}(\text{cosets of } U_k)`$. By the same $`T`$-invariance argument, $`\mathcal{B}'_k`$ consists of the cosets of a $`k`$-dimensional linear subspace $`W_k`$, forming a complete linear flag $`\{0\} = W_0 \subset W_1 \subset \cdots \subset W_n = \mathbb{F}_2^n`$. Choosing $`C \in \mathrm{GL}(n, 2)`$ mapping $`U_k \mapsto W_k`$ ensures $`(A \circ \pi \circ C)`$ maps cosets of $`U_k`$ to cosets of $`U_k`$ for all $`k`$, i.e., $`A \circ \pi \circ C \in \mathcal{W}_n`$.

*(Sufficiency for $`\mathcal{C}_\infty(n)`$).* Let $`G := \mathcal{W}_n`$ (a finite $`2`$-group containing $`T`$) and define the ascending normalizer chain $`H_1 := T`$, $`H_{m+1} := N_G(H_m)`$. Since every finite $`2`$-group is nilpotent, $`H_m \lneq G \implies H_m \lneq N_G(H_m)`$, so $`H_M = G`$ for some finite $`M`$. By induction on $`m`$, $`H_m \subseteq \mathcal{S}_m(n)`$ (for $`\sigma \in N_G(H_m)`$ and $`t \in T \subseteq H_m`$, $`\sigma t \sigma^{-1} \in H_m \subseteq \mathcal{S}_m(n)`$). Hence $`\mathcal{W}_n \subseteq \mathcal{S}_\infty(n)`$, so by Theorem 2(a) $`U_w \in \mathcal{C}_\infty(n)`$, and since $`U_A, U_C \in \mathcal{C}_2(n)`$ preserve $`\mathcal{C}_\infty(n)`$, $`U_\pi \in \mathcal{C}_\infty(n)`$.

*(Necessity for $`\mathcal{C}_3(n)`$).* If $`U_\pi \in \mathcal{C}_3(n)`$, then $`\pi \in \mathcal{S}_3(n)`$, so $`\pi T \pi^{-1} \le \mathcal{S}_2(n) = \mathrm{AGL}(n, 2) = T \rtimes \mathrm{GL}(n, 2)`$. Because $`\pi T \pi^{-1}`$ is an elementary abelian $`2`$-group, its image $`E \le \mathrm{GL}(n, 2)`$ under the linear-part homomorphism is an elementary abelian $`2`$-group, and $`G_1(\pi) = \langle T, \pi T \pi^{-1} \rangle \le T \rtimes E`$ has order dividing $`2^n |E| = 2^r`$, a power of $`2`$. $`\square`$

**Theorem 2(c) (Confluent Greedy Flag-Extraction in $`O(n^{d+3})`$ Time).** For every fixed $`d \ge 2`$, given the degree-$`\le d`$ ANF of a bijection $`\pi : \mathbb{F}_2^n \to \mathbb{F}_2^n`$, one can decide whether $`\exists A, C \in \mathrm{GL}(n, 2)`$ with $`A \circ \pi \circ C \in \mathcal{W}_n`$ (and output $`(A, C)`$) in deterministic $`O(n^{d+3})`$ time.

*Proof.*
*Confluence.* Suppose $`\pi`$ maps cosets of a complete linear flag $`\{W_k\}`$ to cosets of a complete linear flag $`\{V_k\}`$. Let $`\alpha \in (\mathbb{F}_2^n)^* \setminus \{0\}`$ be *any* nonzero linear functional such that $`\alpha \cdot \pi(x) = \beta \cdot x \oplus c`$ is affine (automatically $`\beta \ne 0`$ since $`\pi`$ is bijective), and let $`H := \alpha^\perp`$, $`K := \beta^\perp`$. Then for every $`x \in \mathbb{F}_2^n`$ and every $`k`$,

$$
\pi\bigl(x + (W_k \cap K)\bigr) = \pi(x + W_k) \cap \pi(x + K) = (\pi(x) + V_k) \cap (\pi(x) + H) = \pi(x) + (V_k \cap H).
$$

Since $`\{V_k \cap H\}`$ and $`\{W_k \cap K\}`$ are complete linear flags of $`H`$ and $`K`$ independent of the coset of $`K`$, quotienting out any valid affine coordinate $`\alpha_1 \cdot \pi`$ preserves simultaneous triangularizability of the remaining $`n - 1`$ coordinates without backtracking.

*Algorithm and Complexity.* At stage $`t \in \{1, \dots, n\}`$, having extracted linearly independent $`\alpha_1, \dots, \alpha_{t-1}`$ and performed a linear change of input variables so that $`\alpha_j \cdot \pi(u) = u_j \oplus f_j(u_1, \dots, u_{j-1})`$ ($`1 \le j < t`$), we seek $`\alpha_t \in \mathbb{F}_2^n \setminus \operatorname{span}\{\alpha_1, \dots, \alpha_{t-1}\}`$ such that every monomial $`m`$ in $`\alpha_t \cdot \pi(u)`$ of degree $`|m| \ge 2`$ containing at least one variable from $`\{u_t, \dots, u_n\}`$ has coefficient $`0`$. This is a homogeneous $`\mathbb{F}_2`$-linear system of at most $`\sum_{j=2}^d \binom{n}{j} = O(n^d)`$ equations in $`n`$ unknowns, solvable by Gaussian elimination in $`O(n^{d+2})`$ time. For any solution $`\alpha_t \notin \operatorname{span}\{\alpha_1, \dots, \alpha_{t-1}\}`$, its linear part $`\beta_t \cdot u_{\ge t}`$ cannot vanish identically (otherwise the $`t`$ linearly independent output bits $`(\alpha_1 \cdot \pi, \dots, \alpha_t \cdot \pi)`$ would depend on only $`t - 1`$ input bits, contradicting bijectivity of $`\pi`$). Applying a single-pivot linear substitution on $`u_t, \dots, u_n`$ to set $`u'_t = \beta_t \cdot u_{\ge t}`$ updates the degree-$`\le d`$ ANFs in $`O(n^{d+2})`$ time. Across $`n`$ stages, the total deterministic runtime is $`O(n^{d+3})`$. $`\square`$

---

## 4. Proof of Theorem 3 (Exact Level Formula & Fixed-Level $`\operatorname{poly}(n)`$ Decision for $`d = 2`$)

**Theorem 3 (Exact Closed-Form Level Formula for General $`(2, 2)`$-Permutations).** Let $`\pi : \mathbb{F}_2^n \to \mathbb{F}_2^n`$ be any bijection with $`\deg(\pi) \le 2`$ and $`\deg(\pi^{-1}) \le 2`$. Write

$$
\pi(x) = c \oplus L x \oplus Q(x), \qquad \pi^{-1}(y) = c' \oplus K y \oplus R(y),
$$

where $`Q, R`$ are strictly square-free homogeneous quadratic maps (no assumptions on the invertibility of $`L`$ or $`K`$). Let $`B_a, N_b \in \mathbb{F}_2^{n \times n}`$ denote their linear polarization matrices:

$$
B_a z := Q(z \oplus a) \oplus Q(z) \oplus Q(a), \qquad N_b z := R(z \oplus b) \oplus R(z) \oplus R(b).
$$

Define recursively $`M_1(a) := B_a`$ and $`M_{j+1}(a; b_1, \dots, b_j) := M_j N_{b_j} M_j`$ ($`j \ge 1`$). Then for every $`k \ge 3`$:

$$
U_\pi \in \mathcal{C}_k(n) \iff \pi \in \mathcal{S}_k(n) \iff \forall a, b_1, \dots, b_{k-2} \in \mathbb{F}_2^n,\quad M_{k-2}(a; b_1, \dots, b_{k-3})\, N_{b_{k-2}} = 0.
$$

*Proof.* First compute the $`X_a`$-conjugate $`\sigma^{(1)}(y) := \pi(\pi^{-1}(y) \oplus a)`$. Since $`\pi(z \oplus a) = \pi(z) \oplus L a \oplus Q(a) \oplus B_a z`$, substituting $`z = \pi^{-1}(y) = c' \oplus K y \oplus R(y)`$ yields

$$
\sigma^{(1)}(y) = (I + B_a K) y \oplus B_a R(y) \oplus d_1
$$

for a constant $`d_1 = L a \oplus Q(a) \oplus B_a c'`$. Note that $`\sigma^{(1)} = \pi \circ X_a \circ \pi^{-1}`$ is an involution ($`(\sigma^{(1)})^2 = \mathrm{id}`$).

Next, for *any* quadratic involution of the form $`\sigma(y) = A y \oplus M R(y) \oplus d`$ and any shift $`b \in \mathbb{F}_2^n`$,

$$
\sigma(\sigma(y) \oplus b) = \sigma(\sigma(y)) \oplus A b \oplus M R(b) \oplus M N_b \sigma(y) = (I + M N_b A) y \oplus (M N_b M) R(y) \oplus d'
$$

(using $`\sigma^2(y) = y`$), which is again a quadratic involution of the exact same form with $`M \mapsto M N_b M`$! By induction on $`j \ge 1`$, the $`j`$-fold $`X`$-conjugate $`\sigma^{(j)} := (\cdots (\pi X_a \pi^{-1}) X_{b_1} (\pi X_a \pi^{-1}) \cdots)`$ has the exact form

$$
\sigma^{(j)}(y) = A_j y \oplus M_j(a; b_1, \dots, b_{j-1})\, R(y) \oplus d_j.
$$

Now track arbitrary Pauli conjugates $`U_j`$ starting from $`U_0 = U_\pi`$. For $`j = 1`$ and $`P_1 = X_a Z_v`$,

$$
U_1 = U_\pi (X_a Z_v) U_\pi^\dagger = U_{\sigma^{(1)}} D_{v^T \pi^{-1}(y)},
$$

where $`\deg(v^T \pi^{-1}(y)) \le 2`$, so $`D_{q_1} := D_{v^T \pi^{-1}(y)} \in \mathcal{C}_2(n)`$. Inductively, suppose $`U_j = U_{\sigma^{(j)}} D_{q_j}`$ with $`\deg(q_j) \le 2`$ and $`\deg(\sigma^{(j)}) \le 2`$. For any $`P_{j+1} = X_{b_j} Z_{w_j}`$,

$$
U_{j+1} = U_{\sigma^{(j)}} \bigl(D_{q_j} X_{b_j} Z_{w_j} D_{q_j}^\dagger\bigr) U_{\sigma^{(j)}}^\dagger \propto U_{\sigma^{(j)}} \bigl(X_{b_j} Z_{w'_j}\bigr) U_{\sigma^{(j)}}^\dagger = U_{\sigma^{(j+1)}} D_{q_{j+1}},
$$

because $`\deg(q_j) \le 2`$ implies $`D_{q_j(y \oplus b_j) \oplus q_j(y)} \in \mathcal{P}_n`$ (so $`D_{q_j} X_{b_j} Z_{w_j} D_{q_j}^\dagger \propto X_{b_j} Z_{w'_j}`$), and $`q_{j+1}(y) := (w'_j)^T \sigma^{(j)}(y)`$ again has degree $`\le 2`$ (as $`(\sigma^{(j)})^{-1} = \sigma^{(j)}`$ and $`\deg(\sigma^{(j)}) \le 2`$)!

Because $`D_{q_j} \in \mathcal{C}_2(n)`$ and $`\mathcal{C}_2(n)`$ is a group, for every $`j \ge 1`$ and every $`(P_1, \dots, P_j) \in \mathcal{P}_n^j`$,

$$
U_j \in \mathcal{C}_2(n) \iff U_{\sigma^{(j)}} \in \mathcal{C}_2(n) \iff \sigma^{(j)} \text{ is affine}.
$$

Since $`M_j R(y)`$ is a strictly square-free homogeneous quadratic polynomial, $`\sigma^{(j)}`$ is affine if and only if $`M_j R(y) \equiv 0`$, which holds if and only if its polarization $`(y, b_j) \mapsto M_j N_{b_j} y`$ vanishes identically, i.e., $`\forall b_j \in \mathbb{F}_2^n,\; M_j N_{b_j} = 0`$. Setting $`j = k - 2 \ge 1`$ yields the theorem. $`\square`$

**Corollary 3.1 (Fixed-Level $`\operatorname{poly}(n)`$ Decision at $`d = 2`$).** For every fixed constant $`k \ge 3`$, deciding $`U_\pi \in \mathcal{C}_k(n)`$ for general $`(2, 2)`$-permutations runs in deterministic $`O(n^{2^{k-3} + k + 1})`$ time. In particular, $`\mathcal{C}_4(n)`$ is decidable in deterministic **$`O(n^7)`$** time.

*Proof.* The matrix-valued polynomial $`F_k(a; b_1, \dots, b_{k-2}) := M_{k-2}(a; b_1, \dots, b_{k-3}) N_{b_{k-2}}`$ is multilinear in $`(b_1, \dots, b_{k-2})`$ and has degree at most $`2^{k-3}`$ in $`a`$. Over $`\mathbb{F}_2`$, a polynomial of degree $`\le D`$ in $`a \in \mathbb{F}_2^n`$ vanishes identically if and only if it vanishes on all vectors of Hamming weight $`\le D`$ (there are $`\sum_{w=1}^D \binom{n}{w} = O(n^D)`$ such vectors), and a multilinear map vanishes identically if and only if it vanishes on standard basis vectors $`b_i \in \{e_1, \dots, e_n\}`$ ($`n^{k-2}`$ tuples). Evaluating each matrix product takes $`O(n^3)`$ time, giving $`O(n^{2^{k-3} + k + 1})`$. For $`k = 4`$, $`D = 2`$: $`B_a N_{b_1} B_a N_{b_2} = 0`$ holds for all $`(a, b_1, b_2)`$ iff $`B_{e_i} N_{e_p} B_{e_i} N_{e_q} = 0`$ ($`\forall i, p, q`$) and $`(B_{e_i} N_{e_p} B_{e_j} + B_{e_j} N_{e_p} B_{e_i}) N_{e_q} = 0`$ ($`\forall i < j, p, q`$), taking $`O(n^7)`$ time. $`\square`$

---

## 5. Proof of Theorem 4 (Controlled-Affine $`d = 2`$ Phase Transition & General $`d = 2`$ Frontier)

### 5.1 Deterministic $`O(n^4 \log n)`$ Algorithm for Controlled-Affine $`(2, 2)`$-Permutations

**Theorem 4(a).** Let $`\pi : \mathbb{F}_2^{m+s} \to \mathbb{F}_2^{m+s}`$ ($`n = m + s`$) be any controlled-affine quadratic bijection with quadratic inverse:

$$
\pi(c, y) = \bigl(c,\; (M_0 + \sum_{i=1}^m c_i A_i) y \oplus q(c)\bigr), \qquad \pi^{-1}(c, y) = \bigl(c,\; (M_0^{-1} + \sum_{i=1}^m c_i B_i) y \oplus r(c)\bigr),
$$

with $`M_0 \in \mathrm{GL}(s, 2)`$ and $`\deg(q), \deg(r) \le 2`$. Then deciding $`U_\pi \in \mathcal{C}_\infty(n)`$ and computing $`\ell_n(U_\pi)`$ takes deterministic **$`O(n^4 \log n)`$** time, and whenever $`U_\pi \in \mathcal{C}_\infty(n)`$ we have $`\ell_n(U_\pi) \le \lceil \log_2(s + 1) \rceil + 3`$.

*Proof.* Checking $`\ell_n(U_\pi) \in \{1, 2\}`$ (translation / affine) directly from the ANFs takes $`O(n^3)`$ time. Otherwise $`\deg(\pi) = 2`$. Left-multiplying $`\pi`$ by the linear Clifford gate $`L_0^{-1}(c, y) = (c, M_0^{-1} y) \in \mathcal{C}_2(n)`$ preserves $`\ell_n(U_\pi)`$ and membership in $`\mathcal{C}_\infty(n)`$ (as $`\mathcal{C}_k(n)`$ is invariant under left-multiplication by $`\mathcal{C}_2(n)`$). The normalized map $`\tilde{\pi} := L_0^{-1} \circ \pi`$ and its inverse $`\tilde{\pi}^{-1} = \pi^{-1} \circ L_0`$ have the form

$$
\tilde{\pi}(c, y) = \bigl(c,\; (I + \tilde{A}(c)) y \oplus \tilde{q}(c)\bigr), \qquad \tilde{\pi}^{-1}(c, y) = \bigl(c,\; (I + \tilde{B}(c)) y \oplus r(c)\bigr),
$$

where $`\tilde{A}(c) = \sum_{i=1}^m c_i \tilde{A}_i`$ ($`\tilde{A}_i = M_0^{-1} A_i`$) and $`\tilde{B}(c) = \sum_{i=1}^m c_i \tilde{B}_i`$ ($`\tilde{B}_i = B_i M_0`$) are purely linear in $`c`$.

**Step 1 (Central-Operator Identities — valid even when $`\tilde{A}_i \tilde{A}_j \ne \tilde{A}_j \tilde{A}_i`$).** Since $`(I + \tilde{A}(c))(I + \tilde{B}(c)) = I = (I + \tilde{B}(c))(I + \tilde{A}(c))`$ for all $`c \in \mathbb{F}_2^m`$, expanding over $`\mathbb{F}_2`$ gives

$$
\tilde{A}(c) \tilde{B}(c) = \tilde{B}(c) \tilde{A}(c) = \tilde{A}(c) + \tilde{B}(c) =: C(c) = \sum_{i=1}^m c_i C_i, \qquad C_i := \tilde{A}_i + \tilde{B}_i = \tilde{A}_i \tilde{B}_i = \tilde{B}_i \tilde{A}_i.
$$

Polarizing $`\tilde{A}(u \oplus v) \tilde{B}(u \oplus v) = C(u \oplus v)`$ and $`\tilde{B}(u \oplus v) \tilde{A}(u \oplus v) = C(u \oplus v)`$ yields, for *all* $`u, v \in \mathbb{F}_2^m`$:

$$
\tilde{A}(u) \tilde{B}(v) = \tilde{A}(v) \tilde{B}(u), \qquad \tilde{B}(u) \tilde{A}(v) = \tilde{B}(v) \tilde{A}(u).
$$

From these two identities alone (without requiring $`\tilde{A}_i`$ and $`\tilde{A}_j`$ to commute!), for all $`a, b \in \mathbb{F}_2^m`$:
1. $`\tilde{A}(a) \tilde{B}(b) \tilde{A}(a) = \tilde{A}(b) \bigl(\tilde{B}(a) \tilde{A}(a)\bigr) = \tilde{A}(b) C(a)`$, and equally $`\tilde{A}(a) \bigl(\tilde{B}(b) \tilde{A}(a)\bigr) = \tilde{A}(a) \bigl(\tilde{B}(a) \tilde{A}(b)\bigr) = C(a) \tilde{A}(b)`$; thus **$`C(a)`$ commutes with $`\tilde{A}(b)`$**.
2. $`\tilde{B}(b) C(a) = \tilde{B}(b) \tilde{A}(a) \tilde{B}(a) = \tilde{B}(a) \tilde{A}(b) \tilde{B}(a) = \tilde{B}(a) \tilde{A}(a) \tilde{B}(b) = C(a) \tilde{B}(b)`$; thus **$`C(a)`$ commutes with $`\tilde{B}(b)`$**, and hence all $`C_1, \dots, C_m`$ pairwise commute and lie in the **center** of the matrix algebra $`\langle \tilde{A}_1, \dots, \tilde{A}_m, \tilde{B}_1, \dots, \tilde{B}_m \rangle`$!

**Step 2 (Frobenius Collapse of Theorem 3).** Writing $`a = (a_c, a_y)`$ and $`b = (b_c, b_y)`$, the full $`(m+s) \times (m+s)`$ polarization matrices of $`\tilde{\pi}`$ and $`\tilde{\pi}^{-1}`$ are $`2 \times 2`$ block lower-triangular:

$$
B_a = \begin{pmatrix} 0 & 0 \\ U_a & \tilde{A}(a_c) \end{pmatrix}, \qquad N_b = \begin{pmatrix} 0 & 0 \\ V_b & \tilde{B}(b_c) \end{pmatrix},
$$

where $`V_b c = \tilde{B}(c) b_y \oplus \mathrm{Pol}(r_{\mathrm{quad}})(c, b_c)`$ is linear in $`b`$. In any product of $`L \ge 2`$ such block lower-triangular matrices, only the $`(2, 2)`$-blocks of the first $`L - 1`$ factors and both lower blocks of the rightmost factor survive. Using the centrality of $`C(u)`$, induction on $`r \ge 2`$ gives for the $`(2, 2)`$-block of $`M_r(a; b_1, \dots, b_{r-1})`$:
- $`r = 2`$: $`\tilde{A}(a_c) \tilde{B}(b_{1,c}) \tilde{A}(a_c) = C(a_c) \tilde{A}(b_{1,c})`$;
- $`r \to r + 1`$: $`\bigl(C(a_c)^{2^{r-2}} \cdots C(b_{r-2,c}) \tilde{A}(b_{r-1,c})\bigr) \tilde{B}(b_{r,c}) \bigl(C(a_c)^{2^{r-2}} \cdots C(b_{r-2,c}) \tilde{A}(b_{r-1,c})\bigr) = C(a_c)^{2^{r-1}} \cdots C(b_{r-2,c})^2 C(b_{r-1,c}) \tilde{A}(b_{r,c})`$.

Hence for every $`t \ge 0`$ (setting $`r = t + 1 \ge 1`$), the non-zero bottom block row of $`M_{t+1}(a; b_1, \dots, b_t) N_{b_{t+1}}`$ is

$$
C(a_c)^{2^{t-1}} C(b_{1,c})^{2^{t-2}} \cdots C(b_{t-1,c})^{2^0} \tilde{A}(b_{t,c}) \bigl[ V_{b_{t+1}} \;\big|\; \tilde{B}(b_{t+1,c}) \bigr]
$$

(interpreting $`b_{0,c} := a_c`$ and the empty $`C`$-product for $`t = 0`$). Because all $`C_i`$ pairwise commute over $`\mathbb{F}_2`$, the Frobenius identity $`(X + Y)^{2^p} = X^{2^p} + Y^{2^p}`$ makes $`u \mapsto C(u)^{2^p}`$ **linear in $`u`$**! Thus $`M_{t+1} N_{b_{t+1}}`$ is **multilinear** in $`(a, b_1, \dots, b_{t+1})`$, so by Theorem 3 it vanishes identically if and only if the recursively defined subspaces

$$
Z_0 := \sum_{j=1}^m \operatorname{im}(\tilde{B}_j) + \sum_{k=1}^n \operatorname{im}(V_{e_k}), \qquad W_0 := \sum_{i=1}^m \tilde{A}_i(Z_0), \qquad W_{t+1} := \sum_{i=1}^m C_i^{2^t}(W_t) \quad (t \ge 0)
$$

satisfy $`W_t = \{0\}`$! Hence $`U_\pi \in \mathcal{C}_{t+3}(n) \iff W_t = \{0\}`$ for every $`t \ge 0`$.

**Step 3 (Exact Halting Bound and $`O(n^4 \log n)`$ Complexity).** Let $`U := \operatorname{span}\{C_1^{e_1} \cdots C_m^{e_m} w : w \in W_0\} \subseteq \mathbb{F}_2^s`$ be the smallest $`\{C_1, \dots, C_m\}`$-invariant subspace containing $`W_0`$ ($`\dim U \le s`$).
- If every $`C_i|_U`$ is nilpotent, then the pairwise commuting nilpotent operators $`C_1|_U, \dots, C_m|_U`$ have a nontrivial joint kernel $`\bigcap_{i=1}^m \ker(C_i|_U) \ne \{0\}`$ (inductively, each $`C_k`$ preserves $`\bigcap_{j < k} \ker(C_j|_U)`$ and has a nontrivial kernel thereon). Quotienting repeatedly shows any product of $`\dim(U) \le s`$ operators from $`\{C_1|_U, \dots, C_m|_U\}`$ vanishes. Since every term in $`W_t`$ applies $`2^{t-1} + \cdots + 1 = 2^t - 1`$ factors of $`C_i`$ to $`W_0 \subseteq U`$, we obtain $`W_t = \{0\}`$ for $`t = t_{\max} := \lceil \log_2(s + 1) \rceil`$ (so $`\ell_n(U_\pi) \le t_{\max} + 3`$).
- Conversely, if some $`C_k|_U`$ is not nilpotent, then $`C_k^s(U) \ne \{0\}`$ and $`C_k`$ is injective on $`C_k^s(U)`$. Because $`C_k`$ commutes with all $`C_i`$, $`C_k^s(U) = \operatorname{span}\{p(C_1, \dots, C_m) C_k^s w : w \in W_0\} \ne \{0\}`$, so there exists $`w \in W_0`$ with $`C_k^s w \ne 0`$. Then for every $`t`$ with $`2^t - 1 \ge s`$, $`C_k^{2^t - 1} w = C_k^{2^t - 1 - s}(C_k^s w) \ne 0`$, and $`C_k^{2^t - 1} w \in W_t`$. Thus $`W_t \ne \{0\}`$ for all $`t \ge 0`$, so $`U_\pi \notin \mathcal{C}_\infty(n)`$.

Therefore $`U_\pi \in \mathcal{C}_\infty(n) \iff W_{t_{\max}} = \{0\}`$, and when true $`\ell_n(U_\pi) = 3 + \min\{t \ge 0 : W_t = \{0\}\}`$. Computing $`M_0^{-1}`$, $`\tilde{A}_i`$, $`\tilde{B}_i`$, $`Z_0`$, and $`W_0`$ takes $`O(n^4)`$ bit operations; each of the $`t_{\max} = O(\log s)`$ rounds squares $`m`$ matrices ($`O(m s^3)`$) and applies them to a basis of $`W_t`$ with Gaussian elimination ($`O(m s^3)`$), for total deterministic time $`O(m s^3 \log s) = O(n^4 \log n)`$. $`\square`$

### 5.2 Breakdown of Multilinear Collapse on General $`(2, 2)`$-Permutations

**Theorem 4(b).** For every integer $`L \ge 2`$, define $`\pi_{\mathrm{GF}}^{(L)}`$ on $`n = 3L + 1`$ qubits $`(t;\, P_0, \dots, P_{L-1};\, V_0, \dots, V_{L-1};\, C_0, \dots, C_{L-1})`$ via polynomials $`P(Z), V(Z), C(Z) \in \mathbb{F}_2[Z]/(Z^L)`$ by

$$
t' = t, \qquad P' = (1 + t Z) P, \qquad V' = (1 + t Z) V, \qquad C' = (1 + t Z^2)^{-1} C + P V.
$$

Then:
1. $`\pi_{\mathrm{GF}}^{(L)} \in \mathcal{W}_{3L+1}`$ (hence $`U_{\pi_{\mathrm{GF}}^{(L)}} \in \mathcal{C}_\infty(3L+1)`$) has exact inverse

   ```math
   t = t', \qquad P = (1 + t Z)^{-1} P', \qquad V = (1 + t Z)^{-1} V', \qquad C = (1 + t Z^2) C' + P' V',
   ```

   and $`\deg(\pi_{\mathrm{GF}}^{(L)}) = \deg((\pi_{\mathrm{GF}}^{(L)})^{-1}) = 2`$.
2. At $`L = 4`$ ($`n = 13`$), **all** single-basis products $`B_{e_i} N_{e_p} B_{e_i} N_{e_q}`$ vanish identically (so $`U_{\pi_{\mathrm{GF}}^{(4)}} X_i U_{\pi_{\mathrm{GF}}^{(4)}}^\dagger \in \mathcal{C}_3(13)`$ for every single-qubit $`X_i`$), yet

   ```math
   \bigl(B_{e_t} N_{e_t} B_{e_{P_0}} + B_{e_{P_0}} N_{e_t} B_{e_t}\bigr) N_{e_t} \ne 0,
   ```

   and $`\ell_{13}(U_{\pi_{\mathrm{GF}}^{(4)}}) = 5`$.

*Proof.*
(1) Over $`\mathbb{F}_2`$, $`t^2 = t`$ implies $`(1 + t Z)^2 = 1 + t Z^2`$, $`(1 + t Z)^{-1} = 1 + t \sum_{j=1}^{L-1} Z^j`$, and $`(1 + t Z^2)^{-1} = 1 + t \sum_{j \ge 1,\, 2j < L} Z^{2j}`$, all of degree $`1`$ in $`t`$. Substituting $`P' = (1 + t Z) P`$ and $`V' = (1 + t Z) V`$ gives

$$
(1 + t Z^2) C' + P' V' = C + (1 + t Z^2) P V + (1 + t Z)^2 P V = C + (1 + t Z^2) P V + (1 + t Z^2) P V = C,
$$

so both $`\pi_{\mathrm{GF}}^{(L)}`$ and $`(\pi_{\mathrm{GF}}^{(L)})^{-1}`$ have ANF degree $`2`$ and are strictly triangular in variable order $`t < P_0 < \dots < P_{L-1} < V_0 < \dots < V_{L-1} < C_0 < \dots < C_{L-1}`$.

(2) At $`L = 4`$, $`(1 + t Z)`$ acts on $`P`$ and $`V`$ as a $`4 \times 4`$ nilpotent shift ($`Z^4 = 0`$), and $`(1 + t Z^2)^{-1}`$ acts on $`C`$ with $`(Z^2)^2 = 0`$; direct evaluation (verified exhaustively in `verify_all.py`) shows $`B_{e_i} N_{e_p} B_{e_i} N_{e_q} = 0`$ for all $`13^3 = 2197`$ triples $`(i, p, q)`$, so by Theorem 3 every single-qubit shift $`a = e_i`$ yields $`U_\pi X_i U_\pi^\dagger \in \mathcal{C}_3(13)`$. However, for $`a = e_t \oplus e_{P_0}`$ and $`b_1 = b_2 = e_t`$, the cross-term $`(B_{e_t} N_{e_t} B_{e_{P_0}} + B_{e_{P_0}} N_{e_t} B_{e_t}) N_{e_t}`$ maps $`V_0 \mapsto C_3`$ non-trivially ($`V_0 \xrightarrow{N_{e_t}} V_1 \xrightarrow{B_{e_t}} V_2 \xrightarrow{N_{e_t}} V_3 \xrightarrow{B_{e_{P_0}}} C_3`$ along the length-$`4`$ chain $`V_0 \to V_1 \to V_2 \to V_3 \to C_3`$), so $`U_{\pi_{\mathrm{GF}}^{(4)}} \notin \mathcal{C}_4(13)`$. Conversely, the union of the directed supports of all $`B_{e_i}`$ and $`N_{e_j}`$ is a DAG of maximum path length $`4`$ ($`P_0 \to P_1 \to P_2 \to P_3 \to C_3`$ and $`V_0 \to V_1 \to V_2 \to V_3 \to C_3`$), so every $`7`$-matrix product $`M_3(a; b_1, b_2) = (B_a N_{b_1} B_a) N_{b_2} (B_a N_{b_1} B_a)`$ vanishes identically! By Theorem 3, $`U_{\pi_{\mathrm{GF}}^{(4)}} \in \mathcal{C}_5(13)`$, whence $`\ell_{13}(U_{\pi_{\mathrm{GF}}^{(4)}}) = 5`$. $`\square`$

---

## 6. Independent Verification Summary

All results are independently verified by `verify_all.py` (pure Python 3 standard library, `python3 -W error -B verify_all.py`, completing cleanly in $`9.54\text{ s}`$ with `ALL CHECKS PASSED`):
1. **Check 1 (Lemma 1):** Cross-checks the exact $`64 \times 64`$ integer-phase monomial unitary oracle on $`n = 6`$ qubits against $`F(C_1) = I + \widehat{P}`$, $`F(Q_m) = I + \widehat{Q}_m`$, $`\widehat{P}^2 = 0`$, $`\widehat{Q}_a \widehat{Q}_b = 0`$, $`a_0 = 0 \implies U_3 \in \mathcal{C}_2(6)`$, and exact $`S`$-commutation of all 4 factors of $`V_0`$ across 100 random full-Pauli sequences.
2. **Check 2 (Lemmas 2 & 3):** Symbolically expands $`W_r`$ and $`K_r - I`$ in $`\mathcal{A}`$ for $`r = 2, 3, 4, 5, 6`$, confirming exact minimum word length $`2^{r-2} + 1`$, exact shortest component $`D_r`$ ($`r \ge 3`$), and the Alternating-$`Q_1`$ property on every surviving word.
3. **Check 3 (Theorem 1):** Verifies the homogeneous clause ABP across all 10 polarity/repeated/contradictory clause patterns $`\times 16`$ inputs, and verifies full $`d = 3`$ reductions $`(\pi_\Phi, \pi_\Phi^{-1})`$ on 5 explicit 3-SAT formulas (`1-var 2-clause UNSAT` $`n=408, r=9`$; `2-var 4-clause UNSAT` $`n=809, r=10`$; `2-var 3-clause SAT` $`n=737, r=10`$; `3-var 5-clause SAT` $`n=1394, r=11`$; `3-var 8-clause UNSAT` $`n=1610, r=11`$), confirming exact symbolic $`\pi_\Phi \circ \pi_\Phi^{-1} = \pi_\Phi^{-1} \circ \pi_\Phi = \mathrm{id}`$, $`\deg(\pi_\Phi) = \deg(\pi_\Phi^{-1}) = 3`$, $`\pi_\Phi \in \mathcal{W}_n`$, UNSAT $`\ell_n \le r + 2`$, and SAT $`\ell_n = r + 3`$.
4. **Check 4 (Theorem 2):** Verifies $`O(n^{d+3})`$ Confluent Greedy Flag-Extraction on 8 benchmarks (including `HRT26` $`U_3`$ and $`U_3^{-1}`$, CSWAP, Xu–Wang $`n = 4, 8`$, `TOF_{1,2,3} TOF_{1,3,2}`, $`x^3`$ over $`\mathbb{F}_8`$) and all 4 affine classes of $`S_8`$ (`2/4` accepted).
5. **Check 5 (Theorem 3):** Cross-checks Theorem 3 and the $`O(n^7)`$ $`\mathcal{C}_4(n)`$ decision algorithm against the exact recursive unitary monomial oracle on $`n = 3, 4`$ (including $`(x + \alpha)^3`$ over $`\mathbb{F}_8`$ with genuinely singular linear part $`L`$) and on Xu–Wang $`n = 3, \dots, 7`$.
6. **Check 6 (Theorem 4):** Verifies the $`O(n^4 \log n)`$ controlled-affine algorithm on Xu–Wang $`n = 3, \dots, 33`$, a noncommuting $`\mathrm{UT}(5, 2)`$ pair ($`\ell_7 = 5`$), a noncommuting $`\mathrm{GL}(4, 2)`$ odd-order pair (`outside`), and a nonzero-$`A_0`$ / quadratic-$`q(c)`$ $`n = 4`$ instance ($`\ell_4 = 4`$, matching the exact unitary oracle), together with $`\pi_{\mathrm{GF}}^{(L)}`$ ($`L = 3, 4, 8`$) and the exact $`\ell_{13} = 5`$ cross-term separation at $`L = 4`$.

---

## References

1. Y. Xu and X. Wang, *Controlled jump in the Clifford hierarchy* (2026), https://arxiv.org/abs/2602.22201v1.
2. Z. He, L. Robitaille, and X. Tan, *Characterization of Permutation Gates in the Third Level of the Clifford Hierarchy*, TQC 2026, LIPIcs **389**, 2:1–2:17 (2026), https://doi.org/10.4230/LIPIcs.TQC.2026.2, https://arxiv.org/abs/2510.04993v1.
3. J. T. Anderson and M. Weippert, *Controlled Gates in the Clifford Hierarchy* (2024; v3, 2025), https://arxiv.org/abs/2410.04711v3.
4. J. T. Anderson, *On Groups in the Qubit Clifford Hierarchy*, Quantum **8**, 1370 (2024), https://doi.org/10.22331/q-2024-06-13-1370, https://arxiv.org/abs/2212.05398v2.
5. J. T. Anderson, A. Connelly, and M. Lovejoy-Johnson, *Affine Equivalence in the Clifford Hierarchy*, accepted in *Quantum* (Oct 2026), https://arxiv.org/abs/2507.14370v3.
6. R. Impagliazzo, R. Paturi, and F. Zane, *Which problems have strongly exponential complexity?*, J. Comput. Syst. Sci. **63**(4), 512–530 (2001), https://doi.org/10.1006/jcss.2001.1774.
