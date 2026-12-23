# Exact Exclusion Through Order Ten, General Factorization Theorems, and Structural Obstructions for PC-90548

This document provides complete, self-contained mathematical proofs of all theoretical results and exact computational verification criteria accompanying our upgrade of [PC-90548](https://github.com/OpenRSI-Foundation/physics-commons/issues/3859) (building on the order-9 exclusion in [#4714](https://github.com/OpenRSI-Foundation/physics-commons/issues/4714) and conforming to the upheld scope clarification [#5145](https://github.com/OpenRSI-Foundation/physics-commons/issues/5145)).

**Question (PC-90548):** Does there exist a connected simple undirected unweighted graph $G$ on some $n \ge 3$ vertices with simple adjacency spectrum such that its continuous-time quantum walk average mixing matrix
$$M = \sum_{k=1}^n E_k^{\circ 2} = \sum_{k=1}^n b_k b_k^T = B B^T$$
has nonnegative rank $\operatorname{rank}_+(M) = n$?

Here $A \in \{0, 1\}^{n \times n}$ is the symmetric zero-diagonal adjacency matrix of $G$ with distinct real eigenvalues $\lambda_1 < \dots < \lambda_n$, real orthonormal eigenvectors $v_1, \dots, v_n$ forming $V = [v_1 \cdots v_n] \in O(n)$, spectral projectors $E_k = v_k v_k^T$, entrywise-squared eigenvector columns $b_k = v_k^{\circ 2} \in \mathbb{R}_{\ge 0}^n$, and orthostochastic matrix $B = V^{\circ 2} \in \mathbb{R}_{\ge 0}^{n \times n}$.

---

## 1. Exact Integer Representation and Zero-Tolerance Certification Pipeline

### 1.1 Algebraic identities over $\mathbb{Z}$

Define the integer walk-profile matrix $D \in \mathbb{Z}^{n \times n}$ by $D_{ij} = (A^i)_{jj}$ for $0 \le i < n$, $0 \le j < n$, and the integer Hankel moment matrix $G \in \mathbb{Z}^{n \times n}$ by $G_{ik} = \operatorname{tr}(A^{i+k})$ for $0 \le i, k < n$. Let $V_{\mathrm{van}}$ be the eigenvalue Vandermonde matrix $(V_{\mathrm{van}})_{ik} = \lambda_k^i$. Then:
1. $G = V_{\mathrm{van}} V_{\mathrm{van}}^T$, so $\det(G) = \det(V_{\mathrm{van}})^2 = \prod_{1 \le i < j \le n} (\lambda_i - \lambda_j)^2 = \operatorname{Disc}(\chi_A)$, where $\chi_A(x) = \det(xI - A) \in \mathbb{Z}[x]$ is the monic characteristic polynomial of $A$. Hence $A$ has simple spectrum if and only if $\det(G) \neq 0$, equivalently $\gcd_{\mathbb{Q}[x]}(\chi_A, \chi_A') = 1$.
2. When $\det(G) \neq 0$, $D = V_{\mathrm{van}} B^T$, so $B^T = V_{\mathrm{van}}^{-1} D$ and
   $$M = B B^T = D^T V_{\mathrm{van}}^{-T} V_{\mathrm{van}}^{-1} D = D^T G^{-1} D.$$
3. Since $G$ is connected, Perron-Frobenius implies $v_n$ is strictly positive, hence $M_{ij} \ge v_n(i)^2 v_n(j)^2 > 0$ for all $i, j$. Since $B$ is doubly stochastic, $M \mathbf{1} = \mathbf{1}$ and $\mathbf{1}^T M = \mathbf{1}^T$.
4. Since $\operatorname{diag}(A) = 0$, row $1$ of $D$ vanishes identically ($D_{1j} = A_{jj} = 0$), so $\operatorname{rank}(D) \le n - 1$ and there exists a nonzero integer vector $w \in \mathbb{Z}^n \setminus \{0\}$ with $D w = 0$. Consequently $M w = D^T G^{-1} (D w) = 0$, and row $0$ of $D$ ($\mathbf{1}^T$) forces $\mathbf{1}^T w = 0$, so both $P = \{i : w_i > 0\}$ and $N = \{j : w_j < 0\}$ are nonempty.

### 1.2 Exact modular squarefree certificate with exact Hankel fallback

From the exact integer power sums $p_m = \operatorname{tr}(A^m)$ ($1 \le m \le n$), Newton's identities yield the exact integer coefficients $c_0, \dots, c_n$ of the monic characteristic polynomial $\chi_A(x) = \sum_{k=0}^n c_k x^k$ ($c_n = 1$). For any prime $p > n$ (we use $p = 10^9 + 7$ and $10^9 + 9$), $\operatorname{lc}(\chi_A) = 1 \not\equiv 0 \pmod p$ and $\operatorname{lc}(\chi_A') = n \not\equiv 0 \pmod p$. Therefore the Sylvester resultant reduces modulo $p$ without degree drop:
$$\operatorname{Res}(\chi_A, \chi_A') \bmod p = \operatorname{Res}_{\mathbb{F}_p}(\chi_A \bmod p, \chi_A' \bmod p).$$
Whenever $\gcd_{\mathbb{F}_p[x]}(\chi_A, \chi_A') = 1$, we have $\operatorname{Res}_{\mathbb{F}_p} \neq 0$, which proves rigorously that $\operatorname{Disc}(\chi_A) = \pm \operatorname{Res}(\chi_A, \chi_A') \neq 0$ in $\mathbb{Z}$ (simple spectrum). Whenever the modular GCD is nontrivial, we fall back to exact arbitrary-precision fraction-free Bareiss elimination on the integer Hankel matrix $G$ to decide $\det(G) \neq 0$ with zero ambiguity.

### 1.3 Reduced exact Bareiss certification of rational factorizations

Given exact integer numerator $C \in \mathbb{Z}_{>0}^{n \times n}$ and positive denominator $\operatorname{den} = |\det(G)| > 0$ satisfying $M = C / \operatorname{den}$ (computed via exact arbitrary-precision fraction-free Bareiss elimination solving $G X = \operatorname{den} \cdot D$ and setting $C = D^T X$, explicitly asserting $C_{ij} > 0$, $\sum_j C_{ij} = \operatorname{den}$, and $C w = 0$), let $w \in \mathbb{Z}^n \setminus \{0\}$ satisfy $D w = 0$. Choose $j \in \arg\max_i |w_i|$ and orient $w$ so that $w_j > 0$.

**Lemma 1.1 (Reduced exact certificate).** Let $T \in \mathbb{Z}_{\ge 0}^{n \times (n-1)}$ be a proposed nonnegative integer matrix, and let $T_{-j} \in \mathbb{Z}_{\ge 0}^{(n-1) \times (n-1)}$ and $C_{-j} \in \mathbb{Z}_{>0}^{(n-1) \times n}$ denote the submatrices obtained by deleting row $j$. Suppose:
1. $U_j := -\sum_{i \neq j} w_i T_i \ge 0$ entrywise (where $T_i$ is row $i$ of $T$), and
2. $T_{-j}$ is nonsingular with $d_T = |\det(T_{-j})| > 0$, and the unique integer matrix $\widetilde{V} \in \mathbb{Z}^{(n-1) \times n}$ solving $T_{-j} \widetilde{V} = d_T C_{-j}$ is entrywise nonnegative ($\widetilde{V} \ge 0$).

Then $\operatorname{rank}_+(M) \le n - 1$.

*Proof.* Define $U \in \mathbb{Z}^{n \times (n-1)}$ by $U_i = w_j T_i$ for $i \neq j$ and $U_j = -\sum_{i \neq j} w_i T_i$. Since $w_j > 0$, $T \ge 0$, and $U_j \ge 0$, we have $U \ge 0$ entrywise. Define $V = \frac{1}{w_j d_T \operatorname{den}} \widetilde{V} \in \mathbb{Q}_{\ge 0}^{(n-1) \times n}$. For every row $i \neq j$,
$$(U V)_i = w_j T_i \cdot \frac{1}{w_j d_T \operatorname{den}} \widetilde{V} = \frac{1}{d_T \operatorname{den}} (T_{-j} \widetilde{V})_i = \frac{1}{\operatorname{den}} C_i = M_i.$$
For row $j$, using $w^T C = 0$ (i.e., $w_j C_j = -\sum_{i \neq j} w_i C_i$),
$$(U V)_j = -\sum_{i \neq j} w_i T_i \cdot \frac{1}{w_j d_T \operatorname{den}} \widetilde{V} = -\frac{1}{w_j \operatorname{den}} \sum_{i \neq j} w_i C_i = \frac{1}{\operatorname{den}} C_j = M_j.$$
Thus $M = U V$ with $U \in \mathbb{R}_{\ge 0}^{n \times (n-1)}$ and $V \in \mathbb{R}_{\ge 0}^{(n-1) \times n}$, proving $\operatorname{rank}_+(M) \le n - 1$. $\blacksquare$

This reduces the rational-factor certification to fraction-free Bareiss elimination on the small-integer $(n-1) \times (n-1)$ matrix $T_{-j}$ (avoiding multiplication of $T$ by the large integer $w_j$ inside elimination) while maintaining 100% exact integer verification with zero floating-point acceptance tolerances.

### 1.4 Exact canonicalization and complete graph generation

Graphs of order $n$ are enumerated from all unlabeled graphs of order $n - 1$ by attaching a new vertex of minimum degree in the enlarged graph (deleting any minimum-degree vertex shows by induction that every isomorphism class arises). Isomorphism classes are deduplicated via an exact individualization-refinement canonicalizer: 1-WL color refinement partitions vertices deterministically by degree and neighbor-color multisets (using exact 4-bit color-count packing per cell for $n \le 10$); whenever a non-singleton cell remains, the first such cell is split by individualizing each vertex in turn (or a single representative if all members of the cell are pairwise twins, since swapping two twins is an automorphism), taking the minimum $\binom{n}{2}$-bit upper-triangular adjacency encoding over all discrete leaves. Because the refinement and cell-selection rules depend solely on the isomorphism class, equal minimum keys correspond to isomorphic graphs. The generated counts match OEIS A000088 (all unlabeled graphs) and OEIS A001349 (connected unlabeled graphs) exactly for every $2 \le n \le 10$.

---

## 2. Theorem 1: Paired-Eigenvector, Bipartite, and Symmetry Exclusion

**Theorem 1 (All $n \ge 3$).** Let $G$ be a simple-spectrum graph on $n \ge 3$ vertices with average mixing matrix $M = \sum_{k=1}^n b_k b_k^T$ ($b_k = v_k^{\circ 2}$).
1. *(Distinct squared eigenvectors):* If the multiset $\{b_1, \dots, b_n\}$ contains only $d$ distinct vectors, then
   $$\operatorname{rank}_+(M) \le \operatorname{cp-rank}(M) \le d.$$
2. *(Bipartite graphs and trees):* If $G$ is bipartite, then
   $$\operatorname{rank}_+(M) \le \operatorname{cp-rank}(M) \le \left\lceil \frac{n}{2} \right\rceil \le n - 1.$$
   In particular, no simple-spectrum bipartite graph (and no simple-spectrum tree) of any order $n \ge 3$ can witness $\operatorname{rank}_+(M) = n$ or $\operatorname{cp-rank}(M) = n$.
3. *(Automorphisms and cospectral vertices):* If $G$ has a nontrivial automorphism $\sigma \in \operatorname{Aut}(G)$, or more generally any pair of cospectral vertices $i \neq j$ (equal columns of $D$), then $M$ has at most $k \le n - 1$ distinct rows (where $k$ is the number of distinct columns of $D$) and $\operatorname{rank}_+(M) \le k \le n - 1$.

*Proof.*
1. Grouping identical columns $b_k$ into $d$ distinct vectors $\tilde{b}_1, \dots, \tilde{b}_d \in \mathbb{R}_{\ge 0}^n$ with integer multiplicities $m_1, \dots, m_d \ge 1$ gives $M = \sum_{c=1}^d (\sqrt{m_c}\,\tilde{b}_c)(\sqrt{m_c}\,\tilde{b}_c)^T$, an explicit completely positive factorization of inner dimension $d$.
2. Let $V(G) = X \sqcup Y$ be a bipartition and let $J_{X,Y} = \operatorname{diag}(s_1, \dots, s_n)$ with $s_i = +1$ for $i \in X$ and $s_i = -1$ for $i \in Y$. Then $J_{X,Y} A J_{X,Y} = -A$. For every nonzero eigenvalue $\lambda$ with unit eigenvector $v_\lambda$, the vector $J_{X,Y} v_\lambda$ is a unit eigenvector for $-\lambda$. By spectral simplicity, the unique unit eigenvector for $-\lambda$ is $\pm J_{X,Y} v_\lambda$, which satisfies $(v_{-\lambda})^{\circ 2} = (J_{X,Y} v_\lambda)^{\circ 2} = v_\lambda^{\circ 2}$. Because $0$ can occur with multiplicity at most $1$, the $n$ eigenvalues partition into $\lfloor n/2 \rfloor$ opposite-sign pairs $\{\lambda, -\lambda\}$ plus at most one zero eigenvalue, giving $d \le \lceil n/2 \rceil \le n - 1$ for all $n \ge 3$. Part (1) yields $\operatorname{rank}_+(M) \le \operatorname{cp-rank}(M) \le \lceil n/2 \rceil$.
3. If $P_\sigma A = A P_\sigma$ for a permutation matrix $P_\sigma \neq I$, spectral simplicity forces $P_\sigma v_k = \pm v_k$ for every $k$, hence $v_k(\sigma(i))^2 = v_k(i)^2$ for all $k$ and $i$. More generally, equal columns $i, j$ of $D = V_{\mathrm{van}} B^T$ with invertible $V_{\mathrm{van}}$ imply equal rows $i, j$ of $B$ and hence equal rows of $M$. Letting $M_{\mathrm{red}} \in \mathbb{R}_{\ge 0}^{k \times n}$ consist of the $k$ distinct rows of $M$ and $S \in \{0, 1\}^{n \times k}$ be the row-selector matrix gives $M = S M_{\mathrm{red}}$, so $\operatorname{rank}_+(M) \le k \le n - 1$. $\blacksquare$

---

## 3. Theorem 2: Explicit Inscribed-Cone CP-Rank Bounds

**Theorem 2 (All $n \ge 3$).** Let $M \in \mathbb{R}^{n \times n}$ be any symmetric positive semidefinite matrix of ordinary rank at most $n - 1$.
1. *(Weighted inscribed-cone bound):* If there exists a vector $y \in \mathbb{R}^n$ such that $M y \ge 0$, $y^T M y > 0$, and
   $$(n - 1) (M y)_i^2 \ge (n - 2)(y^T M y)\, M_{ii} \qquad \text{for all } 1 \le i \le n,$$
   then $\operatorname{rank}_+(M) \le \operatorname{cp-rank}(M) \le n - 1$.
2. *(Uniform / delocalization bound for doubly stochastic $M$):* If $M$ is doubly stochastic ($M \mathbf{1} = \mathbf{1}$) and
   $$\max_{1 \le i \le n} M_{ii} \le \frac{n - 1}{n(n - 2)} = \frac{1}{n} + \frac{1}{n(n - 2)},$$
   or in particular if its second-largest eigenvalue satisfies $\mu_{n-2}(M) \le \frac{1}{(n-1)(n-2)}$, then $\operatorname{rank}_+(M) \le \operatorname{cp-rank}(M) \le n - 1$. Moreover, writing $M = S S^T$ with $S \in \mathbb{R}^{n \times (n-1)}$ having last column $\frac{1}{\sqrt{n}}\mathbf{1}$, for **every** orthogonal matrix $Q \in O(n-1)$ with last row $\frac{1}{\sqrt{n-1}}\mathbf{1}_{n-1}^T$ (such as the Householder reflection $Q_0 = I_{n-1} - 2 \frac{z z^T}{\|z\|_2^2}$, $z = \frac{1}{\sqrt{n-1}}\mathbf{1}_{n-1} - e_{n-1}$), the matrix $R = S Q$ is entrywise nonnegative and satisfies $R R^T = M$.

*Proof.*
1. Since $M \succeq 0$ and $\operatorname{rank}(M) \le n - 1$, there exists $S \in \mathbb{R}^{n \times (n-1)}$ with $M = S S^T$. Let $s_1, \dots, s_n \in \mathbb{R}^{n-1}$ denote the rows of $S$, so $\|s_i\|_2^2 = M_{ii}$. Set $v_* = S^T y / \|S^T y\|_2 \in \mathbb{R}^{n-1}$, which is well-defined because $\|S^T y\|_2^2 = y^T M y > 0$. Then
   $$\langle s_i, v_* \rangle = \frac{(M y)_i}{\sqrt{y^T M y}} \ge 0 \qquad (1 \le i \le n).$$
   Choose any orthogonal matrix $Q \in O(n-1)$ whose columns $q_1, \dots, q_{n-1}$ satisfy $Q^T v_* = \frac{1}{\sqrt{n-1}}\mathbf{1}_{n-1}$, i.e., $\langle q_a, v_* \rangle = \frac{1}{\sqrt{n-1}}$ for all $a = 1, \dots, n-1$. Decompose $s_i = \langle s_i, v_* \rangle v_* + s_i^\perp$ and $q_a = \frac{1}{\sqrt{n-1}} v_* + q_a^\perp$ with $s_i^\perp, q_a^\perp \perp v_*$. Then $\|s_i^\perp\|_2^2 = M_{ii} - \langle s_i, v_* \rangle^2$ and $\|q_a^\perp\|_2^2 = 1 - \frac{1}{n-1} = \frac{n-2}{n-1}$. By Cauchy-Schwarz, for all $i, a$,
   $$(S Q)_{ia} = \langle s_i, q_a \rangle = \frac{1}{\sqrt{n-1}}\langle s_i, v_* \rangle + \langle s_i^\perp, q_a^\perp \rangle \ge \frac{1}{\sqrt{n-1}}\left(\langle s_i, v_* \rangle - \sqrt{(n-2)\left(M_{ii} - \langle s_i, v_* \rangle^2\right)}\right).$$
   Since $\langle s_i, v_* \rangle \ge 0$, the right-hand side is nonnegative if and only if
   $$\langle s_i, v_* \rangle^2 \ge (n - 2)\left(M_{ii} - \langle s_i, v_* \rangle^2\right) \iff (n - 1)\langle s_i, v_* \rangle^2 \ge (n - 2) M_{ii},$$
   which is precisely $(n - 1)(M y)_i^2 \ge (n - 2)(y^T M y) M_{ii}$. Thus $R = S Q \ge 0$ and $R R^T = S Q Q^T S^T = M$.
2. Taking $y = \mathbf{1}$ for doubly stochastic $M$ gives $(M \mathbf{1})_i = 1$, $\mathbf{1}^T M \mathbf{1} = n$, and $v_* = e_{n-1}$, yielding the explicit closed-form condition $M_{ii} \le \frac{n-1}{n(n-2)}$ and $R = S Q \ge 0$. Finally, since $e_i - \frac{1}{n}\mathbf{1} \perp \mathbf{1}$ has squared norm $\frac{n-1}{n}$,
   $$M_{ii} - \frac{1}{n} = \left(e_i - \frac{1}{n}\mathbf{1}\right)^T M \left(e_i - \frac{1}{n}\mathbf{1}\right) \le \mu_{n-2}(M)\frac{n-1}{n},$$
   so $\mu_{n-2}(M) \le \frac{1}{(n-1)(n-2)}$ implies $M_{ii} \le \frac{1}{n} + \frac{1}{n(n-2)} = \frac{n-1}{n(n-2)}$ for all $i$. $\blacksquare$

*Remark (Sharpness).* Proposition 4a(i) below exhibits a $4 \times 4$ rank-3 orthostochastic Gram matrix $M_4$ attaining exact equality $M_{ii} = \frac{3}{8} = \frac{4-1}{4(4-2)}$ for every $i$, where $R_4 = S Q_0 \ge 0$ achieves a zero entry on the boundary of the nonnegative orthant. Among unweighted simple-spectrum connected graphs, the paths $P_3$ ($\max M_{ii} = \frac{1}{2} \le \frac{2}{3}$) and $P_4$ ($\max M_{ii} = \frac{3}{10} \le \frac{3}{8}$) satisfy Theorem 2(2).

---

## 4. Theorem 3: General Bipartite Spanning-Tree Transport Criterion

Let $M \in \mathbb{R}_{\ge 0}^{n \times n}$ satisfy $w^T M = 0$ for a nonzero vector $w \in \mathbb{R}^n$, and partition $\{1, \dots, n\} = P \sqcup N \sqcup Z$ where $P = \{i : w_i > 0\}$, $N = \{j : w_j < 0\}$, $Z = \{k : w_k = 0\}$ (both $P, N$ nonempty whenever $M$ has nonzero columns). In the cross-section $Q_w = \{x \in \mathbb{R}_{\ge 0}^n : w^T x = 0, \sum_{i \in P} w_i x_i = 1\}$ (for $Z = \emptyset$, $Q_w \cong \Delta_{|P|-1} \times \Delta_{|N|-1}$), the vertices of $Q_w$ are the elementary generators $g_{ij} = \frac{1}{w_i} e_i + \frac{1}{|w_j|} e_j$ for $(i, j) \in P \times N$. Every full-dimensional vertex simplex of $\Delta_{|P|-1} \times \Delta_{|N|-1}$ corresponds bijectively to a spanning tree $\mathcal{T}$ of the complete bipartite graph $K_{P, N}$ (having $|P| + |N| - 1$ edges).

The two-center (double-star) criterion of [#4714](https://github.com/OpenRSI-Foundation/physics-commons/issues/4714) tests only the $|P||N|$ spanning trees of diameter $\le 3$ (double stars), out of the $|P|^{|N|-1} |N|^{|P|-1}$ spanning trees of $K_{P, N}$. Theorem 3 generalizes this to **all** spanning trees of $K_{P, N}$.

**Theorem 3 (Bipartite Spanning-Tree Transport Criterion, all $n \ge 3$).** Let $M \in \mathbb{R}_{\ge 0}^{n \times n}$ have $w^T M = 0$ ($w \neq 0$, $P, N \neq \emptyset$). Let $\mathcal{T}$ be any spanning tree of $K_{P, N}$. For each edge $e = (i, j) \in \mathcal{T}$ ($i \in P, j \in N$), let $C_e^i \subset P \sqcup N$ denote the connected component of $\mathcal{T} \setminus \{e\}$ containing $i$, and let $C_e^j = (P \sqcup N) \setminus C_e^i$. If for every column $x$ of $M$ and every non-leaf edge $e = (i, j) \in \mathcal{T}$,
$$f_e(x) := \sum_{v \in C_e^i} w_v x_v \ge 0$$
(equivalently $\sum_{v \in C_e^j} w_v x_v \le 0$), then $\operatorname{rank}_+(M) \le n - 1$.

*Proof.* Fix any column $x \in \mathbb{R}_{\ge 0}^n$ of $M$, so $\sum_{v \in P \sqcup N} w_v x_v = w^T x = 0$. For every edge $e = (i, j) \in \mathcal{T}$ ($i \in P, j \in N$), define $f_e(x) = \sum_{v \in C_e^i} w_v x_v$.
- If $i \in P$ is a leaf of $\mathcal{T}$, then $C_e^i = \{i\}$ and $f_e(x) = w_i x_i \ge 0$ automatically.
- If $j \in N$ is a leaf of $\mathcal{T}$, then $C_e^j = \{j\}$, so $f_e(x) = -\sum_{v \in C_e^j} w_v x_v = -w_j x_j = |w_j| x_j \ge 0$ automatically.
- For all non-leaf edges $e \in \mathcal{T}$, $f_e(x) \ge 0$ by hypothesis.

Now verify flow conservation at every vertex $u \in P \sqcup N$:
- If $u \in P$, the components $\{C_e^j : e = (u, j) \in \mathcal{T}\}$ partition $(P \sqcup N) \setminus \{u\}$. Because $f_e(x) = -\sum_{v \in C_e^j} w_v x_v$,
  $$\sum_{e=(u,j)\in\mathcal{T}} f_e(x) = -\sum_{v \in (P \sqcup N) \setminus \{u\}} w_v x_v = w_u x_u.$$
- If $u \in N$, the components $\{C_e^i : e = (i, u) \in \mathcal{T}\}$ partition $(P \sqcup N) \setminus \{u\}$, so
  $$\sum_{e=(i,u)\in\mathcal{T}} f_e(x) = \sum_{v \in (P \sqcup N) \setminus \{u\}} w_v x_v = -w_u x_u = |w_u| x_u.$$

Using the fixed nonnegative generators $g_{ij} = \frac{1}{w_i} e_i + \frac{1}{|w_j|} e_j \in \mathbb{R}_{\ge 0}^n$ for $e = (i, j) \in \mathcal{T}$ and $e_k$ for $k \in Z$, we obtain
$$\sum_{e=(i,j)\in\mathcal{T}} f_e(x)\, g_{ij} + \sum_{k \in Z} x_k e_k = \sum_{u \in P} \frac{\sum_{e \ni u} f_e(x)}{w_u} e_u + \sum_{u \in N} \frac{\sum_{e \ni u} f_e(x)}{|w_u|} e_u + \sum_{k \in Z} x_k e_k = x.$$
The total number of fixed nonnegative generators is $|\mathcal{T}| + |Z| = (|P| + |N| - 1) + |Z| = n - 1$, independent of the column $x$. Hence $\operatorname{rank}_+(M) \le n - 1$. $\blacksquare$

*Strict dominance over double-star:* On all connected non-bipartite simple-spectrum graphs with distinct $D$-columns, double-star certifies $2$ graphs at $n = 6$ and $25$ at $n = 7$ (with the canonical column-reduced null vector), whereas Theorem 3 certifies $4$ at $n = 6$ (doubling coverage) and $57$ at $n = 7$ ($+32$ strictly new graphs, more than doubling coverage). For example, at $n = 6$ the graph with adjacency bitmasks `[34, 5, 58, 20, 44, 21]` has $w = (3, -5, -3, -1, 1, 5)$, fails double-star, yet is certified by the diameter-4 tree $\mathcal{T} = \{(0, 1), (0, 3), (4, 1), (5, 1), (5, 2)\}$; at $n = 7$ the graph `[6, 85, 11, 52, 10, 8, 2]` has $w = (-2, 1, 1, 0, -3, 0, 3)$, fails double-star, yet is certified by the 5-vertex path $\mathcal{T} = \{(1, 0), (6, 0), (6, 4), (2, 4)\}$.

---

## 5. Theorem 4: Sharp Structural Obstructions Characterizing the Proof Boundary

Since $M = B B^T$, one always has $\operatorname{rank}_+(M) \le \operatorname{rank}_+(B)$ and $\operatorname{rank}_+(M) \le \operatorname{cp-rank}(M) \le n$. Two natural strategies to prove $\operatorname{rank}_+(M) \le n - 1$ for all simple-spectrum graphs would be:
- **(Strategy A)** Prove $\operatorname{rank}_+(B) \le n - 1$ for every rank-deficient orthostochastic matrix $B = V^{\circ 2}$ (with $B \lambda = 0$, $\lambda$ simple);
- **(Strategy B)** Prove $\operatorname{cp-rank}(B B^T) \le n - 1$ for every rank-deficient orthostochastic matrix $B = V^{\circ 2}$ (dropping spectral simplicity / strict positivity).

We prove with two explicit exact constructions that **both Strategy A and Strategy B fail**, pinpointing why any general negative proof of PC-90548 must simultaneously exploit **Gram squaring** ($M = B B^T$) and **spectral simplicity / strict positivity**.

### 5.1 Proposition 4a (Strategy A fails already at $n = 4$, even with simple spectrum)

**Proposition 4a.**
*(i) Exact algebraic witness:* Let $u = 1 + \sqrt{2}$ (so $u^2 = 2u + 1$) and
$$V_4 = \frac{1}{\sqrt{2(u^2 + 1)}} \begin{pmatrix} u & u & 1 & 1 \\ 1 & -1 & u & -u \\ u & -1 & -u & -1 \\ -1 & u & -1 & -u \end{pmatrix}.$$
Then $V_4 \in O(4)$, the strictly positive orthostochastic matrix $B_4 = V_4^{\circ 2}$ has $\operatorname{rank}(B_4) = 3$ and **$\operatorname{rank}_+(B_4) = 4$**, whereas $M_4 = B_4 B_4^T$ satisfies **$\operatorname{cp-rank}(M_4) = \operatorname{rank}_+(M_4) = 3$**.

*(ii) Simple-spectrum integer zero-diagonal witness:* The explicit integer symmetric zero-diagonal matrix
$$A_{\mathrm{int}} = \begin{pmatrix} 0 & -1 & 9972 & -9975 \\ -1 & 0 & 9980 & 9979 \\ 9972 & 9980 & 0 & -9 \\ -9975 & 9979 & -9 & 0 \end{pmatrix}$$
has simple real spectrum ($\operatorname{Disc}(\chi_{A_{\mathrm{int}}}) > 0$), yet its orthostochastic eigenvector-square matrix $B = V^{\circ 2}$ satisfies **$\operatorname{rank}_+(B) = 4$**, whereas its average mixing matrix $M = B B^T$ satisfies **$\operatorname{cp-rank}(M) = \operatorname{rank}_+(M) = 3$**.

*Proof of (i).* Direct dot products of rows of $V_4$ give $r_i \cdot r_i = \frac{2u^2 + 2}{2(u^2 + 1)} = 1$, $r_1 \cdot r_2 = r_3 \cdot r_4 = 0$, and $r_1 \cdot r_3 = r_1 \cdot r_4 = -r_2 \cdot r_3 = r_2 \cdot r_4 = \frac{u^2 - 2u - 1}{2(u^2+1)} = 0$, so $V_4 \in O(4)$. Putting $c = \frac{u^2}{2(u^2+1)} = \frac{2+\sqrt{2}}{8}$ and $s = \frac{1}{2(u^2+1)} = \frac{2-\sqrt{2}}{8}$, we have
$$B_4 = \begin{pmatrix} c & c & s & s \\ s & s & c & c \\ c & s & c & s \\ s & c & s & c \end{pmatrix} > 0,$$
which has rank $3$ and unique (up to scale) left null vector $w = (1, 1, -1, -1)^T$.

Suppose for contradiction that $B_4 = U W$ with $U \in \mathbb{R}_{\ge 0}^{4 \times 3}$ and $W \in \mathbb{R}_{\ge 0}^{3 \times 4}$. Because $\operatorname{rank}(B_4) = 3$, the columns $u_1, u_2, u_3$ of $U$ must span $\operatorname{col}(B_4) = w^\perp$, hence lie in $K_w = \{x \ge 0 : x_1 + x_2 = x_3 + x_4\}$. Project $K_w \setminus \{0\}$ onto $[0, 1]^2$ via $\pi(x) = \left(\frac{x_1}{x_1+x_2}, \frac{x_3}{x_3+x_4}\right)$. Since $T(x) = x_1 + x_2$ is linear and positive on $K_w \setminus \{0\}$, $B_4 = U W$ implies that all four projected columns of $B_4$ lie inside the triangle $\Delta = \operatorname{conv}\{\pi(u_1), \pi(u_2), \pi(u_3)\} \subseteq [0, 1]^2$. Letting $\theta = \frac{c}{c+s} = \frac{1}{2} + \frac{1}{2\sqrt{2}}$, the four projected columns of $B_4$ are the corners of the axis-aligned square $S_L = [1-\theta, \theta]^2$ of side length $L = 2\theta - 1 = \frac{1}{\sqrt{2}}$ and area $\operatorname{Area}(S_L) = L^2 = \frac{1}{2}$. However, every triangle $\Delta \subseteq [0, 1]^2$ has $\operatorname{Area}(\Delta) \le \frac{1}{2}$ (moving each vertex of $\Delta$ to a corner of $[0, 1]^2$ maximizing distance to the opposite side only increases area, and any triangle on corners of $[0, 1]^2$ has area $\frac{1}{2}$). Thus $\frac{1}{2} = \operatorname{Area}(S_L) \le \operatorname{Area}(\Delta) \le \frac{1}{2}$ forces $\operatorname{Area}(\Delta \setminus S_L) = 0$, hence $\Delta = S_L$ (both are compact convex sets), contradicting that $\Delta$ has at most $3$ extreme points while $S_L$ has $4$. Therefore $\operatorname{rank}_+(B_4) = 4$.

On the other hand, $M_4 = B_4 B_4^T = \frac{1}{8}\begin{pmatrix} 3&1&2&2\\1&3&2&2\\2&2&3&1\\2&2&1&3 \end{pmatrix}$ satisfies $M_{ii} = \frac{3}{8} = \frac{4-1}{4(4-2)}$ (exact equality in Theorem 2(2)), and admits the explicit $4 \times 3$ entrywise nonnegative CP factorization $M_4 = R_4 R_4^T$ with
$$R_4 = \frac{1}{2\sqrt{3}} \begin{pmatrix} 1 + \frac{\sqrt{3}}{2} & 1 - \frac{\sqrt{3}}{2} & 1 \\ 1 - \frac{\sqrt{3}}{2} & 1 + \frac{\sqrt{3}}{2} & 1 \\ \frac{3}{2} & \frac{3}{2} & 0 \\ \frac{1}{2} & \frac{1}{2} & 2 \end{pmatrix} \ge 0,$$
proving $\operatorname{cp-rank}(M_4) = \operatorname{rank}_+(M_4) = 3$.

*Proof of (ii).* Exact integer computation (verified in `verify_independent.py`) shows $\operatorname{Disc}(\chi_{A_{\mathrm{int}}}) > 0$ (eigenvalues $\approx -14117.65, -14100.16, 14107.67, 14110.14$), computes the exact rational mixing matrix $M = C / \operatorname{den}$ and null vector $w$ ($|P| = |N| = 2$), and certifies $\operatorname{rank}_+(M) = 3$ via an exact rational $4 \times 3$ by $3 \times 4$ factorization (and $\operatorname{cp-rank}(M) = 3$). To prove $\operatorname{rank}_+(B) = 4$, 60-digit exact algebraic root evaluation gives the four projected columns of $B$ in $Q_w = [0, 1]^2$:
$$p_{\mathrm{left}} = (x_1, y_1), \quad p_{\mathrm{right}} = (x_2, y_2), \quad p_{\mathrm{top}} = (x_3, y_3), \quad p_{\mathrm{bot}} = (x_4, y_4)$$
satisfying the strict bounds $x_1 < 0.0002$, $1 - x_2 < 0.0002$, $y_1, y_2 \in (0.48, 0.52)$, $y_4 < 0.012$, $1 - y_3 < 0.012$, and $x_3, x_4 \in (0.39, 0.61)$. Suppose for contradiction that a triangle $\Delta = \operatorname{conv}\{v_1, v_2, v_3\} \subseteq [0, 1]^2$ contains all four points, with vertices ordered $x(v_1) \le x(v_2) \le x(v_3)$. Then $x(v_1) \le x_1 < 0.0002$ and $x(v_3) \ge x_2 > 0.9998$.
- *Case A ($v_2$ lies on or above the line $v_1 v_3$):* Every point of $\Delta$ lies on or above line $v_1 v_3$, so at $x = x_4 \in (0.39, 0.61)$ we have $(1 - t) y(v_1) + t y(v_3) \le y_4 < 0.012$ with $t = \frac{x_4 - x(v_1)}{x(v_3) - x(v_1)} \in (0.389, 0.611)$. Since $y(v_1), y(v_3) \ge 0$, this yields $y(v_1), y(v_3) < \frac{0.012}{0.389} < 0.031$. Writing $p_{\mathrm{left}} = \sum_{k=1}^3 \alpha_k v_k$ ($\alpha_k \ge 0, \sum \alpha_k = 1$), we have $0.48 < y_1 \le \alpha_2 \cdot 1 + (1 - \alpha_2) \cdot 0.031$, hence $\alpha_2 > 0.463$, and therefore $\alpha_2 x(v_2) \le x_1 < 0.0002 \implies x(v_2) < 0.0005$. Applying the identical estimate to $p_{\mathrm{right}} = \sum_{k=1}^3 \beta_k v_k$ gives $\beta_2 > 0.463$ and $\beta_2(1 - x(v_2)) \le 1 - x_2 < 0.0002 \implies x(v_2) > 0.9995$, contradiction.
- *Case B ($v_2$ lies below the line $v_1 v_3$):* Replacing $y \mapsto 1 - y$ and using $p_{\mathrm{top}}$ in place of $p_{\mathrm{bot}}$ yields the identical contradiction $x(v_2) < 0.0005$ and $x(v_2) > 0.9995$.

Hence no triangle in $[0, 1]^2$ contains the four projected columns of $B$, so $\operatorname{rank}_+(B) = 4$. $\blacksquare$

### 5.2 Proposition 4b (Strategy B fails at $n = 8$: exact separation $\operatorname{rank}_+(M_8) = 6 < \operatorname{cp-rank}(M_8) = 8$)

**Proposition 4b.** Let
$$V_8 = \frac{1}{2} \begin{pmatrix}
 1 &  1 &  1 &  1 &  0 &  0 &  0 &  0 \\
 0 &  0 &  0 &  0 &  1 &  1 &  1 &  1 \\
 1 & -1 &  0 &  0 &  1 & -1 &  0 &  0 \\
 0 &  0 &  1 & -1 &  0 &  0 &  1 & -1 \\
 1 &  0 &  0 & -1 &  0 &  1 & -1 &  0 \\
 0 &  1 & -1 &  0 &  1 &  0 &  0 & -1 \\
 1 &  0 & -1 &  0 & -1 &  0 &  1 &  0 \\
 0 &  1 &  0 & -1 &  0 & -1 &  0 &  1
\end{pmatrix}.$$
Then $V_8 \in O(8)$, $B_8 = V_8^{\circ 2}$ is an $8 \times 8$ orthostochastic matrix of rank $5 \le 7$, and its Gram matrix
$$M_8 = B_8 B_8^T = \frac{1}{8}\left(J_8 + \bigoplus_{k=1}^4 \begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix}\right)$$
satisfies $\operatorname{rank}(M_8) = 5$, **$\operatorname{rank}_+(M_8) = 6 < 8$**, and **$\operatorname{cp-rank}(M_8) = 8 = n$**.

*Proof.* Direct integer arithmetic verifies $V_8 V_8^T = I_8$, $\operatorname{rank}(B_8) = 5$, and $16 M_8 = 2 A_8$ where $A_8 = 8 M_8$ has diagonal entries $2$, antipodal entries $(A_8)_{2k-1, 2k} = (A_8)_{2k, 2k-1} = 0$ ($k = 1, \dots, 4$), and all other entries $1$.

*Upper bound $\operatorname{rank}_+(M_8) \le 6$:* Using the $6$-vertex bipyramid over the regular tetrahedron inscribed in $[-1, 1]^4$, $16 M_8 = L_2 R_6$ with entrywise nonnegative integer matrices
$$L_2 = \begin{pmatrix}
1&1&0&0&0&0\\
0&0&1&1&0&0\\
1&0&1&0&0&0\\
0&1&0&1&0&0\\
1&0&0&1&0&0\\
0&1&1&0&0&0\\
0&0&0&0&2&0\\
0&0&0&0&0&2
\end{pmatrix}, \qquad
R_6 = \begin{pmatrix}
2&0&2&0&2&0&1&1\\
2&0&0&2&0&2&1&1\\
0&2&2&0&0&2&1&1\\
0&2&0&2&2&0&1&1\\
1&1&1&1&1&1&2&0\\
1&1&1&1&1&1&0&2
\end{pmatrix},$$
verified directly. (In fact $\operatorname{rank}_+(M_8) = 6$ because $M_8$ is the slack matrix of the pair $(\beta_4, [-1, 1]^4)$ whose minimal sandwiched polytope requires at least $6$ vertices, since any $5$-vertex $4$-simplex cannot contain the $8$ vertices of the $4$-dimensional cross-polytope $\beta_4$ inside $[-1, 1]^4$.)

*Exact lower bound $\operatorname{cp-rank}(M_8) = 8$:* Since $M_8 = B_8 B_8^T$ with $B_8 \in \mathbb{R}_{\ge 0}^{8 \times 8}$, $\operatorname{cp-rank}(M_8) \le 8$. Suppose $A_8 = 8 M_8 = \sum_{t=1}^r c_t c_t^T$ with nonzero $c_t \in \mathbb{R}_{\ge 0}^8$. Because $(A_8)_{2k-1, 2k} = 0$ for each $k = 1, \dots, 4$, each $c_t$ can have at most one nonzero coordinate in each pair $\{2k-1, 2k\}$, hence $|\operatorname{supp}(c_t)| \le 4$. By Cauchy-Schwarz,
$$(\mathbf{1}^T c_t)^2 \le |\operatorname{supp}(c_t)| \, \|c_t\|_2^2 \le 4 \|c_t\|_2^2.$$
Summing over $t = 1, \dots, r$ and using $\mathbf{1}^T A_8 \mathbf{1} = 64$ and $\operatorname{tr}(A_8) = 16$ gives
$$64 = \sum_{t=1}^r (\mathbf{1}^T c_t)^2 \le 4 \sum_{t=1}^r \|c_t\|_2^2 = 4 \operatorname{tr}(A_8) = 64.$$
Hence equality holds for every $t$: each $c_t$ has $|\operatorname{supp}(c_t)| = 4$ (one entry per pair $\{2k-1, 2k\}$) with all four nonzero entries equal to some $\alpha_t > 0$. Encode the support of $c_t$ by $\sigma_t \in \{-1, +1\}^4$ (with $\sigma_t(k) = +1$ if $2k-1 \in \operatorname{supp}(c_t)$ and $-1$ if $2k \in \operatorname{supp}(c_t)$), and define the probability distribution $p(\sigma) = \frac{1}{4}\sum_{t : \sigma_t = \sigma} \alpha_t^2 \ge 0$ on $\{-1, +1\}^4$ (noting $\sum_\sigma p(\sigma) = \frac{1}{4}\sum_t \alpha_t^2 = \frac{1}{16}\operatorname{tr}(A_8) = 1$). Then $A_8 = \sum_t c_t c_t^T$ is equivalent to the first- and second-moment conditions
$$\mathbb{E}_p[\sigma_k] = 0 \quad (1 \le k \le 4), \qquad \mathbb{E}_p[\sigma_k \sigma_l] = 0 \quad (1 \le k < l \le 4).$$
Fix any vertex $\tau \in \{-1, +1\}^4$ and let $s(\sigma) = \langle \tau, \sigma \rangle \in \{-4, -2, 0, +2, +4\}$. Then $\mathbb{E}_p[s] = 0$ and $\mathbb{E}_p[s^2] = 4$, so $\mathbb{E}_p[s(s + 2)] = 4$ and $\mathbb{E}_p[s(s - 2)] = 4$. Evaluating $s(s + 2)$ and $s(s - 2)$ on $\{-4, -2, 0, 2, 4\}$ (where $s = 4, 2, 0, -2, -4$ correspond to Hamming distances $d(\sigma, \tau) = 0, 1, 2, 3, 4$) yields
$$24 p(\tau) + 8 p(-\tau) + 8 \sum_{d(\sigma, \tau) = 1} p(\sigma) = 4, \qquad 8 p(\tau) + 24 p(-\tau) + 8 \sum_{d(\sigma, \tau) = 3} p(\sigma) = 4.$$
Dividing by $8$ gives
$$3 p(\tau) + p(-\tau) + \sum_{d(\sigma, \tau) = 1} p(\sigma) = \frac{1}{2}, \qquad p(\tau) + 3 p(-\tau) + \sum_{d(\sigma, \tau) = 3} p(\sigma) = \frac{1}{2}.$$
Let $P_{\mathrm{even}} = \sum_{\prod \sigma_k = +1} p(\sigma)$ and $P_{\mathrm{odd}} = \sum_{\prod \sigma_k = -1} p(\sigma)$ ($P_{\mathrm{even}} + P_{\mathrm{odd}} = 1$). Since vertices at Hamming distance $1$ or $3$ from $\tau$ are precisely all vertices of opposite parity to $\tau$, adding the two equations gives
$$4\bigl(p(\tau) + p(-\tau)\bigr) + P_{\mathrm{opp}(\tau)} = 1 = P_{\mathrm{same}(\tau)} + P_{\mathrm{opp}(\tau)} \implies p(\tau) + p(-\tau) = \frac{1}{4} P_{\mathrm{same}(\tau)}.$$
- *Case 1 ($P_{\mathrm{even}} > 0$ and $P_{\mathrm{odd}} > 0$):* Each of the $4$ even antipodal pairs $\{\tau, -\tau\}$ has positive mass $P_{\mathrm{even}}/4 > 0$, and each of the $4$ odd antipodal pairs has positive mass $P_{\mathrm{odd}}/4 > 0$; thus $|\operatorname{supp}(p)| \ge 4 + 4 = 8$.
- *Case 2 ($P_{\mathrm{odd}} = 0$, so $P_{\mathrm{even}} = 1$; symmetrically if $P_{\mathrm{even}} = 0$):* For every even $\tau$, the odd sums vanish, so $3 p(\tau) + p(-\tau) = p(\tau) + 3 p(-\tau) = \frac{1}{2}$, forcing $p(\tau) = \frac{1}{8}$ for all $8$ even vertices; thus $|\operatorname{supp}(p)| = 8$.

In both cases $r \ge |\operatorname{supp}(p)| \ge 8$, proving $\operatorname{cp-rank}(M_8) = 8$. $\blacksquare$

---

## 6. Exhaustive Exact Integer Verification Through Order $n = 10$

Running `audit_exact.cpp` with assertions enabled across all orders $3 \le n \le 10$ processes every connected unlabeled simple graph up to isomorphism (matching OEIS A000088 and A001349 identically at every order $2 \le n \le 10$, and matching [#4714](https://github.com/OpenRSI-Foundation/physics-commons/issues/4714)'s repeated-spectrum counts identically at every order $3 \le n \le 9$):

| Order $n$ | Unlabeled (A000088) | Connected (A001349) | Repeated spectrum | Simple spectrum | Bipartite (Thm 1) | Equal $D$-cols (Thm 1) | Double-star | Exact rational basis | Unresolved |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 4 | 2 | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| 4 | 11 | 6 | 3 | 3 | 1 | 2 | 0 | 0 | 0 |
| 5 | 34 | 21 | 10 | 11 | 3 | 8 | 0 | 0 | 0 |
| 6 | 156 | 112 | 58 | 54 | 4 | 42 | 2 | 6 | 0 |
| 7 | 1,044 | 853 | 314 | 539 | 20 | 378 | 24 | 117 | 0 |
| 8 | 12,346 | 11,117 | 3,798 | 7,319 | 27 | 4,048 | 254 | 2,990 | 0 |
| 9 | 274,668 | 261,080 | 51,609 | 209,471 | 293 | 83,755 | 3,200 | 122,223 | 0 |
| **10** | **12,005,168** | **11,716,571** | **1,716,267** | **10,000,304** | **529** | **2,613,605** | **64,763** | **7,321,407** | **0** |
| **Total (3..10)** | **12,293,431** | **11,989,762** | **1,772,060** | **10,217,702** | **878** | **2,701,858** | **68,243** | **7,446,743** | **0** |

**Corollary (Exact order lower bound).** No connected simple undirected unweighted graph on $3 \le n \le 10$ vertices with simple adjacency spectrum has $\operatorname{rank}_+(M) = n$. Any affirmative witness for PC-90548 must have at least **$n \ge 11$** vertices, be non-bipartite, have no nontrivial automorphisms or cospectral vertices, fail every bipartite spanning-tree transport criterion (Theorem 3), and satisfy $\max_i M_{ii} > \frac{n-1}{n(n-2)}$ (Theorem 2).

### Non-exhaustive supporting evidence for $n \ge 11$ and weighted matrices

In addition to the exhaustive exact proof for $3 \le n \le 10$, we conducted non-exhaustive numerical exploration over 418,444 sampled connected non-bipartite simple-spectrum graphs across orders $11 \le n \le 18$ (random Erdős-Rényi, multi-cluster barbells, perturbed cliques, odd-cycle bridges, perturbed Petersen graphs, asymmetric clique rings, and simulated annealing) as well as continuous adversarial optimization over arbitrary real symmetric zero-diagonal matrices with simple spectrum on orders $4 \le n \le 12$. Every tested instance admitted a numerical CP factorization of size at most $n - 1$. While not a proof for $n \ge 11$, this motivates the conjecture that $\operatorname{rank}_+(M) \le \operatorname{cp-rank}(M) \le n - 1$ holds for every simple-spectrum real symmetric zero-diagonal matrix of order $n \ge 3$ (and hence that the unrestricted answer to PC-90548 is negative).
