# Exact Distance $d = 20$ of the `[[740, 378]]` Pair-Partition CPM Code `PP37J5L20` (PC-090102)

## Main Result

**Theorem.** For the fixed `[[740, 378]]` pair-partition circulant permutation matrix (CPM) CSS code `PP37J5L20` (`PP_J5_L20_P37_S000_A001`) at $(J, L, P) = (5, 20, 37)$ defined by the frozen exponent file `PP37J5L20_n740_k378_d16to20.cpm` (SHA-256 `88f76bb4b0580c04d14df3c591edb2f2d342c8ed310d56881c75438347c7c288`), under $C(s)_{ab} = 1 \iff b \equiv a - s \pmod{37}$ and $H_X = (C(E_{ij}))$, $H_Z = (C(D_{ij}))$:

1. $\ker(H_X)$ and $\ker(H_Z)$ contain **no** nonzero binary vector (logical or stabilizer) of Hamming weight $\le 18$.
2. Both CSS sectors contain explicit nontrivial logical operators of Hamming weight $20$:
   $$v_X \in \ker(H_Z) \setminus \operatorname{row}(H_X), \quad |v_X| = 20; \qquad v_Z \in \ker(H_X) \setminus \operatorname{row}(H_Z), \quad |v_Z| = 20.$$
3. Therefore, the exact quantum distances and classical kernel distances satisfy
   $$d_X = 20, \qquad d_Z = 20, \qquad d = \min(d_X, d_Z) = 20,$$
   and `PP37J5L20` is an exact `[[740, 378, 20]]` CSS quantum LDPC code.

This resolves Physics Commons open problem **PC-090102** (previously bounded by $16 \le d \le 20$). All algebraic claims, upper-bound witnesses, MDS block-support determinants, depth-4 search partition completeness, negative transcript audits, positive boundary controls, and sanitizer/replay checks are independently verified offline by [`verify_all.py`](verify_all.py), [`audit_transcripts.py`](audit_transcripts.py), [`positive_controls.py`](positive_controls.py), and [`solve_pc90102.cpp`](solve_pc90102.cpp).

---

## 1. Code Specification, Coordinates, and Elementary Invariants

### 1.1 Input and Coordinate Convention

After the two header lines (`CPM_CSS_V1` and `PP_J5_L20_P37_S000_A001 37 20 5 5`), the frozen file `PP37J5L20_n740_k378_d16to20.cpm` specifies two $5 \times 20$ exponent matrices $E$ (rows $0$–$4$) and $D$ (rows $5$–$9$) with entries in $\mathbb{Z}_{37}$.

We index physical qubits in standard block-major zero-based order:
$$q = 37 j + b \in \{0, \dots, 739\}, \qquad j \in \{0, \dots, 19\}, \quad b \in \{0, \dots, 36\},$$
and checks by $(i, a)$ with block-row $i \in \{0, \dots, 4\}$ and intra-block offset $a \in \{0, \dots, 36\}$. For a shift matrix $M \in \{E, D\}$, the binary parity-check matrix $H(M) \in \mathbb{F}_2^{185 \times 740}$ has entry
$$H(M)_{(i, a),\,(j, b)} = C(M_{ij})_{ab} = \begin{cases} 1 & \text{if } b \equiv a - M_{ij} \pmod{37}, \\ 0 & \text{otherwise.} \end{cases}$$
Equivalently, qubit $q = (j, b)$ is incident to the unique check $c_i(q) = (b + M_{ij}) \bmod 37$ in each block-row $i \in \{0, \dots, 4\}$, and check $(i, a)$ is incident to the $20$ qubits $\operatorname{chk}_i(a, j) = (j,\, (a - M_{ij}) \bmod 37)$, one in each circulant block $j \in \{0, \dots, 19\}$.

Direct $\mathbb{F}_2$ verification (`verify_all.py`) confirms:
- $H_X H_Z^T = 0 \pmod 2$ (all $185 \times 185 = 34{,}225$ row inner products vanish; for every $(i, k) \in \{0,\dots,4\}^2$, the shift-difference multiset $\{(E_{ij} - D_{kj}) \bmod 37 : 0 \le j < 20\}$ partitions into $10$ pairs of multiplicity $2$).
- $\operatorname{rank}_{\mathbb{F}_2}(H_X) = \operatorname{rank}_{\mathbb{F}_2}(H_Z) = 181$, yielding $k = 740 - 181 - 181 = 378$.
- Every check row has weight $L = 20$ and every qubit column has weight $J = 5$.

### 1.2 Even Kernel Parity

**Lemma 1 (Even Weight).** *Every $v \in \ker(H_X) \cup \ker(H_Z)$ has even Hamming weight $|v|$.*

*Proof.* For any single block-row $i \in \{0,\dots,4\}$ of $H \in \{H_X, H_Z\}$, each column $q = (j, b)$ appears in exactly one row $(i, a)$ of block-row $i$, namely $a = (b + M_{ij}) \bmod 37$. Summing all $37$ rows of block-row $i$ over $\mathbb{F}_2$ therefore produces the all-ones vector $\mathbf{1}_{740} \in \operatorname{row}(H)$. For every $v \in \ker(H)$, $0 = \mathbf{1}_{740} \cdot v \equiv |v| \pmod 2$. $\square$

### 1.3 Girth $\ge 6$ and $\mathbb{F}_2$-Linearity of Row-Pair Hit Maps

**Lemma 2 (Zero 4-Cycles and Linear Hit Map).** *Let $H = H(M)$ for $M \in \{E, D\}$.*
1. *For every pair of distinct rows $0 \le r_1 < r_2 < 5$, the $20$ shift differences $(M_{r_2, j} - M_{r_1, j}) \bmod 37$ ($0 \le j < 20$) are pairwise distinct. Equivalently, the Tanner graphs of $H_X$ and $H_Z$ have zero 4-cycles (girth $\ge 6$).*
2. *Every nonzero $v \in \ker(H)$ has Hamming weight $|v| \ge 6$.*
3. *For distinct rows $i \neq k$, any check $a \in \mathbb{Z}_{37}$ in row $i$, and any subset $X \subseteq \mathbb{Z}_{37}$ of checks in row $k$, define the $20$-bit block indicator*
   $$\operatorname{hit}_{i,k}(a, X) = \big\{ j \in \{0,\dots,19\} : c_k(\operatorname{chk}_i(a, j)) \in X \big\}.$$
   *Then $\operatorname{hit}_{i,k}(a, X)$ depends only on $\operatorname{rotr}_{37}(X, a) = \{(x - a) \bmod 37 : x \in X\}$ and is $\mathbb{F}_2$-linear in $X$:*
   $$\operatorname{hit}_{i,k}(a, X \triangle Y) = \operatorname{hit}_{i,k}(a, X) \oplus \operatorname{hit}_{i,k}(a, Y).$$

*Proof.*
(1) A 4-cycle between rows $r_1 \neq r_2$ and distinct blocks $j_1 \neq j_2$ exists iff $M_{r_2, j_1} - M_{r_1, j_1} \equiv M_{r_2, j_2} - M_{r_1, j_2} \pmod{37}$; exhaustive check across all $\binom{5}{2} = 10$ row pairs in both $E$ and $D$ (`verify_all.py`) verifies $20$ distinct differences in every pair.
(2) Let $q_0 \in \operatorname{supp}(v)$. Its $5$ incident checks $(i, c_i(q_0))$ ($i = 0,\dots,4$) must each contain at least one additional qubit of $\operatorname{supp}(v) \setminus \{q_0\}$. By (1), the neighborhoods $N(i, c_i(q_0)) \setminus \{q_0\}$ are pairwise disjoint, forcing at least $1 + 5 = 6$ distinct qubits in $\operatorname{supp}(v)$.
(3) For $q = \operatorname{chk}_i(a, j)$, $c_k(q) = (a + M_{kj} - M_{ij}) \bmod 37$, so $c_k(q) \in X \iff \delta_{i,k}(j) := (M_{kj} - M_{ij}) \bmod 37 \in \operatorname{rotr}_{37}(X, a)$. By (1), the map $j \mapsto \delta_{i,k}(j)$ is injective from $\{0,\dots,19\}$ into $\mathbb{Z}_{37}$. Hence each single element $d \in \mathbb{Z}_{37}$ activates at most one bit $\operatorname{sb}_{i,k}(d) \subseteq \{0,\dots,19\}$ with pairwise disjoint singleton masks across $d \in \mathbb{Z}_{37}$, so
$$\operatorname{hit}_{i,k}(a, X) = \bigoplus_{d \in \operatorname{rotr}_{37}(X, a)} \operatorname{sb}_{i,k}(d),$$
which is $\mathbb{F}_2$-linear under symmetric difference $\triangle$. $\square$

---

## 2. MDS Block-Support Theorem over $\mathbb{F}_{2^{36}}$

**Theorem 1 (MDS Block-Support Bound).** *Every nonzero $v \in \ker(H_X) \cup \ker(H_Z)$ of Hamming weight $|v| < 37$ occupies at least $6$ distinct circulant blocks. In particular, its minimum occupied block index $j_0(v) = \min\{j \in \{0,\dots,19\} : v_j \neq 0\}$ satisfies $0 \le j_0(v) \le 14$.*

*Proof.* Since $P = 37$ is prime and $2$ is a primitive root modulo $37$ ($\operatorname{ord}_{37}(2) = 36$, verified directly in `verify_all.py`), the cyclotomic polynomial $\Phi_{37}(x) = \sum_{t=0}^{36} x^t$ is irreducible over $\mathbb{F}_2$. By the Chinese Remainder Theorem,
$$R = \mathbb{F}_2[x]/(x^{37} - 1) \cong \mathbb{F}_2[x]/(x - 1) \times \mathbb{F}_2[x]/(\Phi_{37}(x)) \cong \mathbb{F}_2 \times \mathbb{F}_{2^{36}}.$$
Represent each block $v_j \in \mathbb{F}_2^{37}$ as a polynomial $v_j(x) = \sum_{b=0}^{36} v_{j,b} x^b \in R$ and let $\bar{v}_j = v_j(x) \bmod \Phi_{37}(x) \in \mathbb{F}_{2^{36}}$. Since $(C(s) v_j)_a = v_{j,\, (a-s)\bmod 37}$ corresponds to multiplication by $x^s$ in $R$, the parity-check system $H(M) v^T = 0$ projects onto $\mathbb{F}_{2^{36}}$ as
$$\widetilde{M}\,\bar{v}^T = 0, \qquad \widetilde{M}_{ij} = x^{M_{ij}} \bmod \Phi_{37}(x) \in \mathbb{F}_{2^{36}}.$$
Exact evaluation of all $\binom{20}{5} = 15{,}504$ five-by-five determinants of $\widetilde{M}$ over $\mathbb{F}_{2^{36}}$ (performed via exact $2 \times 2$ / $3 \times 3$ Laplace expansion in `verify_all.py`) establishes that every $5 \times 5$ submatrix of both $\widetilde{E}$ and $\widetilde{D}$ is invertible over $\mathbb{F}_{2^{36}}$ (i.e., both $\widetilde{E}$ and $\widetilde{D}$ are MDS matrices over $\mathbb{F}_{2^{36}}$).

Now suppose $v \in \ker(H) \setminus \{0\}$ occupies at most $5$ circulant blocks, contained in some $5$-element subset $S \subset \{0,\dots,19\}$. Then $\widetilde{M}_S \bar{v}_S^T = 0$ over $\mathbb{F}_{2^{36}}$, which implies $\bar{v}_S = 0$ since $\det(\widetilde{M}_S) \neq 0$. Consequently, for every $j \in \{0,\dots,19\}$, $\Phi_{37}(x) \mid v_j(x)$ in $\mathbb{F}_2[x]/(x^{37}-1)$, so $v_j \in \{0, \mathbf{1}_{37}\}$. Since $v \neq 0$, at least one block has weight $37$ (in fact at least two blocks by Lemma 1, giving $|v| \ge 74$), contradicting $|v| < 37$. Therefore $v$ occupies at least $6$ distinct blocks, and hence $j_0(v) \le 20 - 6 = 14$. $\square$

---

## 3. Upper Bounds: Explicit Weight-20 Logical Witnesses

Both sectors admit explicit nontrivial logical operators of Hamming weight $20$, each placing exactly one qubit in each of the $20$ circulant blocks. In zero-based coordinates $q = 37 j + b$:

### 3.1 $X$-Logical Witness ($v_X \in \ker(H_Z) \setminus \operatorname{row}(H_X)$, weight $20$)

- Block–shift support $(j, b)$:
  `(0,9) (1,8) (2,19) (3,22) (4,29) (5,7) (6,20) (7,35) (8,15) (9,24) (10,4) (11,22) (12,11) (13,6) (14,5) (15,14) (16,1) (17,24) (18,18) (19,31)`
- Zero-based physical support $q = 37 j + b$:
  ```text
  9 45 93 133 177 192 242 294 311 357 374 429 455 487 523 569 593 653 684 734
  ```
- Direct check (`verify_all.py`): $|v_X| = 20$, $H_Z v_X^T = 0 \pmod 2$, and $\operatorname{rank}_{\mathbb{F}_2}([H_X; v_X]) = 182 = \operatorname{rank}_{\mathbb{F}_2}(H_X) + 1$. Thus $v_X \in \ker(H_Z) \setminus \operatorname{row}(H_X)$, proving $d_X \le 20$.

(An independent second orbit $v_X'$ at `5 71 77 137 175 195 239 274 323 362 403 439 448 498 530 563 620 661 675 706` is also verified in `verify_all.py`.)

### 3.2 $Z$-Logical Witness ($v_Z \in \ker(H_X) \setminus \operatorname{row}(H_Z)$, weight $20$)

- Block–shift support $(j, b)$:
  `(0,4) (1,30) (2,13) (3,27) (4,12) (5,22) (6,12) (7,17) (8,18) (9,13) (10,35) (11,27) (12,26) (13,1) (14,8) (15,36) (16,27) (17,7) (18,10) (19,13)`
- Zero-based physical support $q = 37 j + b$:
  ```text
  4 67 87 138 160 207 234 276 314 346 405 434 470 482 526 591 619 636 676 716
  ```
- Direct check (`verify_all.py`): $|v_Z| = 20$, $H_X v_Z^T = 0 \pmod 2$, and $\operatorname{rank}_{\mathbb{F}_2}([H_Z; v_Z]) = 182 = \operatorname{rank}_{\mathbb{F}_2}(H_Z) + 1$. Thus $v_Z \in \ker(H_X) \setminus \operatorname{row}(H_Z)$, proving $d_Z \le 20$.

---

## 4. Exact Lower Bound: Complete Exclusion of Weight $\le 18$ in Both Sectors

Because Lemma 1 excludes all odd weights and Lemma 2(2) excludes weights $2$ and $4$, proving $d_X \ge 20$ and $d_Z \ge 20$ reduces to proving that for each $H \in \{H_X, H_Z\}$ and every even weight $W \in \{6, 8, 10, 12, 14, 16, 18\}$, $\ker(H)$ contains no nonzero vector of weight $\le W$. In fact, we execute the complete exact search independently for every $W \in \{6, 8, 10, 12, 14, 16, 18\}$ in both sectors.

### 4.1 Canonical Symmetry Breaking and Complete Depth-4 Root Partition

Fix $H \in \{H_X, H_Z\}$ and an even search ceiling $W \in \{6, 8, 10, 12, 14, 16, 18\}$. Suppose $v \in \ker(H) \setminus \{0\}$ has even weight $W_0$ with $6 \le W_0 \le W$.

1. **Minimum block and $\mathbb{Z}_{37}$ shift normalization:** By Theorem 1, $j_0 = \min\{j : v_j \neq 0\} \in \{0,\dots,14\}$. Because $H$ is invariant under simultaneous cyclic shifts $(j, b) \mapsto (j, (b + \delta) \bmod 37)$ for all $\delta \in \mathbb{Z}_{37}$, shifting by $-b^* \pmod{37}$ for some $(j_0, b^*) \in \operatorname{supp}(v)$ yields a kernel vector $v' \in \ker(H)$ of the same weight $W_0$ with $q_0 = (j_0, 0) \in \operatorname{supp}(v')$ and $\operatorname{supp}(v') \subseteq \{q : \text{block}(q) \ge j_0\}$. All qubits in blocks $0, \dots, j_0 - 1$ are forbidden.
2. **First two check neighbors ($q_1, q_2$):** Let $a_0 = c_0(q_0)$ and $a_1 = c_1(q_0)$. Since $(0, a_0)$ has even degree $\ge 2$ in $v'$ and $\operatorname{chk}_0(a_0, j_0) = q_0$, there is a unique smallest block $j_1 \in \{j_0 + 1, \dots, 19\}$ with $q_1 = \operatorname{chk}_0(a_0, j_1) \in \operatorname{supp}(v')$; every intermediate qubit $\operatorname{chk}_0(a_0, j)$ for $j_0 < j < j_1$ is absent from $v'$ and is added to the forbidden set $F$. Likewise, $(1, a_1)$ has even degree $\ge 2$ in $v'$. By Lemma 2(1) (no 4-cycles), $N(0, a_0) \cap N(1, a_1) = \{q_0\}$, so neither $q_1$ nor any previously forbidden qubit from $N(0, a_0)$ lies in $N(1, a_1)$. Hence there is a unique smallest block $j_2 \in \{j_0 + 1, \dots, 19\}$ with $q_2 = \operatorname{chk}_1(a_1, j_2) \in \operatorname{supp}(v')$, and every $\operatorname{chk}_1(a_1, j)$ for $j_0 < j < j_2$ is added to $F$.
3. **Fourth qubit ($q_3$):** Since $W_0 \ge 6 > 3$, the syndrome $U^{(3)}$ of $\{q_0, q_1, q_2\}$ is nonzero. Let `brow` be the smallest-index row with minimum positive syndrome weight $|U^{(3)}_i|$, and let $a_b = \min U^{(3)}_{\text{brow}}$. Since $( \text{brow}, a_b)$ is unsatisfied, $\operatorname{supp}(v') \setminus \{q_0, q_1, q_2\}$ contains at least one unforbidden qubit in $N(\text{brow}, a_b)$ (including possibly a second qubit in block $j_0$, so $j_3$ starts at $j_0$, not $j_0 + 1$). Taking the smallest such block $j_3 \ge j_0$ fixes $q_3 = \operatorname{chk}_{\text{brow}}(a_b, j_3)$ and adds all earlier unforbidden neighbors of $(\text{brow}, a_b)$ to $F$.

This produces $\sum_{j_0=0}^{14}(19 - j_0) = 180$ deterministic groups $(j_0, j_1)$ and exactly $36{,}000$ depth-4 root tasks for each sector (`verify_all.py` independently reconstructs all $180$ per-group task counts and verifies exact equality with every transcript row). Every canonical kernel vector of weight $6 \le W_0 \le W$ belongs to at least one root task (with multiplicity equal to the number of occupied positions in block $j_0$, never zero).

### 4.2 Per-Row Slack Invariant and Zero-Slack Monotonicity

At any search node after placing $t$ distinct qubits, let $r = W - t$ be the remaining weight budget, let $U_0, \dots, U_4 \subseteq \mathbb{Z}_{37}$ be the current odd-syndrome bitmasks with sizes $u_i = |U_i|$, and let $F$ be the set of forbidden qubits. Any valid completion $R \subseteq \{0,\dots,739\} \setminus F$ of size $r_{\text{act}} = W_0 - t \le r$ (with $r_{\text{act}} \equiv r \equiv u_i \pmod 2$) satisfies:

**Lemma 3 (Per-Row Slack Monotonicity and Zero-Slack Restriction).**
1. *For every $i \in \{0,\dots,4\}$, $u_i \le r_{\text{act}} \le r$. If $u_i > r$ for any $i$, no completion exists.*
2. *Define the row slack $s_i = (r - u_i)/2 \in \mathbb{Z}_{\ge 0}$. Upon adding any qubit $q$, the updated slack $s_i'$ satisfies*
   $$s_i' = \begin{cases} s_i & \text{if } c_i(q) \in U_i, \\ s_i - 1 & \text{if } c_i(q) \notin U_i. \end{cases}$$
   *Hence $s_i$ is monotonically non-increasing along every root-to-leaf path.*
3. *Let $Z = \{i \in \{0,\dots,4\} : u_i = r\} = \{i : s_i = 0\}$ be the set of zero-slack rows. Whenever $Z \neq \emptyset$:*
   - *$r_{\text{act}} = r$ is forced (since $r \ge r_{\text{act}} \ge u_i = r$ for $i \in Z$).*
   - *Every remaining qubit $q \in R$ must satisfy $c_k(q) \in U_k$ for all $k \in Z$.*
   - *For every $k \in Z$, the map $q \mapsto c_k(q)$ is a bijection from $R$ onto $U_k$; in particular, no two qubits in $R$ may share a check in any row $k \in Z$.*

*Proof.* Each qubit in $R$ toggles exactly one check in row $i$. To cancel all $u_i$ odd checks in $U_i$, $R$ must contain at least $u_i$ qubits, proving (1). Adding a qubit decreases $r$ by $1$ and changes $u_i$ by $-1$ if $c_i(q) \in U_i$ or $+1$ otherwise, proving (2). If $s_k = 0$, any qubit with $c_k(q) \notin U_k$ would yield $s_k' = -1 < 0$, which is impossible by (1); once $q$ toggles $c_k(q)$ off, $c_k(q) \notin U_k'$ while $s_k' = 0$ persists, forbidding any subsequent qubit from touching $c_k(q)$. $\square$

### 4.3 Two-Row Ping-Pong Branching (Zero-Slack Rushing)

At any non-terminal node with $|U| > 0$, branching on any unsatisfied check $(i, a)$ with $a \in U_i$ is exact: every valid completion $R$ must contain at least one allowed qubit $q \in N(i, a) \setminus F$ satisfying $c_k(q) \in U_k$ for all $k \in Z$. Enumerating all such valid candidates $q^{(1)}, \dots, q^{(m)}$ and adding $q^{(1)}, \dots, q^{(s-1)}$ to $F$ before recursing on $q^{(s)}$ partitions all valid completions disjointly; if $m = 0$ for any $(i, a)$ with $a \in U_i$, no completion exists.

The key algorithmic breakthrough enabling exact $W = 18$ exclusion is **zero-slack rushing (2-row ping-pong)**: whenever $|Z| \le 1$, the solver selects the unsatisfied check with fewest valid candidates inside the nonzero non-zero-slack row `brow` minimizing $u_{\text{brow}}$. Starting from $q_0$, this keeps two rows alternating at $u \in \{0, 1, 2\}$ while increasing $u_k$ by $+1$ per step in the remaining three rows. Consequently, three rows simultaneously hit $u_k = r$ (zero slack) at the theoretical minimum depth $t = W/2$ ($t = 9$ for $W = 18$), rather than at $t \approx \frac{5}{8} W$ under balanced MRV branching. At $t = W/2$, any unsatisfied check in rows $0, 1$ has expected valid candidate count $20 \cdot ((W/2)/37)^3$ ($0.287$ at $W = 18$), immediately pruning the vast majority of branches.

### 4.4 Exactness of the $\mathbb{F}_2$-Linear Delta-XOR Pre-Filter

At a branching node $(r, U)$ with $Z = \{k : u_k = r\}$ and $S_1 = \{k : u_k = r - 2\}$, whenever $|Z \cup S_1| \ge 2$ and the chosen check $(\text{best\_row}, \text{best\_a})$ has at least $2$ candidates, the solver selects up to two other distinct currently unsatisfied checks $(i'_p, a'_p) \in U \setminus \{(\text{best\_row}, \text{best\_a})\}$ and precomputes $\text{bh}[p][k] = \operatorname{hit}_{i'_p, k}(a'_p, U_k) \cap \{j \ge j_0\}$ for each $k \in (Z \cup S_1) \setminus \{i'_p\}$.

For each candidate qubit $q \in N(\text{best\_row}, \text{best\_a})$:
1. A row $k \in Z \cup S_1$ satisfies $u_k' = r - 1$ (zero slack in the child state $U' = U \oplus N(q)$) whenever $k \in Z$ (since $q$ necessarily hits $U_k$) or $k \in S_1$ and $c_k(q) \notin U_k$. Let $Z'(q)$ denote this set of guaranteed child zero-slack rows.
2. Provided $(i'_p, a'_p)$ is not cancelled by $q$ (automatic if $i'_p = \text{best\_row}$ since $a'_p \neq \text{best\_a}$, and checked explicitly via $c_{i'_p}(q) \neq a'_p$ otherwise), $(i'_p, a'_p)$ remains unsatisfied in $U'$.
3. By Lemma 2(3), for every $k \in Z'(q) \setminus \{i'_p\}$,
   $$\operatorname{hit}_{i'_p, k}(a'_p, U'_k) \cap \{j \ge j_0\} = \big(\text{bh}[p][k] \oplus \operatorname{sb}_{i'_p, k}((c_k(q) - a'_p) \bmod 37)\big) \cap \{j \ge j_0\}.$$
4. If the intersection of these $20$-bit masks over $k \in Z'(q) \setminus \{i'_p\}$ is empty, then $(i'_p, a'_p)$ has zero valid candidates in blocks $\ge j_0$ in the child state, so no completion exists and the child is soundly pruned (`pk++`).

As a direct numerical sanity check, disabling the pre-filter (`pre = 0`) on $H_X$ at $W = 16$ produces `11,943,277,018` main nodes and `23,974,476` sub-solver nodes, matching `nodes + pk = 7,346,707,073 + 4,596,569,945 = 11,943,277,018` and `sub = 23,974,476` to the exact single node.

### 4.5 Exactness of the 64-Bit Zero-Slack Subset Sub-Solver (`SubSolver`)

Whenever $|Z| \ge 2$:
1. The solver first verifies that every unsatisfied check $(i, a)$ in every non-zero-slack row $i \notin Z$ has at least one unforbidden candidate in blocks $\ge j_0$ hitting $U_k$ for all $k \in Z$; otherwise it prunes immediately.
2. Fixing $z_0 = \min Z$, it sweeps the $r$ checks $a \in U_{z_0}$ to enumerate the complete set
   $$V_{\text{valid}} = \big\{ q \notin F : \text{block}(q) \ge j_0 \text{ and } c_k(q) \in U_k \text{ for all } k \in Z \big\}.$$
   If any $a \in U_{z_0}$ has zero candidates in $V_{\text{valid}}$, it prunes immediately.
3. By Lemma 3(3), every remaining qubit of any valid completion in this subtree must lie in $V_{\text{valid}}$, and $r_{\text{act}} = r$. If $|V_{\text{valid}}| \le 64$ (falling back cleanly to the main DFS if $|V_{\text{valid}}| > 64$), the solver checks $|V_{\text{valid}}| \ge r$ and that every currently unsatisfied check in all $5$ rows is covered by at least one element of $V_{\text{valid}}$; it then solves the remaining exact-cover subproblem in a 64-bit bitmask `active` over $V_{\text{valid}}$:
   - Whenever any additional row $k \notin Z$ attains $u_k = r$, $k$ is added to $Z$ and `active` is restricted to elements of $V_{\text{valid}}$ hitting $U_k$.
   - If $|\text{active}| < r$, no completion exists (since $r_{\text{act}} = r$).
   - If any unsatisfied check in any row has zero active covers, it prunes; if it has a unique active cover `idx`, that qubit is forced in-place; otherwise it branches disjointly on the active covers of a minimum-degree check.
   - Whenever a qubit `idx` is selected, bit `idx` is cleared from `active`, and for every $k \in Z$ all elements of $V_{\text{valid}}$ sharing check $c_k(q_{\text{idx}})$ are cleared from `active` (sound by Lemma 3(3)).

---

## 5. Complete Computational Results and Independent Audit

The exact C++20/OpenMP solver [`solve_pc90102.cpp`](solve_pc90102.cpp) was executed across all even weights $W \in \{6, 8, 10, 12, 14, 16, 18\}$ in both sectors ($H_X$ excluding $Z$-sector kernel vectors, $H_Z$ excluding $X$-sector kernel vectors), recording deterministic 180-group transcripts under [`transcripts/`](transcripts/):

| Sector | Kernel | $W$ | Groups | Root Tasks | Main Nodes (`nodes`) | Pre-Filtered (`pk`) | Effective (`nodes + pk`) | Sub-Solver (`sub`) | Hits | Transcript |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $Z$ | $\ker H_X$ | 6 | 180 | 36,000 | 36,000 | 0 | 36,000 | 0 | **0** | [`tr_Hx_W6.txt`](transcripts/tr_Hx_W6.txt) |
| $X$ | $\ker H_Z$ | 6 | 180 | 36,000 | 36,000 | 0 | 36,000 | 0 | **0** | [`tr_Hz_W6.txt`](transcripts/tr_Hz_W6.txt) |
| $Z$ | $\ker H_X$ | 8 | 180 | 36,000 | 36,276 | 202 | 36,478 | 0 | **0** | [`tr_Hx_W8.txt`](transcripts/tr_Hx_W8.txt) |
| $X$ | $\ker H_Z$ | 8 | 180 | 36,000 | 36,273 | 213 | 36,486 | 6 | **0** | [`tr_Hz_W8.txt`](transcripts/tr_Hz_W8.txt) |
| $Z$ | $\ker H_X$ | 10 | 180 | 36,000 | 609,198 | 56,672 | 665,870 | 94 | **0** | [`tr_Hx_W10.txt`](transcripts/tr_Hx_W10.txt) |
| $X$ | $\ker H_Z$ | 10 | 180 | 36,000 | 609,021 | 57,173 | 666,194 | 75 | **0** | [`tr_Hz_W10.txt`](transcripts/tr_Hz_W10.txt) |
| $Z$ | $\ker H_X$ | 12 | 180 | 36,000 | 11,038,670 | 2,556,465 | 13,595,135 | 6,605 | **0** | [`tr_Hx_W12.txt`](transcripts/tr_Hx_W12.txt) |
| $X$ | $\ker H_Z$ | 12 | 180 | 36,000 | 10,980,374 | 2,542,596 | 13,522,970 | 5,553 | **0** | [`tr_Hz_W12.txt`](transcripts/tr_Hz_W12.txt) |
| $Z$ | $\ker H_X$ | 14 | 180 | 36,000 | 255,864,286 | 122,100,858 | 377,965,144 | 374,776 | **0** | [`tr_Hx_W14.txt`](transcripts/tr_Hx_W14.txt) |
| $X$ | $\ker H_Z$ | 14 | 180 | 36,000 | 252,206,266 | 121,304,371 | 373,510,637 | 333,127 | **0** | [`tr_Hz_W14.txt`](transcripts/tr_Hz_W14.txt) |
| $Z$ | $\ker H_X$ | 16 | 180 | 36,000 | 7,346,707,073 | 4,596,569,945 | 11,943,277,018 | 23,974,476 | **0** | [`tr_Hx_W16.txt`](transcripts/tr_Hx_W16.txt) |
| $X$ | $\ker H_Z$ | 16 | 180 | 36,000 | 7,192,348,315 | 4,544,227,706 | 11,736,576,021 | 21,907,115 | **0** | [`tr_Hz_W16.txt`](transcripts/tr_Hz_W16.txt) |
| $Z$ | $\ker H_X$ | 18 | 180 | 36,000 | 274,654,453,723 | 189,564,858,979 | 464,219,312,702 | 1,659,489,266 | **0** | [`tr_Hx_W18.txt`](transcripts/tr_Hx_W18.txt) |
| $X$ | $\ker H_Z$ | 18 | 180 | 36,000 | 268,188,666,713 | 186,528,125,945 | 454,716,792,658 | 1,552,914,239 | **0** | [`tr_Hz_W18.txt`](transcripts/tr_Hz_W18.txt) |

### Independent Controls and Verification Summary

1. **Bit-exact replay & sanitizers (`verify_all.py --ubsan --replay-w16`):** Recompiling `solve_pc90102.cpp` in a fresh temporary directory with `-fsanitize=undefined,address` passes both sectors at $W = 12$ with zero sanitizer warnings and bit-exact transcript equality; optimized `-O3 -march=native` replay reproduces all $12$ transcripts for $W \le 16$ bit-for-bit. Thread-count determinism was also confirmed bit-identically across `OMP_NUM_THREADS = 88, 128, 176`.
2. **Positive boundary controls (`positive_controls.py`):** Six deterministic planted girth-6 $5 \times 20, P = 37$ test instances—spanning $W = 12, 14, 16$, maximum check degree $2$ and $4$ (including a degree-4 check in the ping-pong start row $0$), multi-bit-per-block codewords (2 bits in block $1$ and 2 bits in block $4$), and smaller-weight recovery inside a larger-$W$ run—are passed to the unmodified `solve_pc90102` binary. Every planted codeword is recovered with exact support and exact canonical multiplicity.
3. **Negative transcript mutation audit (`audit_transcripts.py`):** All $14$ stored transcripts are subjected to systematic corruption of every header field and every row (row deletion, row duplication, and $+1$ perturbation of every integer field across all $180$ rows), confirming 100% rejection of all malformed variants.

Combining the complete two-sided exclusion through weight $18$ with the explicit weight-20 logical operators in Section 3 completes the proof that $d_X = d_Z = d = 20$. $\blacksquare$
