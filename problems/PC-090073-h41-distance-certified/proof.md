# H41 · Exact Weight-24 Enumerator, Minimum-Weight Logical Class Count, and Dual-Engine Proof of $d_X = d_Z = 24$

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

## 1. Statement and Relationship to Prior Work

For the fixed [PC-90073](https://github.com/OpenRSI-Foundation/physics-commons/issues/1141) instance (`LS-H41-3X8.json`, SHA-256 `2606c1e5011aba024c57aef9c5a29422eb0cd25f32504a41abaa6b664317d910`, `[[2993, 1025]]` cyclic lifted product over $R = \mathbb F_2[x]/(x^{41}-1)$ under ideal syndrome measurement and physical Hamming weight), we establish:

1. **Exact distance (independently re-certified by two distinct engines).** Both sector logical distances are $d_X = d_Z = d = 24$.
2. **Exact weight-24 enumerator of the classical $[328, 205]$ kernel $C = \ker A$ (new result settling the open question of #2043).** Exhaustive canonical-ownership enumeration of every profile of total weight $23$ and $24$ yields exact values

   $$C_{24} = 615 = 41 \cdot 15,$$

   with zero nonzero codewords of weight $1 \le w \le 23$. Thus the 15 cyclic orbits previously discovered by randomized information-set decoding in #1740 are **complete**.
3. **Exact minimum-weight logical class count per sector.** By the finite mixed-support quantum reduction (replayed self-containedly from `spectrum/run.sh`), in **each** CSS sector ($X$ and $Z$ separately), the exact count of nonidentity logical classes attaining minimum representative weight $24$ is

   $$8 C_{24} = 4{,}920,$$
   each with a **unique** representative through weight $24$ supported on a single light row. All 984 stabilizer rows (369 of weight 20, 615 of weight 21) vanish in the logical quotient, and the quotient span of all minimum-weight classes has exact dimension **1,020** (while the 615 classical words span dimension **204** of the 205-dimensional code $C$—every codeword of weight 24 satisfies the single even parity functional $\sum_{i=3}^7 c_i(1) = 0$).

**Relation to earlier submissions.**
- [#1141](https://github.com/OpenRSI-Foundation/physics-commons/issues/1141): Problem proposal defining the fixed H41 matrix and metric.
- [#1724](https://github.com/OpenRSI-Foundation/physics-commons/issues/1724): Exact distance $18$ for the sister `[[2970, 1188]]` H33 lifted product introducing cyclic-determinant meet in the middle.
- [#1740](https://github.com/OpenRSI-Foundation/physics-commons/issues/1740): Established $20 \le d \le 24$ (and $13 \le d(C) \le 24$), the complete mixed-support quantum reduction `spectrum/`, the explicit 615 classical words (4,920 classes/sector, span 1,020), and the reduction of the minimum logical class count to $8 C_{24}$.
- [#2043](https://github.com/OpenRSI-Foundation/physics-commons/issues/2043): Proved $d_X = d_Z = d = 24$ via classical exclusion through weight $23$ using a two-stage Bloom filter and cyclotomic factor $m_1(x)$, and explicitly left the exact value of $C_{24}$ open.

This package upgrades #2043 in three ways: (i) it **determines the exact integer $C_{24}$ and exact class count $8 C_{24}$**, archiving every canonical cyclic orbit representative in `c24_orbits.txt`; (ii) it independently re-certifies $d = 24$ and $C_{24}$ using **two completely independent C++20 engines**—Engine 1 (`solver_bloom.cpp`: $m_1(x)$, descending high-pivot lifts, $K = 4096$ two-stage Bloom filter, largest-block anchor) and Engine 2 (`solver_radix.cpp`: clean-room zero-Bloom deterministic LSD radix-sort + two-pointer merge, complementary factor $m_2(x)$, ascending low-pivot lifts, smallest-block anchor); and (iii) it provides a self-contained theorem-by-theorem formal proof of cyclic-determinant alignment, zero-loss filtering, radix-merge exactness, and unique canonical profile ownership.

## 2. Code Construction and Reduction to $C$

Let $R = \mathbb F_2[x]/(x^{41}-1)$ with involution $a^*(x) = a(x^{-1})$ and $J = \sum_{t=0}^{40} x^t$. The $3 \times 8$ polynomial check matrix $A = (a_0, \ldots, a_7)$ is stored column-by-column as 41-bit masks in `columns.txt` (identical to #1740 and #2043, verified against `spectrum/instance.py`). Multiplication by $x$ acts as cyclic left rotation by 1 bit modulo $41$. Expanding $A$ to $\mathbb F_2$ produces a $123 \times 328$ parity-check matrix of full rank $123$; its kernel $C = \ker A$ is a $[328, 205]$ binary code. Moreover $A(1) = (I_3 \mid 0)$, so every $c \in C$ with block weight vector $p = (p_0, \ldots, p_7) \in \{0, \ldots, 41\}^8$ satisfies $p_0 \equiv p_1 \equiv p_2 \equiv 0 \pmod 2$.

A physical $X$ word decomposes into light array $U \in R^{8 \times 8}$ and heavy array $Y \in R^{3 \times 3}$. The $H_Z$ check equations are $\sum_{i=0}^7 A_{ki} U_{ji} = \sum_{r=0}^2 A_{rj}^* Y_{rk}$. The verified sector-exchange permutation (`spectrum/instance.py`) transposes both arrays and swaps $H_X$ with $H_Z$ up to row order.

**Theorem 1 (Quantum-to-classical reduction, `spectrum/run.sh`).** Using only $13 \le d(C) \le 24$ (independently checked in `spectrum/classical.cpp`):
1. Every nonzero word in $\ker H_Z$ of Hamming weight $\le 24$ with $Y \ne 0$ is one of the 984 distinct rows of $H_X$ (369 of weight 20 and 615 of weight 21), hence vanishes in $\ker H_Z / \operatorname{im} H_X$.
2. Every nonzero word in $\ker H_Z$ of weight $\le 24$ with $Y = 0$ satisfies $U \in C^8$ and occupies at most one light row (since $2 \cdot 13 = 26 > 24$).
3. Any stabilizer in $\operatorname{im} H_X$ supported on at most two light rows has every light block in $\{0, J\}$. Since $C$ contains no nonzero word supported in a single block (except $J$, weight 41) or in one block plus $\le 3$ bits outside it, no single-row word of weight $\le 24$ is a stabilizer, and no two distinct single-row words of weight $\le 24$ (same or different rows) lie in the same stabilizer coset.
4. Consequently $d_X = d_Z = d(C)$, and if $C_w = 0$ for $1 \le w \le 23$, then each CSS sector has **exactly** $8 C_{24}$ nonidentity logical classes of minimum weight $24$, each possessing a unique representative through weight $24$. Their quotient span equals $1{,}020$ (bounded above by the common kernel of five parity functionals $\pi_j(U, Y) = \sum_{i=3}^7 U_{ji}(1)$, $3 \le j \le 7$, and attained below by the explicit 615-word subset already verified in `spectrum/classes.py`).

**Note on $8 C_{24}$:** For each $c \in C$ of weight $24$ and each row index $j \in \{0, \ldots, 7\}$, placing $c$ in row $j$ with all other rows and $Y$ zero defines a valid codeword $u^{(j,c)} \in \ker H_Z$ of weight $24$. Part 3 proves the map $(j, c) \mapsto u^{(j,c)} + \operatorname{im} H_X$ is injective and avoids $0$, and Parts 1–2 prove it is surjective onto all nonidentity classes having a representative of weight $\le 24$. Thus the exact count is $8 C_{24}$.

## 3. Canonical Profile Ownership and Complete Covering Schedule

For any binary word $c \in \mathbb F_2^{328}$ with block weights $p(c) = (p_0, \ldots, p_7)$, call $p(c)$ **admissible** if $p_0, p_1, p_2$ are even. Define the **canonical free pair** $\Phi(p) = (f, g)$ with $0 \le f < g < 8$ as the two indices attaining the largest weights in $p$, breaking ties by smaller index, then ordered $f < g$. Let the **exterior weight vector** be $e(p) = (e_0, \ldots, e_7)$ with $e_f = e_g = 0$ and $e_i = p_i$ for $i \notin \{f, g\}$.

**Theorem 2 (Complete cover and unique canonical ownership).**
1. **Exact profile enumeration.** The number of admissible profiles of total weight $w$ is

   $$N(w) = \sum_{j=0}^{\lfloor w/2 \rfloor} \binom{j+2}{2} \binom{w - 2j + 4}{4},$$

   since choosing $p_0 + p_1 + p_2 = 2j$ gives $\binom{j+2}{2}$ triples of even nonnegative integers, and choosing the remaining five coordinates summing to $w - 2j$ gives $\binom{w-2j+4}{4}$ weak compositions.
2. **Padding sufficiency.** For any admissible profile $p$ with total weight $w \le 24$, let $w^{\ast} = 24$ if $w$ is even and $w^{\ast} = 23$ if $w$ is odd. Adding $w^{\ast} - w$ (even, nonnegative) to the first maximum-weight coordinate of $p$ produces an admissible profile $p^{\ast}$ of total weight $w^{\ast} \in \{23, 24\}$ with $\Phi(p^{\ast}) = \Phi(p)$ and $e(p^{\ast}) = e(p)$. Thus any schedule covering every exterior $e(p^{\ast})$ for $w^{\ast} \in \{23, 24\}$ under free pair $\Phi(p^{\ast})$ visits every codeword $c \in C$ of weight $1 \le |c| \le 24$ at least once.
3. **Unique ownership.** Let $\mathcal S$ be a schedule assigning each distinct pair $((f, g), e)$ occurring among $w^{\ast} \in \{23, 24\}$ to a **unique** disjoint split $(a, b)$ with $a + b = e$ and $\operatorname{supp}(a) \cap \operatorname{supp}(b) = \emptyset$. For a fixed codeword $c \in C$ of exact weight $24$, its profile $p = p(c)$ uniquely determines $(f, g) = \Phi(p)$ and $e = e(p)$. If we emit $c$ only when processed under free pair $(f, g)$ and exterior $e$ **and** $\Phi(p(c)) = (f, g)$, then $c$ is owned by exactly one pair $((f, g), e)$ in $\mathcal S$ (even though other pairs $((f', g'), e')$ may also encounter $c$ when solving their unrestricted free coordinates, those hits satisfy $\Phi(p(c)) \ne (f', g')$ and are counted under `other_exact`, never double-counted).

*Schedule parameters.* `replan24.py` generates `plan24.txt` (SHA-256 `5d6445d6c3145c453b03fa2ee46839c445ea81081d05cb904d48b9a704825b26`) with table cap `cap = 2,000,000,000`, maximum half weight `9`, maximum query orbit count `30,000,000,000`, and maximum single-block weight `8`. (Note that `cap = 200,000,000` leaves 90 weight-24 exteriors at `(0, 1)` uncovered, such as `00004444` requiring $\min(\text{cost}) = 250{,}136{,}900$; `cap = 2,000,000,000` covers all 168,325 distinct exteriors cleanly while cutting total $Q + C$ to $4.816 \times 10^{12}$, only $1.97\times$ the cutoff-23 count.) `audit24.py plan` independently verifies every admissible profile through weight $24$ ($1{,}940{,}380$ profiles; $365{,}040$ at $w=23$, $465{,}868$ at $w=24$), exact disjointness, and uniqueness of all $168{,}325$ splits across $5{,}346$ batches.

## 4. Formal Proof of Cyclic-Determinant Alignment and Zero-Loss Matching

### Theorem 3 (Determinant linearity over $R$)
Fix free coordinates $0 \le f < g < 8$, and define the cofactors

$$h_r = a_{f, r+1} a_{g, r+2} + a_{f, r+2} a_{g, r+1} \in R \qquad (r \in \mathbb Z/3\mathbb Z).$$

For any exterior half $v \in R^8$ supported outside $\{f, g\}$, define

$$D(v) = \sum_{i \notin \{f, g\}} \det(a_f, a_g, a_i)\, v_i = \sum_{i \notin \{f, g\}} \Bigl(\sum_{r=0}^2 h_r a_{i,r}\Bigr) v_i \in R.$$

If two disjoint exterior halves $v, z$ and some shift $t \in \mathbb Z/41\mathbb Z$ admit a completion $w_f, w_g \in R$ with $A(v + x^t z + w_f e_f + w_g e_g) = 0$, then $D(v) = x^t D(z)$.

*Proof.* Because $R$ is a commutative ring of characteristic $2$, $\det(a_f, a_g, \cdot) : R^3 \to R$ is $R$-linear and vanishes on $a_f$ and $a_g$ (repeated columns, characteristic $2$). Applying it to $A(v + x^t z + w_f e_f + w_g e_g) = 0$ yields $D(v) + x^t D(z) = 0$, hence $D(v) = x^t D(z)$. No division in $R$ is used. $\square$

### Theorem 4 (Prime-41 orbit normalization and uniqueness of relative shifts)
Let $a, b$ be disjoint exterior weight patterns ($a_i b_i = 0$ for all $i$) with $a_i, b_i \le 8 < 41$.
1. *Free cyclic action.* Because $41$ is prime, every nonzero mask $u \in \mathbb F_2^{41}$ with $1 \le |u| \le 40$ has trivial rotational stabilizer: if $x^t u = u$ for $0 < t < 41$, then $\gcd(t, 41) = 1$ implies $x u = u$, forcing $u \in \{0, J\}$. Hence every nonempty half pattern $p$ with $p_i \le 8$ partitions into exact size-41 orbits under simultaneous cyclic shift, numbering $\frac{1}{41} \prod_i \binom{41}{p_i}$.
2. *Anchor rule.* Fixing any single positive-weight block $i^* \in \operatorname{supp}(p)$ and requiring its mask to be numerically minimal among its 41 cyclic rotations selects **exactly one** representative per 41-orbit (any minimal mask has bit $0$ set, otherwise shifting right by $\operatorname{ctz}$ strictly decreases its value). Engine 1 selects the first maximum-weight block; Engine 2 independently selects the last minimum-positive-weight block. An empty half is represented once by $0$.
3. *Bijection with exterior orbits.*
   - If both $a$ and $b$ are nonempty, the map $([v], [z], t) \mapsto [v + x^t z]$ from normalized queries $\times$ normalized stored halves $\times$ $\mathbb Z/41\mathbb Z$ to cyclic orbits of exterior words of pattern $a + b$ is a **bijection**. *Surjectivity:* given any $u = u_a + u_b$, rotate $u$ to align $u_a$ to its unique representative $v$; then rotate $u_b$ uniquely as $x^t z$ for a unique representative $z$ and shift $t$. *Injectivity:* if $x^s (v + x^t z) = v' + x^{t'} z'$, disjointness of supports forces $x^s v = v'$ and $x^{s+t} z = x^{t'} z'$; unique normalization gives $v = v'$, $z = z'$, freeness of the action on $v \ne 0$ forces $s \equiv 0 \pmod{41}$, and freeness on $z \ne 0$ forces $t \equiv t' \pmod{41}$.
   - If one side is empty (say $b = 0$, $a \ne 0$), each normalized $v$ already represents one unique exterior orbit, so only $t = 0$ is evaluated.
   - If both sides are empty ($a = b = 0$), only $t = 0$ is evaluated, directly enumerating $\ker(A_{\{f,g\}})$ without multiplying by $41$.
   - For every exact weight-24 codeword with nonempty exterior, its cyclic orbit has exact size $41$ (by part 1, since some exterior block satisfies $1 \le e_i \le 8 < 41$). Therefore deduplicating canonical minimal rotations gives **exact** bijection between owned hits and 41-cycles, so $C_{24} = 41 \cdot |\text{owned orbits}|$ (with any $e = 0$ word handled separately without factor $41$). $\square$

### Theorem 5 (Cyclotomic factorization, orientation keys, and residue-shift uniqueness)
Over $\mathbb F_2$, $2$ has multiplicative order $20$ modulo $41$ ($2^{10} = 1024 \equiv -1 \pmod{41}$). Therefore $x^{41} - 1$ factors into $(x - 1) m_1(x) m_2(x)$, where both $m_1, m_2 \in \mathbb F_2[x]$ are distinct self-reciprocal irreducible polynomials of degree $20$:

$$\begin{aligned} m_1(x) &= x^{20}+x^{19}+x^{17}+x^{16}+x^{14}+x^{11}+x^{10}+x^9+x^6+x^4+x^3+x+1, \\ m_2(x) &= x^{20}+x^{18}+x^{17}+x^{16}+x^{15}+x^{14}+x^{11}+x^{10}+x^9+x^6+x^5+x^4+x^3+x^2+1. \end{aligned}$$

Both irreducibility (Rabin's test: $x^{2^{20}} \equiv x$ and $\gcd(x^{2^d} + x, m_i) = 1$ for $d \in \{4, 10\}$) and $(x-1)m_1 m_2 = x^{41}-1$ are verified in `audit24.py`. For either factor $m \in \{m_1, m_2\}$:
1. $\mathbb F_2[x]/(m) \cong \mathbb F_{2^{20}}$ is a field in which $x$ has exact multiplicative order $41$. Multiplication by $x$ therefore acts freely on the $2^{20} - 1 = 1{,}048{,}575$ nonzero residues, partitioning them into exactly $25{,}575$ orbits of length $41$.
2. Fix a representative $r_0$ in each orbit and define $\mathrm{orient}(x^k r_0) = 41 - k \in \{1, \ldots, 41\}$, so that $x^{\mathrm{orient}(u)} u \equiv r_0 \pmod m$ for all $u$ in that orbit; define $\mathrm{orient}(0) = 0$.
3. Define the canonical determinant key of $d \in R$ by

   ```math
   \kappa_m(d) = \begin{cases} x^{\mathrm{orient}(d \bmod m)}\, d \in R & \text{if } d \not\equiv 0 \pmod m, \\ \min_{0 \le s < 41} x^s d & \text{if } d \equiv 0 \pmod m. \end{cases}
   ```

   Because $m \mid x^{41} - 1$, multiplication by $x$ preserves both the ideal $(m)$ and each residue orbit. Hence $d_1 = x^t d_2$ implies $\kappa_m(d_1) = \kappa_m(d_2)$ unconditionally (including $d_1 = d_2 = 0$). Furthermore, $\mathbb F_2$-linearity of reduction mod $m$ guarantees that storing $(d, d \bmod m)$ in the 61 low bits of a 64-bit integer stays exact under XOR over block combinations.
4. **Shift uniqueness.** If $d_1 = x^t d_2$ and both $d_1, d_2 \not\equiv 0 \pmod m$, then $x^{\mathrm{orient}(d_1)} d_1 \equiv x^{\mathrm{orient}(d_2)} d_2 \pmod m$, so $x^{\mathrm{orient}(d_1) + t} d_2 \equiv x^{\mathrm{orient}(d_2)} d_2 \pmod m$. Canceling the nonzero element $d_2$ in the field $\mathbb F_2[x]/(m)$ yields

   $$t \equiv \mathrm{orient}(d_2) - \mathrm{orient}(d_1) \pmod{41}$$

   uniquely (computed as `(b1 - a1 + 41) % 41`, always in $\{0, \ldots, 40\}$ since $1 \le a_1, b_1 \le 41$). If either residue vanishes, all 41 shifts $t \in \{0, \ldots, 40\}$ are tested (except when one half is empty, where Theorem 4 permits $t = 0$ only), including the case $d_1 = d_2 = 0$. $\square$

### Theorem 6 (Zero-loss exactness of both matching engines and of #2043)
Let $h : R \to \{0, \ldots, K-1\} \times \{0, \ldots, 2^{32}-1\}$ be any deterministic function of $\kappa_m(d)$ assigning a bucket $b$ and 32-bit key $k$. Any true match $D(v) = x^t D(z)$ satisfies $\kappa_m(D(v)) = \kappa_m(D(z))$ and therefore produces identical $(b, k)$.
1. **Engine 1 (`solver_bloom.cpp`) and #2043 (`align.cpp`) two-stage Bloom filter.** For bucket $b$, let $L$ and $R$ be the stored and chunk-query lists. Each 32-bit key $k$ sets bits $m(k) = 2^{k \bmod 64} \mid 2^{\lfloor k / 2^{26} \rfloor}$ in slot $\lfloor k / 64 \rfloor \bmod S$ (all shift amounts lie in $\{0, \ldots, 63\}$ since $k < 2^{32}$, zero undefined behavior). Every true match $(k_L, k_R)$ with $k_L = k_R$ passes `leftSeen` (bitwise OR is monotone), enters `keep`, marks `rightSeen`, is inserted into the linear-probing table `slots` of power-of-two capacity $C = \mathrm{bit\_ceil}(3|keep| + 1) > |keep|$ (without deletions, and strictly below $2^{32}$ since `CHUNK` $\le 2^{29}$), and is unconditionally visited when $k_L$ passes `rightSeen` and probes until the first empty sentinel `~0u` (distinct from all indices since `cap <= 2e9 < ~0u` and `CHUNK <= 2^29 < ~0u`). Duplicates are retained in full. Raising $K$ from $256$ (#2043) to $4096$ with $S \le 131{,}072$ prevents filter saturation at `cap = 2e9` while preserving exactness identically.
   *Audit of #2043:* Every shift, mask, chunk boundary (`chunk = 2^{29}`, `3 * 2^{29} + 1 < 2^{31}`), linear-probing capacity, and orientation index in #2043's `align.cpp` was inspected line-by-line and confirmed free of false negatives and undefined behavior.
2. **Engine 2 (`solver_radix.cpp`) zero-Bloom radix-sorted merge.** For each bucket $b$, `left.bucket[b]` is sorted once (on first nonempty encounter) and each query chunk's `right.bucket[b]` is sorted using a deterministic 4-pass 8-bit LSD radix sort (insertion sort for $n \le 32$, monotonicity asserted during merge). A single two-pointer scan advances $i$ while `lv[i].tag < rv[j].tag` and calls `eval_pair_idx` for every index $p \ge i$ with `lv[p].tag == rv[j].tag`. Because both arrays are nondecreasing, every pair $(p, j)$ with equal tags is visited **exactly once**, with zero Bloom filter and zero hashing-table insertion.
3. **Linear-system lifts and overflow safety.** At each free pair $(f, g)$, Gaussian elimination on the 82 free columns produces pivot table `piv[123]` and kernel basis `kernel_basis` of size $82 - \mathrm{rank}(A_{\{f,g\}}) = 2 - \mathbf 1_{f<3} - \mathbf 1_{g<3} \in \{0, 1, 2\}$. Applying the fixed elimination sequence (descending $j = 122 \to 0$ for Engine 1's high pivots; ascending $j = 0 \to 122$ for Engine 2's low pivots) to each of the 328 binary columns precomputes `lift[i] = (s_i, w_i)` satisfying $A_{\{f,g\}} w_i + s_i = \mathrm{col}[i]$ (verified by reconstruction at startup). Since elimination is $\mathbb F_2$-linear, XORing `lift[q]` over exterior bits produces the exact residual and particular solution; checking `s == 0` and enumerating all $2^{|\ker|}$ combinations by Gray code visits every completion exactly once. Exact unrestricted-integer pre-run bounds (`audit24.py plan`, matching #2043's `limits.py` theorem since every exterior block map has rank $\ge 40$ with kernel at most $\{0, J\}$) prove the maximum possible assignments per free pair is $1{,}364{,}094{,}355{,}294{,}333{,}636 < 2^{64}$. $\square$

## 5. Independent Verification and Controls

Both engines pass all controls with assertions enabled (`-D_GLIBCXX_ASSERTIONS`, no `-DNDEBUG`):
- **Cutoff-12 cross-check (`check12.log`, all 28 free pairs):** Exact match on `batches`, `Q`, and `C`, and exact `-40` match/consistent reduction (`-40 * mult` assignments) from deduplicating the empty exterior $e = 0$ (Theorem 4.3).
- **Known weight-24 recovery:** Recovers the explicit support from #1740 both in exclusion mode (exit code `19`) and in `--collect` mode (canonical owner `(1, 4)` matches and records the canonical minimal rotation).
- **Planted synthetic matrices ($28 \times 3 = 84$ cases):** Tests all 28 free pairs across (i) nonzero residue mod $m_1$, (ii) zero residue with nonzero determinant, and (iii) identically zero determinant.
- **Tie-breaking canonical ownership control:** Plants a weight-3 word with profile `(1, 1, 1, 0, 0, 0, 0, 0)` and verifies it is owned exclusively by `(0, 1)` and classified as `other_exact` (not emitted) under `(0, 2)` and `(1, 2)`.
- **Maximum-coordinate boundary control:** Tests single-block weight `d = 8` (`sites[2][9]` / `masks[2][9]`).
- **Independent cyclotomic check (`audit24.py`):** Verifies $(x-1)m_1 m_2 = x^{41}-1$, $m_1 \ne m_2$, irreducibility of both factors, and all $25{,}575$ length-41 cycles.

## 6. Exhaustive Execution Results

Both independent engines executed all **2,498 shards** (partitioning all **5,346 batches** of `plan24.txt`, SHA-256 `5d6445d6c3145c453b03fa2ee46839c445ea81081d05cb904d48b9a704825b26`) with assertions enabled (`-D_GLIBCXX_ASSERTIONS`) on two 176-core Linux compute nodes (GNU g++ 13.3.0, C++20, Python 3.12.3).

| Engine | Cyclotomic factor | Pivot order | Anchor rule | Matching method | Shards | Batches | Queries $Q$ | Insertions $C$ | Aligned matches | Consistent | Assignments | Owned | Other | Orbits |
|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Engine 1 (`solver_bloom.cpp`) | $m_1(x)$ | High (`122→0`) | First max block | $K=4096$ two-stage Bloom | 2,498 | 5,346 | 2,819,474,008,373 | 1,996,588,475,035 | 102,451,921,765 | 102,451,921,765 | 149,879,713,965 | 15 | 1 | 15 |
| Engine 2 (`solver_radix.cpp`) | $m_2(x)$ | Low (`0→122`) | Last min-pos block | Zero-Bloom 4-pass LSD radix merge | 2,498 | 5,346 | 2,819,474,008,373 | 1,996,588,475,035 | 102,451,921,765 | 102,451,921,765 | 149,879,713,965 | 15 | 1 | 15 |

`diff -u records24_bloom.txt records24_radix.txt` and `diff -u` on the collected canonical orbit lists are both **empty** (100% bit-for-bit identical across all 2,498 shards and all 14 counters per shard). Notice the exact consistency identity `consistent == matches == 102,451,921,765` (consistent with `audit.py`'s rank proof since all exterior weights in blocks $0, 1, 2$ are even), and zero nonzero words of weight $1 \le w \le 23$ occurred.

**Wall-clock summary:**
- Engine 1 (`solver_bloom`): sides `0–4/8` (`1,562` shards) completed in `6,796.6 s` (shared host, nice priority); sides `5–7/8` (`936` shards) completed in `2,601.0 s`.
- Engine 2 (`solver_radix`): sides `5–7/8` (`936` shards) completed in `3,578.9 s`; sides `0–2/8` (`938` shards) completed in `3,075.4 s`; sides `3–4/8` (`624` shards) completed in `2,771.2 s`.

### Complete Classification of the 15 Exact Cyclic Orbits ($C_{24} = 615$)

Every canonical orbit representative archived in `c24_orbits.txt` has `zero_ext = 0` (exact cyclic orbit size $41$). The distribution of canonical owners across the 28 free pairs is: `(0,1): 3`, `(0,2): 2`, `(0,3): 2`, `(0,4): 1`, `(1,2): 1`, `(1,4): 1`, `(1,5): 1`, `(2,3): 1`, `(2,4): 1`, `(3,5): 1`, `(4,7): 1` (zero on the remaining 17 pairs).

| # | Block weight profile $p$ | Canonical owner $(f, g)$ | Exterior sum | Owner shard |
|---:|---|---|---:|---:|
| 1 | `(4, 4, 4, 2, 4, 4, 0, 2)` | `(0, 1)` | 16 | `150` |
| 2 | `(4, 2, 2, 4, 3, 4, 3, 2)` | `(0, 3)` | 16 | `105` |
| 3 | `(4, 2, 0, 4, 4, 3, 3, 4)` | `(0, 3)` | 16 | `531` |
| 4 | `(4, 4, 4, 1, 3, 2, 3, 3)` | `(0, 1)` | 16 | `348` |
| 5 | `(4, 2, 4, 3, 5, 2, 1, 3)` | `(0, 4)` | 15 | `171` |
| 6 | `(2, 4, 2, 3, 3, 4, 2, 4)` | `(1, 5)` | 16 | `121` |
| 7 | `(4, 4, 2, 4, 3, 1, 2, 4)` | `(0, 1)` | 16 | `41` |
| 8 | `(4, 2, 6, 2, 2, 3, 3, 2)` | `(0, 2)` | 14 | `1840` |
| 9 | `(4, 4, 6, 2, 2, 1, 2, 3)` | `(0, 2)` | 14 | `192` |
| 10 | `(2, 2, 4, 4, 3, 1, 4, 4)` | `(2, 3)` | 16 | `541` |
| 11 | `(2, 2, 2, 3, 5, 2, 3, 5)` | `(4, 7)` | 14 | `1322` |
| 12 | `(4, 0, 2, 5, 1, 7, 3, 2)` | `(3, 5)` | 12 | `1525` |
| 13 | `(2, 2, 4, 1, 5, 2, 4, 4)` | `(2, 4)` | 15 | `256` |
| 14 | `(2, 4, 4, 3, 3, 3, 2, 3)` | `(1, 2)` | 16 | `5` |
| 15 | `(0, 4, 4, 3, 6, 2, 1, 4)` | `(1, 4)` | 14 | `1088` |

Note that **8 of the 15 orbits** have exterior weight sum $16$ (the maximum possible), confirming why full coverage of `sum(e) = 16` was essential. The unique non-owner hit (`other = 1`) occurs in shard `1494` under free pair `(4, 7)` with exterior `(0, 4, 4, 3, 0, 2, 1, 0)` (which belongs to the weight-24 profile `(0, 4, 4, 3, 5, 2, 1, 5)` owned by `(4, 7)`); solving its free coordinates recovers Orbit 15 with free weights `(6, 4)`, whose canonical owner is `(1, 4)`, so the ownership filter properly excludes it from `(4, 7)` without double-counting.

### Independent Post-Run Verification (`verify.py`)

Running `python3 -BS verify.py` in a clean temporary copy reproduces every stage and outputs `verification_output.txt`:
- Replays the self-contained mixed-support quantum reduction `spectrum/run.sh` (all 30 SHA-256 hashes verified, `PASS H41 logical reduction through weight 24`).
- Verifies $(x-1)m_1 m_2 = x^{41}-1$, irreducibility of both degree-20 factors, and $25{,}575$ length-41 cycles each.
- Regenerates `plan24.txt` and matches SHA-256 `5d6445d6c3145c453b03fa2ee46839c445ea81081d05cb904d48b9a704825b26`, covers all $1{,}940{,}380$ admissible profiles through weight $24$, and checks the exact pre-run `uint64` assignment bound $1{,}364{,}094{,}355{,}294{,}333{,}636 < 2^{64}$.
- Compiles both engines with `-D_GLIBCXX_ASSERTIONS -Wall -Wextra` and passes all controls (cutoff-12 across 28 pairs, known weight-24 recovery/ownership, 84 planted synthetic tests, tie-break ownership, and `max_coord = 8` boundary).
- Confirms bit-for-bit equality between `records24_bloom.txt` and `records24_radix.txt` across all 2,498 shards and rejects 3/3 corrupted transcripts.
- Independently verifies all 15 orbit representatives (weight 24, syndrome 0 in $H_Z$, exact orbit size 41, pairwise disjoint 41-cycles, superset of #1740's `isd.log`/`three.log`), confirms $C_{24} = 615$ (classical span $204$), and constructs direct stabilizer normal forms for all $8 \cdot 615 = 4{,}920$ weight-24 logicals in **both** the $X$ and $Z$ sectors, confirming all $4{,}920$ are distinct and nonzero with quotient span $1{,}020$.
