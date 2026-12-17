# Independent Lower-Bound Certification ($d \ge 32$) and Bounds ($32 \le d \le 48$) for `BB_1080_4`

**Result.** For the fixed `[[1080, 4]]` bivariate bicycle CSS code `BB_1080_4` (`BB_1080_4_34to48`) defined by the frozen DistQLDPC Tier 5 check matrices in [PC-090091](https://github.com/OpenRSI-Foundation/physics-commons/issues/1167),

$$
d_X = d_Z = d, \qquad 32 \le d \le 48.
$$

Specifically, we provide the first complete, self-contained, independently replayable lower-bound proof excluding all nontrivial logical operators of Hamming weight $W \le 30$ (so $d \ge 32$) across both sectors, together with explicit $\mathbb{F}_2$-verified weight-48 witnesses in both the $X$ and $Z$ sectors ($d \le 48$) and extensive upper-bound searches across all 15 logical cosets.

---

## 1. Frozen Input Matrices and Algebraic Verification

Read `BB_1080_4_34to48_Hx.txt` and `BB_1080_4_34to48_Hz.txt` as $540 \times 1080$ binary matrices over $\mathbb{F}_2$ (540 lines, 1080 space-separated `0`/`1` entries per line, LF-terminated). Their SHA-256 digests match the frozen upstream commit `fae495bce77d6fff2cbb308aaca0676b45c8e98e`:

```text
Hx  07a8c382a2274214d734458812d4820aaa989eee43479bca47d9b22b493e21b2
Hz  d71244b60ae08179b5dfe6ad05baec8bf64aa232aaa87212abee8b3fdc62f88e
```

Index the $540$ coordinates of $\mathbb{Z}_{18} \times \mathbb{Z}_{30}$ by $\operatorname{idx}(i, j) = 30 (i \bmod 18) + (j \bmod 30)$ for $0 \le i < 18$, $0 \le j < 30$. Let $X, Y \in \mathbb{F}_2^{540 \times 540}$ be the shift matrices with a $1$ in row $\operatorname{idx}(i, j)$ at column $\operatorname{idx}(i+1, j)$ and $\operatorname{idx}(i, j+1)$ respectively, and define

$$
A = X^{15} + Y^{13} + Y^{14}, \qquad B = Y^{23} + X^9 + X^{17}.
$$

Direct bit-for-bit verification in [`verify_all.py`](verify_all.py) confirms that the frozen text files equal

$$
H_X = [\,A \mid B\,], \qquad H_Z = [\,B^T \mid A^T\,],
$$

with zero-based qubit indices $0 \le q < 540$ forming the left block $L$ and $540 \le q < 1080$ forming the right block $R$.

---

## 2. Exact CSS, Parity, Girth, Duality, and Symmetry Invariants

Pure Python $\mathbb{F}_2$ Gaussian elimination and exhaustive graph checks in [`verify_all.py`](verify_all.py) establish:

1. **CSS orthogonality, ranks, and dimension:** $H_X H_Z^T = 0 \pmod{2}$, $\operatorname{rank}_{\mathbb{F}_2}(H_X) = \operatorname{rank}_{\mathbb{F}_2}(H_Z) = 538$, so the number of encoded logical qubits is

   $$
   k = 1080 - 538 - 538 = 4.
   $$

2. **Even-weight parity theorem:** Every row of $H_X$ and $H_Z$ has Hamming weight $6$ ($3$ ones in $L$, $3$ ones in $R$), and every column of $H_X$ and $H_Z$ has odd Hamming weight $3$. Moreover, $\mathbf{1}_{1080} \in \operatorname{row}(H_X) \cap \operatorname{row}(H_Z)$ (in fact $\mathbf{1}_{1080}$ is the sum of all $540$ rows of $H_X$, and likewise of $H_Z$). Consequently, for every $v \in \ker(H_Z) \cup \ker(H_X)$,

   $$
   |v| \equiv \mathbf{1}_{1080} \cdot v = 0 \pmod{2}.
   $$

   All nonzero codewords and logical operators have **even** Hamming weight.

3. **Tanner graph girth $\ge 6$:** Checking all $\binom{540}{2} = 145{,}530$ pairs of rows of $H_Z$ shows that every pair overlaps in at most $1$ column. Hence the Tanner graph of $H_Z$ contains **zero 4-cycles** (girth $\ge 6$).

4. **Exact $X \leftrightarrow Z$ duality ($d_X = d_Z$):** Define the involution $p_{\text{dual}}$ on the $1080$ qubits exchanging blocks $L \leftrightarrow R$ with coordinate inversion $(i, j) \mapsto (-i \bmod 18,\, -j \bmod 30)$:

   $$
   p_{\text{dual}}(\operatorname{idx}(i, j)) = 540 + \operatorname{idx}(-i, -j), \qquad p_{\text{dual}}(540 + \operatorname{idx}(i, j)) = \operatorname{idx}(-i, -j).
   $$

   Because inversion $(i, j) \mapsto (-i, -j)$ transposes every monomial $X^a Y^b \mapsto X^{-a} Y^{-b}$, $p_{\text{dual}}$ maps $H_X = [A \mid B]$ to $[B^T \mid A^T]$ (up to row permutation by $(i, j) \mapsto (-i, -j)$), and explicitly maps $\operatorname{row}(H_X) \leftrightarrow \operatorname{row}(H_Z)$ and $\ker(H_Z) \leftrightarrow \ker(H_X)$ isometrically. Therefore

   $$
   d_X = d_Z = d,
   $$

   and certifying the absence of nontrivial $X$-logical operators in $\ker(H_Z) \setminus \operatorname{row}(H_X)$ of weight $\le W$ certifies $d \ge W + 2$.

5. **Translation symmetry and logical coset orbits:** The group $G = \mathbb{Z}_{18} \times \mathbb{Z}_{30}$ of order $540$ acts freely and transitively on $L$ and on $R$ by simultaneous coordinate shifts, preserving $\operatorname{row}(H_X)$ and $\operatorname{row}(H_Z)$. Under this action, the $2^4 - 1 = 15$ nonzero logical cosets in $\ker(H_Z) / \operatorname{row}(H_X)$ decompose into five orbits of size $3$: $\{1, 2, 3\}$, $\{4, 10, 14\}$, $\{5, 9, 12\}$, $\{6, 11, 13\}$, and $\{7, 8, 15\}$.

---

## 3. Structural Decomposition of $\ker(H_Z)$

Write every vector $v \in \ker(H_Z)$ as $v = (v_L, v_R)$ with $v_L, v_R \in \mathbb{F}_2^{540}$, so $B^T v_L = A^T v_R$.

### 3.1 Exact 3-Block Decomposition of $A^T$ and Exclusion of $v_L = 0$

Since $A = X^{15} + Y^{13} + Y^{14}$, its transpose is $A^T = X^3 + Y^{17} + Y^{16}$. Because the $X$-exponent is $3$, $A^T$ strictly conserves $i \bmod 3$. Partitioning the $540$ right qubits and $540$ checks into three disjoint residue classes $c \in \{0, 1, 2\}$ ($i \equiv c \pmod{3}$, each of size $6 \times 30 = 180$), the linear system $A^T v_R = s$ splits into three completely independent $180 \times 180$ subsystems:

$$
A_c^T v_{R,c} = s_c \qquad (c = 0, 1, 2).
$$

Direct $\mathbb{F}_2$ elimination shows that each $A_c^T$ has rank $168$ and kernel $K_c = \ker(A_c^T)$ of dimension $12$ ($|K_c| = 2^{12} = 4{,}096$), matching $\operatorname{rank}(A^T) = 3 \times 168 = 504$ and $\dim \ker(A^T) = 36$. Exhaustive enumeration of all $4{,}095$ nonzero vectors in each $K_c$ gives

$$
\min_{u \in K_c \setminus \{0\}} |u| = 66.
$$

Hence if $v_L = 0$ and $v \ne 0$, then $v_R \in K_0 \oplus K_1 \oplus K_2$ is nonzero in at least one block and therefore $|v| = |v_R| \ge 66$ (in particular, no weight $\le 64$ codeword has $v_L = 0$).

### 3.2 Canonical Reduction for $|v_L| = 1$ and $|v_L| \ge 2$

When $v_L \ne 0$, translation symmetry under $\mathbb{Z}_{18} \times \mathbb{Z}_{30}$ gives two exhaustive subcases:

- **Case $|v_L| = 1$:** By translation symmetry, we may fix $v_L = e_0$ (the single qubit $(0,0)_L$). Then $A_c^T v_{R,c} = (B^T e_0)_c$ is tested exhaustively across the $3$ independent $4{,}096$-element cosets of $K_c$ (`solve_R_exact`), verifying that no nontrivial logical exists with $|v_L| = 1$ and $|v| \le W$.

- **Case $|v_L| \ge 2$:** For $a, b \in \{0, \dots, 539\}$, let $\pi_{-a}(b) = \operatorname{idx}(b_i - a_i,\, b_j - a_j)$ denote the index of $b$ after translating $a$ to $0 = (0,0)_L$. Among all ordered pairs $(q, q')$ of distinct occupied qubits in $\operatorname{supp}(v_L)$, choose one minimizing $q_2 := \pi_{-q}(q') \in \{1, \dots, 539\}$. Translating $v$ by $-q$ yields a canonical representative $(v_L', v_R')$ of the same weight and logical coset satisfying:
  1. $0 \in \operatorname{supp}(v_L')$ and $q_2 \in \operatorname{supp}(v_L')$;
  2. $\operatorname{supp}(v_L') \cap \{1, \dots, q_2 - 1\} = \emptyset$;
  3. By minimality of $q_2$, setting $q = q_2, q' = 0$ gives $\pi_{-q_2}(0) \ge q_2$ (leaving exactly $271$ valid gap classes $q_2 \in \{1, \dots, 539\}$);
  4. For every $a \in \operatorname{supp}(v_L')$, all qubits $b \in L$ with $1 \le \pi_{-a}(b) < q_2$ or $1 \le \pi_{-b}(a) < q_2$ are necessarily $0$.

This partition into $271$ gap classes $q_2$ is lossless and covers every $v \in \ker(H_Z)$ with $|v_L| \ge 2$.

---

## 4. Soundness of the Exact Search and Girth-$\ge 6$ Erasure Pruning

For each even target weight $W = 2, 4, \dots, 30$ inductively, [`solve_pc90091.cpp`](solve_pc90091.cpp) tests all $271$ canonical classes $q_2$ using a deterministic depth-$6$ worklist executed across OpenMP threads. Let `known1` ($w_{\text{cur}} = |\text{known1}|$), `unknown`, and $\text{syn} = H_Z \cdot \mathbf{1}_{\text{known1}}$ ($s_{\text{cnt}} = |\text{syn}|$) denote the current search state, with remaining weight budget $\text{rem} = W - w_{\text{cur}}$. Every pruning rule is sound:

1. **Unit propagation & inductive stabilizer cutoff:** Whenever a check $r$ has $1$ unknown qubit, that qubit is forced to $\text{syn}[r]$; if $0$ unknown qubits remain and $\text{syn}[r] = 1$, the branch is pruned. When $\text{syn} = 0$, we check the $k$-bit logical tag against `lz_basis`: if nonzero, a logical witness is reported; if zero and $w_{\text{cur}} \ge 1$, any nonzero extension $x \subseteq \text{unknown}$ with nonzero logical tag would satisfy $H_Z x = 0$ and $|x| \le W - w_{\text{cur}} < W$, contradicting the inductive exclusion of weights $< W$, so the node is pruned.
2. **Exact $\text{rem} = 1$ and $L$-exhausted completions:** If $s_{\text{cnt}} > 3 \cdot \text{rem}$, no completion exists because each qubit flips $3$ checks. If $\text{rem} = 1$, the unique candidate qubit with column equal to $\text{syn}$ is checked in $O(1)$ via hash lookup. Whenever $\text{unknown} \cap L = \emptyset$, `solve_R_exact` solves $A_c^T v_{R,c} = \text{syn}_c$ across the $3$ blocks of $A^T$ ($3 \times 4096$ coset checks) directly.
3. **Disjoint check packing and Cercelescu erasure ($\text{extra} \le 3$):** A greedy packing (refined by exact maximum independent set when $\text{rem} - \text{disj} \in \{3, 4\}$ and $s_{\text{cnt}} \le 36$) selects $p$ pairwise qubit-disjoint unsatisfied checks $r_1, \dots, r_p$ with free candidate sets $R_i = \operatorname{supp}(H_Z[r_i]) \cap \text{unknown}$ and union $R = \bigsqcup_{i=1}^p R_i$, $E = \text{unknown} \setminus R$. Every valid completion $x = y + z$ ($y \subseteq R$, $z \subseteq E$) satisfies $|y \cap R_i| \ge 1$ for all $i$, so $|y| \ge p$ and hence

   $$
   |z| \le \text{rem} - p =: \text{extra}.
   $$

   If $\text{extra} < 0$, the branch is pruned. When $\text{extra} \le 3$ and $|R| \le 128$:
   - Peeling weight-$1$ rows followed by dense $\mathbb{F}_2$ elimination on the remaining core of $H_Z[:, R]$ yields a basis of the cokernel $\ker(H_R^T)$ on the touched rows; every untouched row $r \notin \text{touched}(R)$ is a singleton cokernel vector $e_r$.
   - For $\text{extra} = 0$, $z = \emptyset$, so any unsatisfied untouched check or any nonzero core cokernel parity on $\text{syn}$ proves infeasibility.
   - For $\text{extra} \in \{1, 2, 3\}$, a deterministic $64$-bit random projection $\phi$ of the cokernel basis maps $\text{syn}$ to $\text{fp}_{\text{syn}}$ and each $q \in E$ to $\text{fp}(q)$; any solution $z$ must satisfy $\bigoplus_{q \in z} \text{fp}(q) = \text{fp}_{\text{syn}}$ (a hash collision can only prevent a prune, never cause a false prune).
   - Because $H_Z$ has **girth $\ge 6$** (every two distinct qubits share at most $1$ check), when all untouched checks are satisfied ($\text{unt\_unsat} = 0$):
     - at $\text{extra} = 2$, no qubit touching $\ge 2$ untouched checks can appear in a valid pair $\{q_1, q_2\}$ (since $q_2$ can cancel at most $1$ untouched check);
     - at $\text{extra} = 3$, no qubit touching $3$ untouched checks can appear in $\{q_1, q_2, q_3\}$ (since $q_2, q_3$ together can cancel at most $2$ untouched checks), and any qubit touching $2$ untouched checks $\{u_A, u_B\}$ forces the remaining two qubits to meet $u_A$ and $u_B$ respectively.
   If no $z \subseteq E$ with $|z| \le \text{extra}$ passes both the untouched-check constraints and $\phi$, no completion exists and the node is pruned.

---

## 5. Exact Lower-Bound Results ($W = 2 \dots 30$)

Executing `OMP_NUM_THREADS=48 nice -n 10 ./solve_pc90091 --max-w 30 --transcript-dir transcripts` produces empty verdicts at every even weight $W \in \{2, 4, \dots, 30\}$:

| $W$ | Depth-6 tasks | Nodes | Erasure calls | Erasure prunes | Time (s) | Verdict |
|---:|---:|---:|---:|---:|---:|---|
| 2 | 0 | 0 | 0 | 0 | 0.051 | EMPTY |
| 4 | 0 | 0 | 0 | 0 | 0.026 | EMPTY |
| 6 | 0 | 0 | 6 | 3 | 0.020 | EMPTY |
| 8 | 0 | 0 | 195 | 191 | 0.017 | EMPTY |
| 10 | 10 | 57 | 300 | 234 | 0.015 | EMPTY |
| 12 | 16 | 201 | 1,400 | 1,134 | 0.008 | EMPTY |
| 14 | 109 | 2,720 | 4,686 | 3,762 | 0.011 | EMPTY |
| 16 | 584 | 12,329 | 19,782 | 16,036 | 0.036 | EMPTY |
| 18 | 2,645 | 74,943 | 79,316 | 66,390 | 0.141 | EMPTY |
| 20 | 23,326 | 474,814 | 386,493 | 336,029 | 0.315 | EMPTY |
| 22 | 110,588 | 3,090,545 | 2,025,674 | 1,794,785 | 1.381 | EMPTY |
| 24 | 169,308 | 17,012,715 | 11,209,167 | 10,231,951 | 5.945 | EMPTY |
| 26 | 172,174 | 97,253,418 | 65,330,614 | 60,661,095 | 35.721 | EMPTY |
| 28 | 173,531 | 568,685,237 | 393,418,685 | 372,323,350 | 234.743 | EMPTY |
| 30 | 174,342 | 3,474,428,762 | 2,453,311,419 | 2,352,582,312 | 1,566 | EMPTY |

By the even-weight parity theorem and $d_X = d_Z$, this certifies $d \ge 32$.

---

## 6. Upper-Bound Witnesses ($d \le 48$) and Heuristic Search Summary

The published DistQLDPC GH-146 $X$-logical witness (`coset = 5`, weight $48$) has zero-based support:

```text
14 28 37 51 80 140 182 186 200 242 258 268 314 320 328 343
380 403 422 426 440 463 475 479 482 498 508 521 531 535 568 585
586 641 642 744 746 817 818 819 820 924 966 997 998 1022 1069 1070
```

Applying $p_{\text{dual}}$ yields an explicit weight-48 $Z$-logical witness in $\ker(H_X) \setminus \operatorname{row}(H_Z)$, and shifting by $X$ and $X^2$ yields two additional weight-48 $X$-logical witnesses in cosets `9` and `12`. Independent $\mathbb{F}_2$ checks confirm $H_Z v_X^T = 0$ with $\operatorname{rank}([H_X; v_X]) = 539$ and $H_X v_Z^T = 0$ with $\operatorname{rank}([H_Z; v_Z]) = 539$.

Dedicated upper-bound searches across all $15$ nonzero logical cosets—including all cyclic subgroup quotients of $\mathbb{Z}_{18} \times \mathbb{Z}_{30}$, parallel Stern ISD, logical-augmented `QDistRnd`, localized torus-patch Large Neighborhood Search (LNS-OSD), and Parallel Tempering Simulated Annealing with 1-, 2-, and 3-row stabilizer moves—reached weight $54$ across the four remaining coset orbits ($\{1,2,3\}, \{4,10,14\}, \{6,11,13\}, \{7,8,15\}$) and weight $48$ (and $52$ from scratch) in orbit $\{5,9,12\}$, finding no witness of weight $\le 46$.

---

## 7. Independent Verification and Reproduction

All invariants, witnesses, and archived transcripts (`transcripts/tr_X_W2.txt`–`tr_X_W30.txt`) are checked by:

- `python3 -IS verify_all.py --ubsan --replay-w24`: verifies SHA-256 digests, algebraic construction, CSS invariants, girth $\ge 6$, $p_{\text{dual}}$ isomorphism, 3-block $A^T$ kernel minimum $66$, canonical `valid_q2`, weight-48 witnesses, all 15 transcripts, UBSan+ASan replay ($W = 2 \dots 20$), and `-O3 -march=native` bit-exact replay ($W = 2 \dots 24$).
- `python3 -IS positive_controls.py`: runs 4 boundary controls against the unmodified binary (origin and shifted punctured-$H_X$ weight-6 witness recovery, `--no-erasure` cross-check through $W = 20$, and `OMP_NUM_THREADS=1` vs `16` bit-exact determinism through $W = 18$).
- `python3 -IS audit_transcripts.py`: verifies rejection of malformed headers, task counts, totals, and per-`q2` row mutations across all transcripts.
