# Solution Review Report: PC-90070 (#2065)

- **Problem:** [PC-90070 / #1137](https://github.com/OpenRSI-Foundation/physics-commons/issues/1137) — Exact distance of the `[[5278, 1456]]` lifted-product code $P^{91}_{3,7}$ (`code12`).
- **Submission under review:** [#2065](https://github.com/OpenRSI-Foundation/physics-commons/issues/2065) (`[PC-90070] Solution: 32 ≤ dX = dZ ≤ 58 and all closed supports through weight 31 for code12`), pinned at `DelicateNorman/pc-90070@1f5fbd1a4a7e8f17a9517c5c0b2371abb4f3a129`.
- **Verdict:** **Confirmed correct** (`partial result`: $32 \le d_X = d_Z \le 58$, and classification of all nonempty zero-syndrome supports through weight $31$).

---

## 1. Problem-Solution Alignment & Literature Verification

1. **Frozen input & parameter specification (`#1137` vs `instance.py`):**
   - Verified the frozen AgentQED commit `9b904f7cbbcc7733502c8e97a350c23fd4544800`:
     - `codes/open/code12.json` SHA-256: `474bd337a168a54dd9e60c25e9e46d93d81dc1a74e0776c7813df3dd04a82c25` ($n=5278$, $1911 \times 5278$ binary matrices $H_X, H_Z$).
     - `results/code12.json` SHA-256: `c59b5ea8ad37095ac4a8895f5ec31666fffcaa891a784c16522f259c7e6af5ba` (Z-sector logical witness of weight 58).
   - Verified independently that `hx` and `hz` each have $1911$ distinct rows of weights $\{18: 819,\ 19: 1092\}$, column degree distribution $\{5: 1911,\ 6: 2548,\ 13: 819\}$, exact $\mathbb{F}_2$ orthogonality $H_X H_Z^T = 0$, and full rank $\operatorname{rank}(H_X) = \operatorname{rank}(H_Z) = 1911$, yielding $k = 5278 - 2 \times 1911 = 1456$.
2. **Sector exchange involution (`proof.md` lines 37–42, `instance.py` lines 48–52 & 105–108):**
   - The transposition $\tau$ swaps $U_{ij}(t) \leftrightarrow U_{ji}(t)$ ($0 \le i,j < 7$) and $V_{rc}(t) \leftrightarrow V_{cr}(t)$ ($0 \le r,c < 3$) with $t \in \mathbb{Z}/91$ unchanged.
   - Verified $\tau^2 = \mathrm{id}$ on $\{0,\dots,5277\}$ and $\tau(\operatorname{rows}(H_X)) = \operatorname{rows}(H_Z)$ as sets. Because $\tau$ is a weight-preserving coordinate permutation mapping $H_X$ to $H_Z$ up to row permutation, it induces a weight-preserving bijection $\ker H_X \leftrightarrow \ker H_Z$ and $\operatorname{row}(H_Z) \leftrightarrow \operatorname{row}(H_X)$, proving $d_X = d_Z$ and identical closed-support classifications in both sectors.
3. **Literature verification:**
   - **H.-Y. Hu and S.-X. Zhang** (`arXiv:2612.06857v2`, *Agent Is All You Need: An Adaptive Learner for Code Distance Certification at Scale*, 4 Dec 2026) and AgentQED `memory/entries/0016_code12/NOTE.md`: confirms `code12` ($P^{91}_{3,7}$, `[[5278,1456]]`), published bounds $19 \le d \le 70$, agent result $31 \le d \le 58$ (with verification level 2 confirming lower bound 19), weight-58 Z-witness (purely in $U$-column $j=0$), cyclic selector subspaces, and unresolved weight-31 cases.
   - **J. Y. Lee** (`arXiv:2607.05386v2`, *Logical Spectroscopy: Lifted-Product Codes with Addressable Bases*, July 2026) and `QEDist` catalogue (`LS-P91-3X7`): confirms `[[5278,1456]]`, $P=91$, earlier upper bound $d \le 70$, and distinction from `Cain-5278` (`[[5278,1480]]`).

---

## 2. Line-by-Line Mathematical & Algorithmic Audit

### 2.1 Lifted-Product Slice Decomposition (`proof.md` lines 19–73)
- **Row formula (`instance.py` lines 65–80):** Reconstructed the $3 \times 7$ offset matrix $A_{ri}$ ($|A_{rr}| = 1$, $|A_{ri}| = 2$ for $i \ne r$) from `hx` and verified that all $1911$ rows of $H_X$ match the lifted-product formula $\sum_{i=0}^6 \sum_{a \in A_{ri}} U_{ij}(t+a) = \sum_{k=0}^2 \sum_{a \in A_{kj}} V_{rk}(t-a) \pmod 2$.
- **V-slice triple injectivity (`instance.py` lines 82–98):** The 7-output map on a single $V$-row (273 bits) has trivial kernel ($\dim = 0$), and across all $\binom{7}{3}=35$ 3-output restrictions the kernel nullities are `[1, 7, 13, 4, 5, 5]` with minimum nonzero weight $91$ (checked over all $2^d - 1$ nonzero vectors for $d \le 5$). Consequently:
  1. Any nonempty $V$-row of weight $\le 31$ has nonzero output in at least $5$ of the $7$ cells $j \in \{0,\dots,6\}$ (so $\ge 5$ $U$-columns must be active whenever $V \ne 0$).
  2. Fixing $3$ $U$-columns determines each $V$-row modulo a 3-output kernel of minimum weight $91$, leaving at most one $V$-slice of weight $\le 31$ ($31+31 < 91$).

### 2.2 Mixed Supports & Stabilizer-Overlap Soundness (`proof.md` lines 74–196, `mixed.cpp`)
- **Minimal counterexample classification (`proof.md` lines 76–90):** Assuming the pure $U$-factor exclusion through weight $31$, suppose a nonempty closed support $v \in \ker H_X$ of weight $\le 31$ exists that is **not** a single row of $H_Z$. Choose $v$ minimizing $(|v|, |v|_U)$ lexicographically. Flipping any row $s \in \operatorname{rows}(H_Z)$ produces $v' = v \oplus s \in \ker H_X$. Here $v' \ne 0$ (since $v \ne s$) and $v'$ cannot be a single row $s'$ of $H_Z$ (since $s \oplus s'$ has weight $\ge 32$ by pairwise row check; independent verification confirms the exact minimum 2-row XOR weight is $32$, occurring in $4459$ pairs). Hence $(|v \oplus s|, |v \oplus s|_U) \ge (|v|, |v|_U)$ for every row $s \in \operatorname{rows}(H_Z)$.
- **Cost function (`mixed.cpp` lines 239–257):** Defining $\operatorname{cost}(v) = 65 |v|_U + 64 |v|_V = 64|v| + |v|_U$ and using $|s|_U = 13$, $(|v \oplus s|, |v \oplus s|_U) < (|v|, |v|_U) \iff 2\operatorname{cost}(v \cap s) > \operatorname{cost}(s) = 64 \cdot w(s) + 13$. Verified in `mixed.cpp:244–252` that `update()` computes exact transposed coordinates against $H_Z$ checks and always completes all increments before returning `ok`, so `update(k, slice, -1)` cleanly restores `hit` on backtrack. Notice this applies validly even to partial supports because adding remaining slices can only increase `hit`.
- **Graph-distance cover & homogeneous floors (`mixed.cpp` lines 36–107):**
  - `Side::cover(e, x)` uses BFS distance `dist[e][j-i]` in the translation-invariant edge graph on $\mathbb{Z}/91$ with auxiliary endpoint vertex `*` when `endpoint[e]` holds. For $n \ge 8$, the bound $\lceil(n+I)/2\rceil$ (where $I$ is the count of vertices in $x$ with no neighbor in $x$) is sound: splitting edge-disjoint Eulerian trails at `*` assigns weight $\ge 1$ per isolated vertex and $\ge 1/2$ per non-isolated vertex. For $n < 8$, skipping paths of length $d \ge 2$ when `endpoint[e]` holds is sound since two `*`-terminations cost $2 \le d$.
  - For $z$ with $|z| \ge 3$, `floors[z] = 32` is valid on $U$ (pure factor exclusion) and on $V$ (triple minimum weight $91$).
- **Score-winner symmetry breaking, anchor catalogue, and `U` fiber parity (`mixed.cpp` lines 153–420):**
  - Bias $b_k = 2[k < 7] - 2c_k$ depends only on `fixed` slices, so global time translation to place the first occupied site of the winning root slice $k$ at $t = 0$ preserves the winner. Both `cap(s, k)` and `take(..., byScore=true)` propagate exact lexicographic winner lower bounds.
  - `Catalogue` records every 1–3 bit slice (first bit at $t=0$) under all anchors (`for(;v;v&=v-1)mark(P-first(v))`), using hash union (`|=`), so hash collisions can only weaken pruning.
  - For $U$-columns $j \ge 3$, all $V$-incidences have $|A_{kj}| = 2$, forcing $|U_{rj}| \equiv 0 \pmod 2$ for $r=0,1,2$; `lastFour(k)` enforces this parity cleanly.
  - In `enumerate` (`mixed.cpp:276–308`), passing `excluded` by value and adding each explored `q` to `excluded` across sibling iterations avoids duplicate branches without losing any valid completion.

### 2.3 Pure Factor Exclusion (`proof.md` lines 198–522)
- **Occupancy bound Eq. (1):** For a nonzero $U$-factor word $u$ of weight $w \le 31$ with $m_r = |u_r|$, output $r$ receives $2w - m_r$ hits; since every occupied output time receives an even positive number ($\ge 2$) of hits, $m_r$ is even and $q_r \le w - m_r/2 \le 31 - m_r/2$.
- **Cyclic selector spaces (`selectors.hpp`):** Verified all 5 polynomials $h_0,\dots,h_4$ divide $X^{91}+1$ over $\mathbb{F}_2$, each part is cyclically invariant, and the 27- and 31-dimensional direct sums inject onto their first 27 and 31 coordinates (`key(x) = x & ((1u<<31)-1)`). `cover()` enumerates all nonzero orbits without dividing by an assumed orbit size (safe for period-7/13 elements).
- **Zero-monomial case ($m_0=m_1=m_2=0$, `seed.cpp` lines 6–38):** At least one residue class mod $7$ contains $\ge \lceil q_0/7 \rceil$ occupied times, leaving $\le \lfloor 6\cdot 31/7 \rfloor = 26$ outside; shifting by a multiple of $7$ preserves class $0 \pmod 7$ while scanning shifts $0..6$ of the 27-dim representatives and erasing class $0 \pmod 7$. Of $10,324,447$ tests, only 1 had nonzero kernel (dim 1, weight 99).
- **Peeling, GF(2) kernel, and disjoint information-set packing (`pure.hpp`, `packing.hpp`):**
  - `peel()` iteratively deletes forced zero sites incident to degree-1 checks; `!any` implies the remaining domain is empty (`false`).
  - `Kernel::tiny(limit)` visits all $2^d - 1$ nonzero vectors in binary reflected Gray order (`countr_zero(i)`).
  - `Packing::exclude` computes $h \ge \text{need}$ disjoint systematic bases `sets[0..h-1]` (explicitly verifying the identity submatrix on `cols[0..k-1]`), sets $d_i = \lfloor (32+i)/h \rfloor - 1$ ($\sum (d_i+1) = 32$), and exhausts combinations of weight $1..d_i$ on each set. Any nonzero word of weight $\le 31$ has $1 \le |w \cap I_i| \le d_i$ on at least one information set $I_i$.
- **2D, 3D, and 4D selector extensions (`planes.cpp`, `extend.cpp`):**
  - `planes.cpp` processes batches `g = 63..0` in reverse so `orbit`/`member` at step `g` contains exactly batches `g..63`; picking the earliest batch in the plane and the smaller key of $\{y, x \oplus y\}$ via injective 31-bit XOR keys covers every 2-space.
  - `extend.cpp` reconstructs every $d$-space inside a union `h` via greedy lexicographically minimal bases ($u_0 < u_1 < \dots < u_{d-1}$ with $u_k = \min(u_k + V_k)$), indexes all codimension-1 subspaces $L$ via rotation-canonical `(min, max)` keys over **all** rotations achieving the minimum (handling periodic $L$), and checks all $2^{d+1}-3$ remaining hyperplanes via `allowed`.
- **Sparse fiber projections & final intersections (`lifting.hpp`, `sparse.hpp`, `sparse.cpp`, `intersect.cpp`):**
  - Quotienting free fibers uses an $\mathbb{F}_2$-linear 64-bit syndrome tag; tag collisions can only add extra `heavy(w)` checks (testing all $2^{\text{dim}}$ affine lifts), never miss a zero-syndrome word.
  - `subsets()` generates disjoint ordered pairs (`p[b].b < p[a].a`) for weights $0, 2, 4, 6$. In `Sparse::match`, the `profile[single]==6` branch swaps `(a, c)` and `(b, e)`, setting `e = single`, matching `use(x, c, p); use(x, e, q); use(x, c, l)` cleanly.
  - Case coverage across $(m_0, m_1, m_2)$ is complete: $(0,0,0)$ in `seed(27)`; $\max m_r = 2$ in `cap{0,1,2}` + `finish()` ($26,882$ cases); $m_0, m_2 \le 4$ forced by `flatHard0 = flatHard2 = \emptyset$; single $m_r \ge 4$ in `one4_{0,1,2}`, `tail6`, `tail8`; and $\ge 2$ rows with $m_r \ge 4$ in `intersect` across pairs $(0,2), (1,0), (1,2)$ over all 91 relative shifts ($987,878,255$ intersections total).

---

## 3. Author Replay & Independent Verification Summary

1. **Author full replay (`verify.py full`):**
   - Executed remotely under `OMP_NUM_THREADS=48 OPENBLAS_NUM_THREADS=1`.
   - All input checks, planted-orbit controls (deleted check orbits `0` and `13` detected at weights `18` and `19`), planted factor/boundary controls (`31` vs `32`), and all 39 computation stages completed with exit status `0`, matching `check_output.txt` byte-for-byte with combined output SHA-256 `1e587b7b54d7c1636ff3d0ddb12d722ef892a1696d7e1cf4f8613e62444e323a` (`2475.43 s` wall time across 48 OpenMP threads).
2. **Independent from-scratch verification (`independent_check.py`, pure Python 3 stdlib, 49.16s, exit 0):**
   - Verified SHA-256 digests of `code12.json` and `result12.json`, $1911 \times 1911$ CSS orthogonality, MSB-pivot $\mathbb{F}_2$ ranks $(1911, 1911)$ ($k=1456$), transposition involution $\tau$, $\mathbb{Z}/91$ shift invariance, and full 1,911-row lifted-product reconstruction.
   - Verified the weight-58 Z-witness (purely in $U$-column `0`) and transposed X-witness increase the respective row-space ranks from `1911` to `1912`.
   - Exhausted all $\binom{1911}{2} = 1,825,005$ distinct 2-row XORs of $H_Z$: exact minimum weight is `32` (`4459` pairs of weight `32`), and all `500,214` overlapping 3-row XORs anchored at the 21 orbit representatives have minimum weight `42` ($\ge 32$). Verified the tie-break cost identity on `10,000` random trials.
   - Independently verified $V$-slice 7-output trivial kernel, all $35$ triple-cell nullities `[1, 7, 13, 4, 5, 5]` with minimum nonzero weight `91`, $U$-factor kernel dimension `364`, periodic subcode dimensions `{1: 4, 7: 28, 13: 52}` (period-1 minimum weight `91`), and all 5 cyclic selector polynomials.
   - Independently recomputed all $34$ local homogeneous `U`-floors (cap 8) and `V`-floors (cap 10) via MRV incidence branching without graph-distance heuristics (exact match to all 34 values), and independently exhausted all $U$-factor closed supports of weight `1..11` without selectors (`0` found in 23.73s).
   - Verified negative controls: 128-bit $\deg \le 2$ code (min weight `32`) vs 127-bit puncturing (min weight `31`), planted 2-site factor relation, and weights `18, 19` upon relaxing overlap bounds.
