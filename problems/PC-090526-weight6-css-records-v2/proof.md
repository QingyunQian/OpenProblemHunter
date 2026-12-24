# Advancing the Weight-6, Degree-6 CSS Record at $N = 512$ to `[[504, 42, 20]]` ($kd^2/n = 100/3$) and Pair-Partition Boundary Survey

## 1. Problem Definition and Main Result

A binary Calderbank–Shor–Steane (CSS) quantum code $`[[n, k, d]]_2`$ is defined by binary parity-check matrices $`H_X \in \mathbb{F}_2^{m_X \times n}`$ and $`H_Z \in \mathbb{F}_2^{m_Z \times n}`$ satisfying $`H_X H_Z^T = 0 \pmod 2`$, logical dimension

$$k = n - \operatorname{rank}_{\mathbb{F}_2}(H_X) - \operatorname{rank}_{\mathbb{F}_2}(H_Z) \ge 1,$$

and exact minimum distance

$$d = \min(d_X, d_Z), \qquad d_X = \min_{v \in \ker(H_Z) \setminus \operatorname{row}(H_X)} \operatorname{wt}(v), \qquad d_Z = \min_{w \in \ker(H_X) \setminus \operatorname{row}(H_Z)} \operatorname{wt}(w).$$

It is **weight-6, degree-6** if every row of $`H_X`$ and $`H_Z`$ has Hamming weight $\le 6$ and every qubit $q \in \{0, \dots, n-1\}$ has total degree $`\deg_X(q) + \deg_Z(q) \le 6`$. Problem `PC-090526` (`#3719`) asks for the maximum efficiency

$$E_{6,6}(N) := \max \left\{ \frac{k d^2}{n} : \exists\text{ weight-6, degree-6 CSS code } [[n, k, d]]_2,\; 1 \le n \le N \right\}$$

for $N \in \{144, 288, 512\}$. Upper-bound solutions `#4678` and `#4911` establish universal ceilings, while `#5675` gave the first constructive records improving `#3719`: `[[140, 20, 10]]` ($100/7 \approx 14.285714$), `[[288, 32, 14]]` ($196/9 \approx 21.777778$), and `[[506, 46, 19]]` ($361/11 \approx 32.818182$).

**Theorem 1 (New Constructive Lower Bound at $N = 512$).**
There exists an explicit weight-$6$, degree-$6$, girth-$6$, symplectically self-dual binary CSS code `[[504, 42, 20]]_2` (`codes/code_N512_n504_k42_d20.json`) obtained by lifting an $11 \times 24$ pair-unique acyclic-forest symplectic protograph over $`\mathbb{Z}_{21}`$. It satisfies $`m_X = m_Z = 231`$, $`\operatorname{rank}_{\mathbb{F}_2}(H_X) = \operatorname{rank}_{\mathbb{F}_2}(H_Z) = 231`$, $k = 42$, constant check weight $6$, qubit degrees in $\{5, 6\}$, and exact certified distances $`d_X = d_Z = 20`$. Consequently,

$$E_{6,6}(512) \ge \frac{42 \cdot 20^2}{504} = \frac{100}{3} \approx 33.333333,$$

improving `#5675` ($361/11 \approx 32.818182$) by **$+1.57\%$** and the `#3719` baseline ($32$) by **$+4.17\%$**.

### Continuing the $\Delta = 2$ Expander Ladder

For $\Delta = c - 2r = 2$ symplectic-involution acyclic-forest protographs of size $r \times (2r + 2)$ lifted over a group of order $P \le \lfloor 512 / (2r + 2) \rfloor$, nominal parameters satisfy $n = (2r+2)P$, $k = 2P$, and rate $R = 1/(r+1)$. For $r = 7, 8, 9, 10, 11$, the best certified distance follows $d = r + 9$:

| Step | Protograph $r \times c$ | Group $G$ | Code $`[[n, k, d]]_2`$ | Exact $kd^2/n$ | Decimal | Source |
|---|---|---|---|---|---|---|
| Baseline | $7 \times 16$ | $`\mathbb{Z}_{32}`$ | `[[512, 64, 16]]` | $32$ | $32.000000$ | `#3719` |
| Step #1 | $8 \times 18$ | $`\mathbb{Z}_{28}`$ | `[[504, 56, 17]]` | $289/9$ | $32.111111$ | `#5675` |
| Step #2 | $9 \times 20$ | $`\mathbb{Z}_5 \times \mathbb{Z}_5`$ | `[[500, 50, 18]]` | $162/5$ | $32.400000$ | `#5675` |
| Step #3 | $10 \times 22$ | $`\mathbb{Z}_{23}`$ | `[[506, 46, 19]]` | $361/11$ | $32.818182$ | `#5675` |
| **Step #4 (new)** | **$11 \times 24$** | **$`\mathbb{Z}_{21}`$** | **`[[504, 42, 20]]`** | **$100/3$** | **$33.333333$** | **This work** |

Notice that $(r + 9)^2 / (r + 1) = (r + 1) + 16 + 64 / (r + 1)$ decreases for $r < 7$ and **increases strictly** for $r \ge 7$. Reaching $r = 11$ ($P = 21$) required overcoming a sharp protograph-mining bottleneck described in Section 2.

---

## 2. Construction: Pair-Unique Symplectic Protographs and Self-Pair Cohomology

### 2.1 Explicit Lifting Formula and Regeneration

Let $`P_X, P_Z \in \{0, 1\}^{r \times c}`$ ($r = 11$, $c = 24$) satisfy constant row weight $6$, column degrees $`d_X(u), d_Z(u) \in \{2, 3\}`$ with $`d_X(u) + d_Z(u) \le 6`$, and even overlaps $`|P_X[i] \cap P_Z[j]| \in \{0, 2, 4\}`$. Define the fixed-point-free involution $\Pi(u) = u \oplus 1$ and impose

$$P_Z[j, u] = P_X[j, u \oplus 1].$$

For a cyclic lifting group $`G = \mathbb{Z}_P`$ ($P = 21$), each nonzero entry $(i, u)$ of $`P_X`$ carries an explicit shift $`e_{i,u} \in \mathbb{Z}_P`$ (stored row-major in `shifts_X`), and each nonzero entry $(j, v)$ of $`P_Z`$ carries

$$d_{j,v} = -e_{j, v \oplus 1} \pmod P$$

(stored explicitly in `shifts_Z`). The lifted parity-check matrices $`H_X, H_Z \in \mathbb{F}_2^{(rP) \times (cP)}`$ have rows indexed by $`(i, g) \in \{0, \dots, r-1\} \times \mathbb{Z}_P`$:

$$\operatorname{supp}(H_X[(i, g)]) = \{ u P + ((g + e_{i,u}) \bmod P) : u \in P_X[i] \},$$

$$\operatorname{supp}(H_Z[(j, g)]) = \{ v P + ((g + d_{j,v}) \bmod P) : v \in P_Z[j] \}.$$

As verified bit-for-bit in `verify.py`, both matrices regenerate identically from `protograph_PX`, `protograph_PZ`, `shifts_X`, `shifts_Z`, and `group_factors = [21]`.

Under the pair-partition cocycle condition (Okada–Kasai, `arXiv:2607.14091`), partitioning each overlap $`P_X[i] \cap P_Z[j]`$ into disjoint pairs $\{u, v\}$ satisfying

$$e_{i,u} - d_{j,u} \equiv e_{i,v} - d_{j,v} \pmod P$$

ensures $`H_X H_Z^T = 0 \pmod 2`$. Moreover, the symplectic shift ansatz implies:
1. **Translation invariance:** Shifting $g \mapsto (g + 1) \bmod P$ within every block of size $P$ is an automorphism of both $`H_X`$ and $`H_Z`$ (verified explicitly in `verify.py`).
2. **Self-duality:** The involution $\sigma(u, g) = (u \oplus 1, (-g) \bmod P)$ maps row $(i, g)$ of $`H_X`$ identically onto row $(i, (-g) \bmod P)$ of $`H_Z`$ (verified explicitly in `verify.py`), giving $`\operatorname{rank}(H_X) = \operatorname{rank}(H_Z)`$ and $`d_X = d_Z`$.

### 2.2 Pair-Uniqueness and the Diagonal Self-Pair Cohomology Bottleneck

Inspecting the three `#5675` protographs revealed that all three satisfy **exact pair-uniqueness** (`non_pu = 0`): no unordered column pair $\{u, v\}$ is used twice in the cocycle pairing of the same row of $`P_X`$ (or $`P_Z`$), and the protograph has zero forced $4$-cycles (`fc = 0`). Enforcing `non_pu = 0` directly inside simulated annealing and backtracking over $`|P_X[i] \cap P_Z[j]| = 4`$ overlaps raised the girth-$6$-feasible protograph conversion rate at $10 \times 22$ and $11 \times 24$ from $< 0.01\%$ to $> 35\%$.

For symplectic $r \times c$ protographs, diagonal self-pairs $`\{2t, 2t+1\} \subseteq P_X[i]`$ satisfy the cocycle equation identically ($`e_{i,2t} + e_{i,2t+1} = e_{i,2t+1} + e_{i,2t}`$). Counting free edges modulo row and pair-column gauge shifts gives the first free Betti number

$$b_1^{\mathrm{symp}} \approx (4r - 1) - \frac{1}{2}\sum_{t=0}^{c/2 - 1} d_X(2t) d_X(2t+1) + \frac{1}{2} N_{\mathrm{diag}},$$

where $`N_{\mathrm{diag}}`$ is the number of diagonal self-pairs across rows of $`P_X`$. Boosting $`N_{\mathrm{diag}}`$ to $12$–$14$ (while penalizing shared self-pairs at overlap size $2$, which force $4$-cycles, and avoiding pairing $(u, u \oplus 1)$ at overlap size $4$) unlocked $36$ distinct acyclic-forest `11x24` protographs with $`b_1^{\mathrm{symp}} \in \{4, 5\}`$ and trivial equation torsion (`eq_tors = []`).

Our winning record `codes/code_N512_n504_k42_d20.json` originates from protograph index `p = 8` of this `11x24` pool (`b_1 = 4`, `d2_cycles = 0`, `eq_tors = []`). Note that only a small subset of protographs ("golden protographs", here `p = 3, 5, 8, 17, 26, 32, 34` out of $36$) achieved `[[504, 42, 20]]`. In addition, parameterizing order $21$ as $`\mathbb{Z}_7 \times \mathbb{Z}_3`$ yielded the exact same golden protographs and `d = 20` ceiling—as expected since $`\mathbb{Z}_7 \times \mathbb{Z}_3 \cong \mathbb{Z}_{21}`$ by the Chinese Remainder Theorem ($\gcd(7, 3) = 1$). Across all $245$ harvested `11x24` candidates (`Z_21` and `Z_7 x Z_3` combined), Lee–Brickell ISD (`w_lim = 20`, $1500$ trials each) found a weight-$20$ logical in $245/245$ cases, indicating $d = 20$ is the ceiling of this `11x24` pool.

---

## 3. Exact Distance Certification (Three Independent Engines)

Every claimed parameter of `[[504, 42, 20]]` is verified by `verify.py` using three independent exact methods:

1. **Engine 1 — Zero-Symmetry C++20 Exact Certifier (`certify_distance.cpp`):**
   Exhausts all $n = 504$ connected-component roots $`q_0 \in \{0, \dots, 503\}`$ for **both** $`d_X`$ and $`d_Z`$ using the connected-component completeness theorem (every minimum-weight nontrivial logical induces a connected subgraph of the check Tanner graph and has no proper nonempty kernel subset). Exact $`\mathbb{F}_2`$ RREF tests nontriviality. We run it in two modes:
   - *Default mode (`stab_prune = 1`)*: includes the stabilizer half-weight lemma ($|v \cap s| \le \lfloor |s|/2 \rfloor = 3$ for every weight-$6$ stabilizer row $s$), degree-cover, and disjoint-packing lower bounds.
   - *Pure check-graph mode (`--no-stab-prune`)*: disables stabilizer half-weight pruning completely across all $504$ roots on both sides.

2. **Engine 2 — Minimal Standalone C99 Dual-Basis Verifier (`independent_dfs.c`, $118$ lines):**
   Compiled strictly with `-std=c99 -Wall -Wextra -pedantic -fopenmp` (zero warnings). Completely independent of `certify_distance.cpp`: uses **no RREF**, **no stabilizer half-weight pruning**, and **no disjoint-packing heuristic** — only a precomputed $k$-row dual logical basis dot-product parity mask ($`\ker(H_{\mathrm{stab}}) / \operatorname{row}(H_{\mathrm{chk}})`$) and a $6$-line exact degree-cover bound (replacing naive $\lceil |U|/\max\deg \rceil$, which took $>10$ CPU-minutes on root $`q_0 = 0`$ alone, while cutting `w_lim = 19` to $\sim 30$s on $24$ roots). Because `verify.py` explicitly verifies that shifting every block by $+1 \pmod{21}$ is an automorphism of both $`H_X`$ and $`H_Z`$, any minimum-weight logical can be translated so its minimum-index block begins at $(u, 0)$; hence checking the $24$ block roots `q_0 = 0, 21, ..., 483` (`stride = 21`) is exact. Any witness found is independently re-verified by Python $`\mathbb{F}_2`$ RREF.

3. **Engine 3 — Pure-Python Exact Verifier + HiGHS MILP Calibration:**
   On the published Bravyi et al. (`arXiv:2308.07915`) bivariate bicycle code `BB [[72, 12, 6]]`, `verify.py` executes a zero-C++ pure-Python connected-component exact certifier (all $72$ roots, both sides) and, when SciPy is installed, an exact integer-linear-programming formulation via HiGHS (`scipy.optimize.milp`). Engines 1 and 2 are additionally calibrated on both `BB [[72, 12, 6]]` and `Gross [[144, 12, 12]]`.

Exact runtime and node counts appear verbatim in `verification_output.txt`.

---

## 4. Strengthened Negative Controls (Addressing Review `#5803` Item 4)

Community review `#5803` confirmed $d = 10, 14, 19$ for `#5675` but noted that deleting the Z-checks of odd overlap with $`w_X \setminus \{q_{\mathrm{drop}}\}`$ removed all Z-checks incident to $`q_{\mathrm{drop}}`$, leaving a weight-$1$ logical ($`d_X' = 1`$) instead of testing weight $d - 1$. We fix this in two complementary ways:

1. **Exact $d - 1 = 19$ sibling adversarial control (`codes/control_N512_n504_k42_d19.json`):**
   A genuine weight-$6$, degree-$6$, girth-$6$ `[[504, 42, 19]]` CSS code from the same `11x24` $`\mathbb{Z}_{21}`$ family (`p = 5`, `b_1 = 4`). It has **zero** logicals of weight $\le 18$ and verified weight-$19$ witnesses on both sides. Both Engine 1 (all $504$ roots) and Engine 2 (`stride = 21`) must exclude all weights $\le 18$ and detect exact $`d_X = d_Z = 19`$.
2. **Non-trivial punctured CSS negative control (`q_drop = 21`):**
   Deleting column `21` (which lies in `witness_X` of `[[504, 42, 20]]`) from **both** $`H_X`$ and $`H_Z`$ and removing only the $2$ rows of $`H_Z`$ containing qubit `21` yields a valid CSS code `[[503, 43, 10]]` with check weights $\le 6$, qubit degrees in $[4, 6]$ (no isolated qubits), and $`H_X' H_Z'^T = 0 \pmod 2`$. Removing those $2$ checks admits a genuine weight-$10$ logical (not weight $1$); `verify.py` asserts exact certified `d_X' == 10` (and `d_X' >= 2`). (Similarly, puncturing `q_drop = 20` removes $3$ Z-checks and yields exact `d_X' = 7`.)

---

## 5. Boundary Survey for $N = 144$, $N = 288$, and Larger $N = 512$ Protographs

To assess whether pair-partition lifts can beat `#5675` at $N = 144$ ($100/7 \approx 14.285714$) or $N = 288$ ($196/9 \approx 21.777778$), or surpass `[[504, 42, 20]]` at $N = 512$, we screened $> 70\text{M}$ girth-$6$ exact-CSS codes across five structural families:

| Family | Protographs / Groups Screened | Best Observed | Beats `#5675`? |
|---|---|---|---|
| $\Delta = 2$ symplectic (`6x14`–`11x24`) | `6x14`–`11x24` over cyclic $`\mathbb{Z}_P`$ and 2D tori $`\mathbb{Z}_{P_1} \times \mathbb{Z}_{P_2}`$ | `[[140,20,10]]`, `[[288,32,14]]`, **`[[504,42,20]]`** | **$N=512$ only** |
| $\Delta = 2$ symplectic (`12x26`, `13x28`) | `12x26` ($2+3=5$ protos: $82{,}178$ lifts over $`\mathbb{Z}_{19}`$, $22{,}059$ over $`\mathbb{Z}_{11}`$), `13x28` ($1$ proto: $10{,}103$ lifts over $`\mathbb{Z}_{18}`$, $4{,}333$ over $`\mathbb{Z}_{10}`$) | $0$ hits beating `33.3333` / `21.7778` | No |
| $\Delta = 3$ non-symplectic (`6x15`–`9x21`) | Odd-$c$ parity-fixed (`ov22 >= 1` odd) over $`\mathbb{Z}_P`$ and tori | Below $14.29$ / $21.78$ | No |
| $\Delta = 2$ non-symplectic (`6x14`–`8x18`) | `ns_6x14` ($172$ protos, $223\text{k}$ lifts over $`\mathbb{Z}_{10}`$), `ns_7x16` ($1$ proto, $5\text{k}$ lifts), `ns_8x18` ($0$ found) | Below $14.29$ / $21.78$ | No |
| $\Delta = 4$ symplectic (`10x24`, `11x26`, `12x28`) | Incl. `11x26` ($120$ protos: $1.05\text{M}$ lifts over $`\mathbb{Z}_{11}`$, $253\text{k}$ over $`\mathbb{Z}_5`$) | Below $18.0$ on `11x26 Z_11` | No |
| $`\mathbb{F}_2`$-rank-deficient ($k \ge \Delta P + 2$) | `6x14_rd`, `8x18_rd`, `9x20_rd`, `10x22_rd` ($392{,}683$ lifts over $`\mathbb{Z}_{23}`$ for `N=512`) | Below $12.0$ on `6x14_rd Z_10`; $0$ hits at $N=512$ | No |
| Non-abelian exact-CSS (`--sym`, ord-2 self-pairs) | $`D_5`$ (all $1000$ `6x14` + $150$ `6x14_rd`, $>1.7\text{M}$ lifts), $`Q_8`$ (`8x18`), $`D_4`$ ($500$ `8x18` + $150$ `rd`), $`\mathbb{Z}_2^3`$, $`\mathbb{Z}_4 \times \mathbb{Z}_2`$, $`D_7`$ (`9x20`), $`D_8`$ (`8x18`), $`D_6, A_4`$ (`11x24`), $`D_{11}`$ (`10x22`) | `[[140,20,9]]` on $`D_5`$ | No |

Note on non-abelian lifting equations: for the left-regular representation with `HX` rows $`(i, g) \mapsto (u, g e_{i,u})`$ and `HZ` rows $`(j, h) \mapsto (u, h d_{j,u})`$, pair-partition cancellation requires $`e_{i,u} d_{j,u}^{-1} = e_{i,v} d_{j,v}^{-1}`$ (including diagonal self-pairs $i = j$, where order-$2$ reflections in $`D_m`$ provide non-trivial solutions absent in odd-order cyclic groups). An inline orthogonality check verified $`H_X H_Z^T = 0 \pmod 2`$ on every non-abelian candidate before distance testing.

These negative results suggest that `[[140, 20, 10]]` and `[[288, 32, 14]]` are near the pair-partition ceiling at $N = 144$ and $N = 288$, whereas breaking them likely requires non-pair-unique or non-pair-partition constructions.

---

## 6. Related Work and Citations

- **`PC-090526` proposal (`#3719`)**: Defines $`E_{6,6}(N)`$ and baseline records `[[120,24,8]]` ($64/5$), `[[252,36,12]]` ($144/7$), and `[[512,64,16]]` ($32$).
- **Upper bounds (`#4678`, `#4911`)**: Sparse dual projections and connected-check deletion ceilings for $`E_{6,6}(N)`$.
- **Prior constructive records (`#5675`)**: `[[140,20,10]]` ($100/7$), `[[288,32,14]]` ($196/9$), `[[506,46,19]]` ($361/11$), and ladder steps `[[504,56,17]]`, `[[500,50,18]]`.
- **Community review (`#5803`)**: Independently confirmed $d = 10, 14, 19$ on `#5675`, identified the weight-$1$ artifact in `#5675`'s planted negative controls, requested explicit lifting shifts, noted the non-CSS QEC Challenge stabilizer code `[[140, 20, 10]]` (`140-20-10`, posted 2026-12-10, containing $Y$ terms and therefore outside the CSS definition of `PC-090526`), and noted that in Lee (`arXiv:2610.13880`) Table 9, the non-abelian two-block code `[[192, 12, 14]]` gives $kd^2/n = 12.25$ (Sec. 3.3; printed as $12.2$ in Table 9), while $12.0$ is the abelian maximum.
- **Bravyi et al. (`arXiv:2308.07915`)**: Bivariate bicycle codes including `[[72, 12, 6]]`, `[[144, 12, 12]]` ($12$), and `[[288, 12, 18]]` ($13.5$).
- **Okada–Kasai (`arXiv:2607.14091`)**: Pair-partition lifted CSS framework (Table I codes have check weight $\ge 8$).
- **Lee (`arXiv:2610.13880`)**: Census of weight-$6$ two-block codes for $n \le 300$ (max `[[288, 16, 16]]`, $kd^2/n = 14.22$; non-abelian `[[192, 12, 14]]` gives $12.25$); our `[[504, 42, 20]]` code is a $24$-block lift.
