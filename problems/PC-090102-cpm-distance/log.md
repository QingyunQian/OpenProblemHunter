# Engineering & Verification Log — PC-090102 (`PP37J5L20`)

## 1. Problem Verification and Structural Analysis

- Verified the frozen CPM input file `PP37J5L20_n740_k378_d16to20.cpm` against the upstream catalogue URL and SHA-256 digest `88f76bb4b0580c04d14df3c591edb2f2d342c8ed310d56881c75438347c7c288` (matching `catalog.json` `bundle_sha256`).
- Verified OpenRSI Physics Commons issue `#1152`, upstream `PP37J5L20_weight20_audit.json`, and Okada–Kasai (`arXiv:2607.14091`). Confirmed zero prior solution submissions on PC-090102.
- Built $H_X, H_Z \in \mathbb{F}_2^{185 \times 740}$ under $C(s)_{ab} = 1 \iff b \equiv a - s \pmod{37}$ with zero-based column index $q = 37 j + b$:
  - $H_X H_Z^T = 0 \pmod 2$ (zero violations; all $25$ shift-difference multisets $(E_i - D_k) \bmod 37$ decompose into $10$ pairs of multiplicity $2$).
  - $\operatorname{rank}_{\mathbb{F}_2}(H_X) = \operatorname{rank}_{\mathbb{F}_2}(H_Z) = 181$, $k = 740 - 362 = 378$.
  - Row weight $20$, column weight $5$; summing all $37$ rows of any block-row gives $\mathbf{1}_{740} \in \operatorname{row}(H_X) \cap \operatorname{row}(H_Z)$, proving every vector in $\ker(H_X) \cup \ker(H_Z)$ has even Hamming weight.
  - Zero 4-cycles across all $\binom{5}{2} = 10$ row pairs of both $E$ and $D$ (girth $\ge 6$, immediately excluding weights $2$ and $4$).
  - Monomial CPM automorphism search over all $5! \times 36 = 4{,}320$ row-permutation / scalar-multiplier pairs confirmed trivial monomial symmetry beyond $\mathbb{Z}_{37}$ and $E \not\cong D$, so both sectors must be solved independently.
  - Confirmed $P = 37$ is prime and $\operatorname{ord}_{37}(2) = 36$, so $\Phi_{37}(x)$ is irreducible over $\mathbb{F}_2$ and $\mathbb{F}_2[x]/(x^{37}-1) \cong \mathbb{F}_2 \times \mathbb{F}_{2^{36}}$. Exact evaluation of all $\binom{20}{5} = 15{,}504$ five-by-five submatrices of both $E$ and $D$ over $\mathbb{F}_{2^{36}}$ showed 100% invertibility (MDS over $\mathbb{F}_{2^{36}}$), proving every nonzero kernel vector of weight $< 37$ occupies at least $6$ circulant blocks ($0 \le j_0 \le 14$).

## 2. Upper-Bound Search (Stern ISD)

- Ran a multi-threaded C++20/OpenMP Stern Information Set Decoding search ($p = 2$, $\ell = 16$) for both CSS sectors (over $8.7 \times 10^5$ iterations in $X$ and $8.4 \times 10^5$ iterations in $Z$).
- Found zero logical operators of weight $\le 18$ in either sector, and directly recovered explicit weight-20 logical witnesses in both sectors:
  - $X$-logical `WITNESS_X_PRIMARY`: weight $20$, $H_Z v_X^T = 0$, $\operatorname{rank}([H_X; v_X]) = 182$ (plus independent second orbit `WITNESS_X_ALT`).
  - $Z$-logical `WITNESS_Z_PRIMARY`: weight $20$, $H_X v_Z^T = 0$, $\operatorname{rank}([H_Z; v_Z]) = 182$.
- Cross-checked upstream `PP37J5L20_weight20_audit.json`, confirming its `support` uses column-interleaved numbering $20 b + j$ on the identical parity-check matrices $C(s)_{ab} = \delta_{b,\, a-s \bmod 37}$.

## 3. Exact Lower-Bound Algorithm Development

- **Baseline syndrome-driven DFS (balanced MRV):** Used per-row capacity bound $u_i \le r$ and zero-slack restriction ($u_i = r \implies$ all remaining qubits must hit $U_i$). Reproduced the previously known $W \le 14$ exclusion in $18.3\text{ s}$ ($2.236 \times 10^9$ nodes on $H_X$), with tree growth $\sim 41.6\times$ per $+2$ weight because balanced row selection delayed zero-slack activation to depth $t \approx \frac{5}{8} W$.
- **Algorithmic breakthrough — 2-row ping-pong (zero-slack rushing):** Before zero-slack activates (`nz <= 1`), branching on the minimum-weight nonzero non-zero-slack row keeps two rows alternating at $u \in \{0, 1, 2\}$ while increasing $u_k$ by $+1$ per step in the remaining three rows. All three rows simultaneously hit $u_k = r$ at the theoretical minimum depth $t = W/2$. This reduced $W = 14$ from $2.236 \times 10^9$ nodes to $3.60 \times 10^8$ nodes ($6.2\times$ fewer nodes) and brought $W = 16$ down to $1.16 \times 10^{10}$ nodes ($42\text{ s}$).
- **L1-resident chunked hit-mask LUT, depth-4 load balancing, 64-bit zero-slack subset sub-solver, and $\mathbb{F}_2$-linear Delta-XOR pre-filter:**
  - Replaced nested per-block zero-slack scanning with an 8-bit chunked rotation lookup table (`PairLUT`, hot 6-pair slice $25.3\text{ KiB}$).
  - Expanded root tasks cleanly to depth $4$ ($180$ groups $(j_0, j_1)$, exactly $36{,}000$ tasks) for dynamic OpenMP load balancing.
  - Added the 64-bit bitmask exact-cover sub-solver (`SubSolver`) once $|Z| \ge 2$ and $|V_{\text{valid}}| \le 64$, with in-place forced-move propagation and zero-slack conflict elimination.
  - Added the 2-check $\mathbb{F}_2$-linear Delta-XOR pre-filter (exact by girth $\ge 6$), empirically verified bit-exact against `pre = 0` at $W = 16$ (`nodes + pk = 7,346,707,073 + 4,596,569,945 = 11,943,277,018` matching `pre = 0` to the single node, and `sub = 23,974,476` identical).
  - Reduced $W = 14$ to $0.6\text{ s}$ and $W = 16$ to $\sim 11$–$15\text{ s}$ per sector ($\sim 800$–$1{,}100\text{ Meff/s}$).

## 4. Production Exact Search ($W \le 18$, Both Sectors)

Executed `OMP_NUM_THREADS=128 ./solve_pc90102 --cpm PP37J5L20.cpm --mode both --W 18 --out transcripts/tr` (GCC 13.3.0, `-O3 -march=native -fopenmp -std=c++20`):

- $W = 6, 8, 10, 12, 14$ (both sectors): $1.6\text{ s}$ combined, `0` hits.
- $W = 16$: $H_X$ in $15.104\text{ s}$ (`11,943,277,018` eff. states, `0` hits); $H_Z$ in $14.867\text{ s}$ (`11,736,576,021` eff. states, `0` hits).
- $W = 18$:
  - $H_X$ ($Z$-sector): $481.715\text{ s}$ (`274,654,453,723` main nodes, `189,564,858,979` pre-filtered, `464,219,312,702` eff. states, `1,659,489,266` sub-solver nodes, **`0` hits**).
  - $H_Z$ ($X$-sector): $542.476\text{ s}$ (`268,188,666,713` main nodes, `186,528,125,945` pre-filtered, `454,716,792,658` eff. states, `1,552,914,239` sub-solver nodes, **`0` hits**).
- Total runtime across all $14$ runs: $17\text{ m } 41\text{ s}$ (`0` hits in every sector and weight $\le 18$).

## 5. Independent Verification, Controls, and Audits

- `verify_all.py --ubsan --replay-w16`:
  - Verified CPM SHA-256, binary CSS matrices, exact ranks ($181, 181, k=378$), even kernel parity, girth $\ge 6$, all $15{,}504 \times 2$ MDS $5\times 5$ determinants over $\mathbb{F}_{2^{36}}$, all explicit weight-20 logical witnesses, exact $180$-group / $36{,}000$-task depth-4 partition, and all $14$ stored transcripts.
  - Passed `-fsanitize=undefined,address` compilation and $W = 12$ replay in both sectors with zero sanitizer findings and bit-exact transcript match.
  - Passed fresh `-O3 -march=native` C++20/OpenMP bit-exact transcript replay through $W = 16$ in both sectors.
  - Confirmed bit-identical counter determinism across `OMP_NUM_THREADS = 88, 128, 176`.
- `audit_transcripts.py`: Rejected $25{,}298 / 25{,}298$ ($100\%$) malformed transcript variants across all $14$ transcripts.
- `positive_controls.py`: Passed all $6$ planted girth-6 positive boundary controls (`w12_deg2`, `w14_deg4_row2`, `w14_multibit_at_W14`, `w14_multibit_at_W16`, `w16_deg2`, `w16_deg4_row0`) on the unmodified C++ binary with exact support and canonical multiplicity recovery.
