# PC-090526: New Weight-6, Degree-6 CSS Record `[[504, 42, 20]]` at `N = 512` and Exhaustive Pair-Partition Boundary Survey

This directory extends the constructive lower-bound ladder for **Physics Commons Problem `PC-090526`** (`#3719`): determining the maximum finite-length rate-distance efficiency

$$
E_{6,6}(N) := \max \left\{ \frac{k d^2}{n} : \exists\text{ weight-6, degree-6 binary CSS code } [[n, k, d]]_2,\; 1 \le n \le N \right\}.
$$

## Headline Result

We strictly improve the accepted `#5675` constructive record at **$`N = 512`$** by extending the $\Delta = 2$ symplectic-involution acyclic-forest pair-unique protograph ladder from $r = 10$ ($`10 \times 22`$ over $`\mathbb{Z}_{23}`$) to **$`r = 11`$ ($`11 \times 24`$ over $`\mathbb{Z}_{21}`$)**:

| Length Cap $N$ | `#3719` Baseline | Accepted `#5675` Record | **This Submission (New Record)** | Exact $kd^2/n$ | Decimal | Gain vs `#5675` | Gain vs `#3719` |
|---|---|---|---|---|---|---|---|
| **$`N = 512`$** | `[[512, 64, 16]]` ($`32`$) | `[[506, 46, 19]]` ($`361/11 \approx 32.818182`$) | **`[[504, 42, 20]]`** (`codes/code_N512_n504_k42_d20.json`) | **$`100/3`$** | **$`33.333333`$** | **$`+1.57\%`$** | **$`+4.17\%`$** |

For **$`N = 144`$** and **$`N = 288`$**, we do **not** claim new records: across $`> 70\text{M}`$ girth-$`6`$ exact-CSS codes spanning $\Delta \in \{2, 3, 4\}$, symplectic and non-symplectic pair-partition protographs, $`\mathbb{F}_2`$-rank-deficient protographs, cyclic groups, 2D tori, and non-abelian dihedral/quaternion/alternating groups ($`D_4, Q_8, D_5, D_6, A_4, D_7, D_8, D_{11}`$), the best codes encountered tied `#5675`'s `[[140, 20, 10]]` ($`100/7 \approx 14.285714`$) and `[[288, 32, 14]]` ($`196/9 \approx 21.777778`$).

### The $\Delta = 2$ Symplectic Acyclic-Forest Ladder ($`N = 512`$)

| Step | Protograph $r \times c$ | Group $G$ | Code $`[[n, k, d]]_2`$ | Exact $kd^2/n$ | Decimal | Source |
|---|---|---|---|---|---|---|
| Baseline | $7 \times 16$ | $`\mathbb{Z}_{32}`$ | `[[512, 64, 16]]` | $32$ | $32.000000$ | `#3719` |
| Step #1 | $8 \times 18$ | $`\mathbb{Z}_{28}`$ | `[[504, 56, 17]]` | $289/9$ | $32.111111$ | `#5675` |
| Step #2 | $9 \times 20$ | $`\mathbb{Z}_5 \times \mathbb{Z}_5`$ | `[[500, 50, 18]]` | $162/5$ | $32.400000$ | `#5675` |
| Step #3 | $10 \times 22$ | $`\mathbb{Z}_{23}`$ | `[[506, 46, 19]]` | $361/11$ | $32.818182$ | `#5675` |
| **Step #4 (new)** | **$`11 \times 24`$** | **$`\mathbb{Z}_{21}`$** | **`[[504, 42, 20]]`** | **$`100/3`$** | **$`33.333333`$** | **This work** |

Note: We also observed the same `d = 20` ceiling when parameterizing the cyclic group of order $21$ as $`\mathbb{Z}_7 \times \mathbb{Z}_3 \cong \mathbb{Z}_{21}`$ (isomorphic by CRT since $`\gcd(7, 3) = 1`$); all $245$ harvested `11x24` `[[504, 42, 20]]` candidates across golden protographs were killed at weight $20$ by Lee-Brickell ISD.

## Addressing Review `#5803`

Every point raised in the community review `#5803` of `#5675` is addressed directly in this submission:
1. **Explicit lifting shifts and exact regeneration**: `codes/code_N512_n504_k42_d20.json` and `codes/control_N512_n504_k42_d19.json` store explicit `protograph_PX`, `protograph_PZ`, `group_factors`, `shifts_X`, and `shifts_Z`, and `verify.py` verifies bit-for-bit regeneration of `HX` and `HZ`.
2. **Strengthened negative controls (no weight-1 artifact)**:
   - *Exact $`d - 1 = 19`$ sibling adversarial control*: `codes/control_N512_n504_k42_d19.json` is a valid weight-$`6`$, degree-$`6`$ `[[504, 42, 19]]` CSS code (from the same `11x24` $`\mathbb{Z}_{21}`$ family) with **zero** logicals of weight $\le 18$. Both exact C++20 and C99 verifiers certify exact $`d_X = d_Z = 19`$.
   - *Non-trivial punctured CSS control*: puncturing qubit `q_drop = 21` (in `witness_X`) from **both** `H_X` and `H_Z` and deleting only the $2$ rows of `H_Z` containing `q_drop` yields a valid CSS code `[[503, 43, 10]]` with `min_deg = 4`, `max_deg = 6`, `max_w = 6`, no isolated qubits, and exact certified `d_X' = 10` (explicitly asserting `d_X' == 10` and `d_X' >= 2`, not merely `<= d - 1`).
3. **Independent second and third exact engines**:
   - `certify_distance.cpp` (C++20 + OpenMP, all $504$ roots, both default and `--no-stab-prune`).
   - `independent_dfs.c` ($`118`$-line standalone C99 verifier, strict `-std=c99 -Wall -Wextra -pedantic`, zero RREF, zero stabilizer pruning, precomputed $`k`$-row dual logical basis dot-product check, simple degree-cover bound with no packing heuristic).
   - Pure-Python exact verifier + optional HiGHS MILP (`scipy.optimize.milp`) check on published `BB [[72, 12, 6]]`.
4. **Related work and literature corrections**: Cites `#3719`, `#4678`, `#4911`, `#5675`, `#5803`, the QEC Challenge non-CSS stabilizer code `[[140, 20, 10]]` (`140-20-10`, contains `Y` checks, outside the CSS problem definition), and notes accurately that in Lee (`arXiv:2610.13880`) Table 9, the non-abelian `[[192, 12, 14]]` achieves $kd^2/n = 12.25$ (Sec. 3.3; printed as $12.2$ in Table 9), whereas $12.0$ is the abelian maximum.

## Directory Contents

- `proof.md` — Construction, cohomology/pair-uniqueness insights, exact certification proof, boundary survey across $N = 144, 288, 512$, and related work.
- `codes/code_N512_n504_k42_d20.json` — Primary new $N = 512$ record `[[504, 42, 20]]` with explicit protograph, shifts, matrices, and verified weight-$`20`$ witnesses.
- `codes/control_N512_n504_k42_d19.json` — Sibling exact $d - 1 = 19$ negative-control code `[[504, 42, 19]]` (not claimed as a record).
- `certify_distance.cpp` — Zero-symmetry C++20 (+ OpenMP) exact distance certifier (`--no-stab-prune` supported).
- `independent_dfs.c` — Minimal $`116`$-line standalone C99 dual-basis exact verifier.
- `verify.py` — One-command independent verification suite (Python 3 stdlib + `g++` + `gcc`; optional `scipy` for HiGHS MILP cross-check).
- `verification_output.txt` — Verbatim log of running `verify.py`.
- `trace/log.md` — Research, negative-search, bug-fix, and certification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted UTC-timestamped development and search trajectory.
- `SHA256SUMS` — SHA-256 manifest of all tracked files in this directory.

## Reproducibility

```bash
python3 verify.py --threads 64
sha256sum -c SHA256SUMS
```

## Contributor

- Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
