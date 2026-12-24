# PC-090526 Research, Search, Bug-Fix, and Certification Log (v2)

## 1. Objective and Reference Baselines

Target: strictly improve accepted Physics Commons `#5675` weight-6, degree-6 binary CSS qLDPC records (`PC-090526`, `#3719`):
- `N = 144`: `[[140, 20, 10]]`, `kd^2/n = 100/7 ≈ 14.285714`
- `N = 288`: `[[288, 32, 14]]`, `kd^2/n = 196/9 ≈ 21.777778`
- `N = 512`: `[[506, 46, 19]]`, `kd^2/n = 361/11 ≈ 32.818182`

Also address every item raised in community review `#5803` of `#5675`:
- Store explicit lifting shifts (`protograph_PX`, `protograph_PZ`, `group_factors`, `shifts_X`, `shifts_Z`) and verify bit-for-bit matrix regeneration.
- Fix the planted negative control (which previously removed all Z-checks of the dropped qubit and yielded `d_X' = 1`).
- Cite the QEC Challenge non-CSS stabilizer code `[[140, 20, 10]]` (`140-20-10`, posted 2026-12-10, contains Y terms).
- Correct Lee (`arXiv:2610.13880`) Table 9 note: non-abelian `[[192, 12, 14]]` gives `kd^2/n = 12.25` (Sec. 3.3; printed `12.2` in Table 9); `12.0` is the abelian maximum.

## 2. Iterative Tooling & Bugs Found/Fixed

1. **Forced 4-cycles in early mining**: Sorting protographs by raw `b_1` produced `girth6 = 0` because top candidates had `7–15` forced 4-cycles. Fixed by exact `forced_4c == 0` filtering and `mod 1000003` linear-independence pre-filtering.
2. **Pair-uniqueness (`non_pu = 0`) unlock**: Inspection of `#5675` revealed all three records satisfy `fc = 0` and `non_pu = 0`. Enforcing `non_pu = 0` in C++20 bitmask SA (`fast_mine_v6.cpp`) jumped `10x22`/`11x24` girth-6 conversion from `< 0.01%` to `35–38%`.
3. **SA temperature & shared self-pair rule**: Early SA (`T = 4.0 -> 0.2`) froze against penalties `20–35`, and over-penalized shared self-pairs at overlap size `4`. Fixed (`T = 15.0 -> 0.3`, penalize shared self-pair only at `ov = 2`, avoid pairing `(u, u^1)` at `ov = 4`).
4. **Exporting winning pairings**: Re-randomizing `ov = 4` pairings during integer SNF dropped valid protographs (e.g., `8/120` on `7x16`). Exporting `pairs` directly in `add_snf_v2.py` reached `100%` retention.
5. **Non-symplectic odd-`c` (`Delta = 3`) parity law**: Disjoint `n_2 = 9` gave odd `sum d_X(u) d_Z(u) = 153`, blocking valid even overlaps. Introducing odd `ov22 >= 1` unlocked `ns_6x15`, `ns_7x17`, `ns_8x19`, and `ns_9x21`; `Delta = 2` non-symplectic `ns_6x14` required `--ns-ov22 2` (or `0`).
6. **Non-abelian `screen_nonab_v2.cpp` diagonal self-pair bug**: Adding incremental girth-6 inequalities and reading stored `pairs` omitted diagonal `i == j` self-pairs missing from `pr["pairs"]`. A sanity check at `eff_min = 5.0` immediately caught `orth_bad = 100` on `D_5`. Adding missing `i == j` self-pairs and an inline orthogonality assertion restored `orth_bad = 0` (`c4x = c4z = 0`, `wX = wZ = {6}`, `deg = {5, 6}`).
7. **CRT isomorphism check**: Initial `11x24` runs over `Z_21` and `Z_7 x Z_3` fired on the exact same golden protographs (`p = 3, 5, 8, 17`) because `Z_7 x Z_3 ≅ Z_21` (`gcd(7, 3) = 1`); documented accurately rather than treating them as non-isomorphic.
8. **Strengthened negative controls**: Puncturing a single qubit `q_drop` in `witness_X` of `[[504, 42, 20]]` from both `H_X` and `H_Z` and deleting only the incident `Z`-checks yielded valid CSS codes `[[503, 44, 7]]` (`q_drop = 20`, 3 checks dropped) and `[[503, 43, 10]]` (`q_drop = 21`, 2 checks dropped, `min_deg = 4`, exact `d_X' = 10`, NOT weight 1). We paired this with a true exact `d - 1 = 19` sibling adversarial control `[[504, 42, 19]]` (`p = 5`, zero logicals of weight `<= 18`).

## 3. Broad Search Summary (>70M Girth-6 Exact-CSS Codes)

- **`N = 144` (vs `100/7 ≈ 14.285714`)**: Zero strict improvements across `Delta = 2` symplectic (`6x14`–`12x28`), `Delta = 3` non-symplectic (`6x15`–`9x21`), `Delta = 2` non-symplectic (`ns_6x14`: 172 protos / 223k lifts over `Z_10`; `ns_7x16`: 1 proto / 5k lifts), `Delta = 4` (`11x26`: 253k lifts over `Z_5`), rank-deficient (`6x14_rd` below `12.0` over `Z_10`), and exact-CSS non-abelian (`D_5`: >1.7M lifts across 1000 `6x14` + 150 `6x14_rd`, best `[[140,20,9]]`; `Q_8`, `D_4`, `Z_2^3`, `Z_4 x Z_2` on `8x18` + `8x18_rd`). Best observed tied `[[140, 20, 10]]` (`14.2857`).
- **`N = 288` (vs `196/9 ≈ 21.777778`)**: Zero strict improvements across `7x16`–`13x28` (`12x26 Z_11`: 22k lifts; `13x28 Z_10`: 4.3k lifts), `Delta = 3` non-symplectic, `Delta = 4` (`10x24`, `11x26`: 1.05M lifts over `Z_11` below `18.0`, `12x28`), rank-deficient (`8x18_rd`, `9x20_rd`, `10x22_rd`), and exact-CSS non-abelian (`D_7` on `9x20`, `D_8` on `8x18`, `D_6`/`A_4` on `11x24`). Best observed tied `[[288, 32, 14]]` (`21.7778`).
- **`N = 512` (vs `361/11 ≈ 32.818182`)**:
  - `10x22_rd` over `Z_23`: 392,683 girth-6 lifts, 0 hits.
  - `10x22` over `D_11`: 1,765 non-abelian lifts, 0 hits.
  - `11x24` (`36` acyclic-forest `b_1 ∈ {4, 5}` protographs) over `Z_21` (`636,696` lifts) and `Z_7 x Z_3`: **245 `[[504, 42, 20]]` candidates** across golden protographs `p = 3, 5, 8, 17, 26, 32, 34` (all 245/245 killed at weight 20 by Lee–Brickell ISD).
  - Five distinct candidates across `p = 3, 8` passed 24-root `orbit_cert` at `d_X = 20`; selected `p = 8` (`11x24_Z21_CAND_p8_n504_k42_d20_100.json`) as primary record `codes/code_N512_n504_k42_d20.json` (`kd^2/n = 100/3 ≈ 33.333333`, `+1.57%` vs `#5675`, `+4.17%` vs `#3719`), and `p = 5` (`d_X = d_Z = 19`) as exact `d - 1 = 19` sibling control `codes/control_N512_n504_k42_d19.json`.
  - `12x26` over `Z_19`: initial 2 protographs (`34,454` lifts) plus expanded 3 protographs (`47,724` lifts; total `5` protos, `82,178` lifts) and `13x28` over `Z_18` (`10,103` lifts) gave 0 hits beating `33.3333`.

## 4. Three-Engine Exact Certification

Executed via `verify.py --threads 64` (results saved verbatim in `verification_output.txt`):
1. Exact bit-for-bit regeneration of `HX` and `HZ` from stored protographs and shifts, `c4 = 0`, `d2_cycles = 0`, `Z_21` translation automorphism check, and symplectic self-duality check.
2. Engine 1 (`certify_distance.cpp`, C++20+OpenMP, all 504 roots, both `d_X` and `d_Z`): default (`stab_prune=1`) AND `--no-stab-prune` (`stab_prune=0`).
3. Engine 2 (`independent_dfs.c`, 118 lines, strict C99 `-Wall -Wextra -pedantic`, zero RREF, zero stab pruning, dual-basis dot-product check, 6-line exact degree-cover bound): verified `Z_21`-orbit reduction (`stride = 21`, 24 roots per side). Note: the first `verify.py` run caught a subtle trail-invariant bug in `setq()` (`++s->w > WLIM` returned `0` after pushing `q` onto `trail` before updating `lp/rem/par/unsat`, causing `undo()` to corrupt `nu` from `<=30` to `31` on the translated witness); moving `if (v == 1 && s->w >= WLIM) return 0;` before mutating `st`/`trail` resolved it cleanly (confirmed `certify_distance.cpp` and `_py_exact_root` never return before updating all check counters). With naive `ceil(|U|/3)`, root `q0 = 0` exceeded `10` CPU-min; switching Engine 2 to the 6-line degree-cover bound (no packing heuristic, no stab pruning, no RREF) reduced `w_lim=19` (`stride=21`) to `~30s` (and `~15s` without inner `memset`).
4. Engine 3 (pure-Python exact certifier + `scipy.optimize.milp` HiGHS on `BB [[72, 12, 6]]`).
5. Calibration (`BB [[72,12,6]]`, `Gross [[144,12,12]]`) and strengthened negative controls (`[[504,42,19]]` exact `d-1=19`, plus punctured `[[503,43,10]]` exact `d_X'=10`).
