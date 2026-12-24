# Solve and Verification Log — PC-90800

Model: periodic 6×6 $t$-$t'$ Hubbard torus ($M = 36$, $N = 32$, $N_\uparrow = N_\downarrow = 16$, $t = 1$, $U = 8$), for both $t' = 0$ and $t' = -1/5$.

## Phase 1: Reference Baseline & Live Competition Check
1. Downloaded unmodified reference implementation and 6×6 PQG certificates from `wjw12/openrsi-hubbard-2rdm-sdp-bounds` at commit `ce0de61f4802b8a126476f9f86c2db2a4699b95f`.
2. Recorded exact SHA-256 digests of `sdp.py`, `check.py`, `check_upper.py`, `test_maps.py`, `certificates/6x6_N32_tp0_PQG.npz`, and `certificates/6x6_N32_tp-0.2_PQG.npz` (enforced inside `verify_all.py`).
3. Re-verified both 6×6 PQG baselines with unmodified `check.py`:
   - `t' = 0`: `[-0.974950657, -0.974948482]` (width `2.174e-6`).
   - `t' = -1/5`: `[-0.959801153, -0.959799501]` (width `1.652e-6`).

## Phase 2: 6×6 PQGT Semidefinite Program (Questions A & C)
1. Built `solve_fast.py` accelerating the proposer's primal-dual interior-point method by exploiting block-row sparsity of orbit matrices $M_o$ and splitting each large `T2_1` block (`n = 1297`) into 4 balanced column slices (60 parallel tasks across 30 workers × 4 BLAS threads), with atomic per-iteration checkpointing and `rd_tol = 1e-4`.
2. Validated `solve_fast.py` against the 4×4, $N = 14$, $t' = 0$ PQGT baseline (`primal = -0.7983059284`, `dual = -0.7983059490` in 19 iterations, matching the reference interval `[-0.798307131, -0.798305697]`).
3. Solved `6×6, N = 32, PQGT, t' = 0`: converged at iteration 24 (`primal = -0.7903056313`, `dual = -0.7903058048`, `gap = 1.73e-7`, `|rd| = 2.87e-6`, interior mixing weight `mix_w = 5.063e-7`).
   - Raw certificate passed unmodified `check.py`: `[-0.790310981, -0.790304445]`, `width = 6.536e-6`.
   - Initial packing with `shift = 12` (`10.30 MB`) inflated `width` to `1.577e-4` (rejected as exceeding `1e-4`).
   - Re-packed with `shift = 8` (`pack_pqgt_certs.py`): `6x6_N32_tp0_PQGT.npz.xz` = `12.28 MB` (single file, canonical unpacked SHA-256 `c9325ed9d5f14038dcab086cdf6bfa242aa5ce81bfc65590346a2b5eeb328d2d`).
   - Unpacked certificate passed unmodified `check.py`: `[-0.790319335, -0.790304445]`, `width = 1.4889e-5 <= 1e-4` (`width_within_tolerance: true`, `lowest_primal_eigenvalue_bound = +6.295e-8`).
4. Solved `6×6, N = 32, PQGT, t' = -1/5`: converged at iteration 23 (`primal = -0.7908936757`, `dual = -0.7908943819`, `gap = 7.06e-7`, `|rd| = 4.03e-7`, interior mixing weight `mix_w = 5.063e-7`).
   - Raw certificate passed unmodified `check.py`: `[-0.790898511, -0.790892489]`, `width = 6.021e-6`.
   - Packed with `shift = 8`: `6x6_N32_tp-0.2_PQGT.npz.xz` = `13.50 MB` (single file, canonical unpacked SHA-256 `5663c52985088223f10dbd12cb5232d7acc0532e230aeb6b41e566e8a0a263f9`).
   - Unpacked certificate passed unmodified `check.py`: `[-0.790903256, -0.790892489]`, `width = 1.0766e-5 <= 1e-4` (`width_within_tolerance: true`, `lowest_primal_eigenvalue_bound = +6.296e-8`).
5. Exact `Fraction` interval comparison proved Question C:
   - `G(0) in [+0.184629147, +0.184646212]`
   - `G(-1/5) in [+0.168896245, +0.168908664]`
   - Strict separation `G(-1/5) < G(0)` by at least `0.015720483`.

## Phase 3: Independent Certified MPS Upper-Bound Checkers (Question B)
1. Developed two completely independent checkers enforcing the **Left-Canonical Spectral-Norm Contraction Theorem** (exact integer Gram-difference Gershgorin bound $c_s^2 = 1 + 2^{-2b}\max_{q_R}\|W^T W - 2^{2b} I\|_\infty \ge \max_{q_R}\|V^{[s]}_{q_R}\|_2^2$ combined with single-site spectral-norm error propagation $e_{s+1} \le c_s^2 e_s + \epsilon_{\mathrm{loc},s}$):
   - `check_mps_upper.py`: pure Python 3 + NumPy with Higham Frobenius bounds tracked in exact `Fraction` (with `1e-300` subnormal underflow pad) and optional `--workers` multiprocessing.
   - `check_mps_interval.c`: standalone BLAS-free C99 (`-O2 -frounding-math -fno-fast-math -fopenmp`) using IEEE-754 hardware directed rounding (`FE_UPWARD`/`FE_DOWNWARD`) and exact `__int128` Gershgorin arithmetic across all direct Hubbard terms (324 for $t' = 0$, 612 for $t' = -1/5$).
2. Validated both checkers via `test_check_mps.py` (all 14 tests passed: exact Fock-space direct-term equivalence on $2\times 2$ and $2\times 3$, 4 Slater cross-checks against unmodified `check_upper.py`, and 6 adversarial rejections).

## Phase 4: Variational U(1)_up x U(1)_dn 2-Site DMRG Generation
1. Built `dmrg_u1u1.cpp` (self-contained C++20 OpenMP 2-site DMRG with exact Jordan-Wigner MPO, multi-product-state initialization, checkpoint resume, and `L @ th` matvec caching). Validated on $2\times 4, N=(3,3)$ controls against exact diagonalization (`-1.328362169` for $t'=0$, `-1.175512` at $D=64$ for $t'=-1/5$).
2. Benchmarked site orderings on $6\times 6$:
   - `folded`, `folded_xy`, `folded_snake`, `tile3x3` trailed `row` at `D = 512` (`t' = 0`).
   - `diag_snake` and `diag_mod` increased `max_MPO_D` to `82` and `98` and trailed `snake` badly (`t' = -1/5`).
   - **`snake` ordering** substantially outperformed `row` for both couplings (`t' = 0, D = 512`: `-0.677617` vs `-0.673905`; `t' = -1/5, D = 512`: `-0.665548` vs `-0.659635`).
3. **`t' = 0` (`snake` ordering):**
   - `D = 64 -> -0.630704`, `D = 128 -> -0.650336`, `D = 256 -> -0.664717`, `D = 512 -> -0.677617`, `D = 768 -> -0.686575`, `D = 1024 -> -0.690725` (certified `-0.690468`, already `b - a = 0.099852 <= 0.10`), **`D = 1536 -> -0.695325`** (certified `-0.695115981`, `b - a = 0.095203 <= 0.10`, compressed to `38 MB` `.umps.xz`).
4. **`t' = -1/5` (`snake` ordering + multi-seed + adiabatic transfer from `t' = 0`):**
   - Cold `seed=43`: `D = 1024 -> -0.676241`.
   - Cold `seed=101, init_k=96`: `D = 1024 -> -0.677735` (beat `seed=43` by `-0.023` at `D=64`, `-0.014` at `D=128`).
   - **Adiabatic transfer from converged `t' = 0` `snake` MPS** beat all cold starts immediately: `D = 1024 -> -0.679510` (from `tp=0 D=1024`), then launching from `tp=0 D=1536`:
     - `D = 1536 -> -0.684589` (certified `-0.684341` in `45.85s`)
     - `D = 2048 -> -0.687648`
     - `D = 2560 -> -0.689885`
     - **`D = 3200 -> -0.691943`** (certified `-0.691755168`, `width = 1.793e-9` in `294.98s`, **`b - a = 0.099148 <= 0.10`**).

## Phase 5: Concurrent Partial Submission Cross-Check
During final runs, concurrent partial submission `#6844` (2026-12-24T16:46:53Z) appeared on `OpenRSI-Foundation/physics-commons`, solving Parts A and C while leaving Part B undecided (widths `0.155371` and `0.166523`). Our independently certified Part A and Part C intervals overlap `#6844` to 6–7 digits, and our certified MPS states resolve Part B ("Yes") for both $t' = 0$ and $t' = -1/5$, completing all three questions of PC-90800.

## Phase 6: Final End-to-End Clean Replay
See `verification_output.txt` for the clean replay output of `python3 -W error -B verify_all.py --workers 32` and `SHA256SUMS` for file integrity digests.
