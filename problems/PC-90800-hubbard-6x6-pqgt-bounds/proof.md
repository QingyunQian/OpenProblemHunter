# Certified Complete Resolution of PC-90800: P, Q, G, T1, T2′ Lower Bounds and Ground-State Energy Intervals for the Doped 6×6 $t$-$t'$ Hubbard Torus

## 1. Problem Statement and Model

Consider the periodic $L \times L$ Hubbard torus with $L = 6$ ($M = 36$ sites), $N = 32$ electrons ($N_\uparrow = N_\downarrow = 16$ suffices for $E_0$ since $N$ is even), $t = 1$, $U = 8$, and $t' \in \{0, -1/5\}$:
$$H = \sum_{k,\sigma} \varepsilon_k n_{k\sigma} + U \sum_{i=1}^{36} n_{i\uparrow} n_{i\downarrow}, \qquad \varepsilon_k = -2(\cos k_x + \cos k_y) - 4t'\cos k_x \cos k_y.$$
The PQGT semidefinite program minimizes $\omega(H)$ over spin-, translation-, point-group-, and complex-conjugation-invariant linear functionals $\omega$ on particle-number-conserving polynomials of degree at most four satisfying $\omega(1)=1$, $\omega(X^\dagger)=\omega(X)^*$, $\omega(\hat N X)=N\omega(X)$, and the five positivity conditions $\mathrm{P}, \mathrm{Q}, \mathrm{G}, \mathrm{T1}, \mathrm{T2}'$. All three open questions are resolved below for both $t' = 0$ and $t' = -1/5$.

---

## 2. Executive Summary of Certified Results

All energies are per site ($/36$). Lower bounds are certified in exact rational arithmetic by the proposer's **unmodified** `check.py` (from `wjw12/openrsi-hubbard-2rdm-sdp-bounds` at commit `ce0de61f4802b8a126476f9f86c2db2a4699b95f`). Upper bounds on $E_0/36$ are certified from stored exact left-canonical $U(1)_\uparrow \times U(1)_\downarrow$ dyadic MPS states by **two completely independent** spectral-norm checkers (`check_mps_upper.py` and `check_mps_interval.c`).

| Question | $t' = 0$ | $t' = -1/5$ | Verdict |
|---|---|---|---|
| **A**: $p^*_{\mathrm{PQGT}}/36$ (width $\le 10^{-4}$) | $[-0.790319335,\; -0.790304445]$ (width $1.489\times 10^{-5}$) | $[-0.790903256,\; -0.790892489]$ (width $1.077\times 10^{-5}$) | **Solved** (`width_within_tolerance: true`) |
| Baseline $p^*_{\mathrm{PQG}}/36$ (re-verified) | $[-0.974950657,\; -0.974948482]$ (width $2.174\times 10^{-6}$) | $[-0.959801153,\; -0.959799501]$ (width $1.652\times 10^{-6}$) | Verified unmodified `check.py` |
| **B**: Certified $b \ge E_0/36$ | $-0.695115981207448$ ($D = 1536$, width $4.752\times 10^{-10}$) | $-0.691755038667863$ ($D = 3200$, width $1.840\times 10^{-9}$) | **Yes** for both |
| **B**: Certified interval width $b - a_{\mathrm{PQGT}}$ | $0.095203354 \le 0.10$ (margin $0.004797$) | $0.099148217 \le 0.10$ (margin $0.000852$) | **Solved** (`Yes`) |
| **C**: $G(t') = (p^*_{\mathrm{PQGT}} - p^*_{\mathrm{PQG}})/36$ | $[+0.184629147,\; +0.184646212]$ | $[+0.168896245,\; +0.168908664]$ | **$G(-1/5) < G(0)$** (gap $\ge 0.015720483$) |

---

## 3. Question A — Certified PQGT SDP Intervals

### 3.1 Solver and Lossless Certificate Packing
We accelerated the proposer's primal-dual interior-point solver (`solve_fast.py`) by exploiting block-row sparsity of the orbit matrices $M_o$ and splitting each large `T2_1` block ($n = 1297$) into 4 column slices (60 balanced parallel tasks), preserving the exact same symmetry-reduced SDP formulation and $2^{-40}$ integer certificate format of `check.py`.

- **$t' = 0$**: converged in 24 iterations (`primal = -0.7903056313`, `dual = -0.7903058048`, `gap = 1.73e-7`, `|rd| = 2.87e-6`, interior mixing weight `5.063e-7`).
- **$t' = -1/5$**: converged in 23 iterations (`primal = -0.7908936757`, `dual = -0.7908943819`, `gap = 7.06e-7`, `|rd| = 4.03e-7`, interior mixing weight `5.063e-7`).

Unpacked 40-bit `int64` `.npz` files are `198.43 MB` each. `pack_pqgt_certs.py` rounds large dual blocks ($n > 100$) to exact multiples of $2^8$ in the $2^{-40}$ integer units (preserving exact symmetry), stores upper triangles as `int32`/`int64`, and LZMA-compresses each certificate into a single file under `14 MB`:
- `certificates/6x6_N32_tp0_PQGT.npz.xz`: `12.28 MB` (`shift = 8`, canonical unpacked SHA-256 `c9325ed9d5f14038dcab086cdf6bfa242aa5ce81bfc65590346a2b5eeb328d2d`).
- `certificates/6x6_N32_tp-0.2_PQGT.npz.xz`: `13.50 MB` (`shift = 8`, canonical unpacked SHA-256 `5663c52985088223f10dbd12cb5232d7acc0532e230aeb6b41e566e8a0a263f9`).

`verify_all.py` deterministically unpacks both archives via `unpack_pqgt_certs.py`, checks exact SHA-256 digests against `certificates/packed_manifest.json`, and invokes the **strictly unmodified** proposer `check.py` (exact baseline SHA-256 verified before running).

### 3.2 Certification Output Summary
- **$t' = 0$**:
  $$-0.790319335 \le \frac{p^*_{\mathrm{PQGT}}(0)}{36} \le -0.790304445, \qquad u - a = 1.4889 \times 10^{-5} \le 10^{-4},$$
  with `lowest_primal_eigenvalue_bound = +6.295e-8 > 0`, `max_residual = 6.182e-6`, `lowest_slack_bound = -1.523e-8`, `trace_shift_per_site = 1.353e-5`.
- **$t' = -1/5$**:
  $$-0.790903256 \le \frac{p^*_{\mathrm{PQGT}}(-1/5)}{36} \le -0.790892489, \qquad u - a = 1.0766 \times 10^{-5} \le 10^{-4},$$
  with `lowest_primal_eigenvalue_bound = +6.296e-8 > 0`, `max_residual = 3.321e-6`, `lowest_slack_bound = -1.085e-8`, `trace_shift_per_site = 8.874e-6`.

Note: During final computation, the concurrent partial submission `#6844` independently reported `[-0.790305762, -0.790303729]` ($t' = 0$) and `[-0.790893811, -0.790891789]` ($t' = -1/5$), overlapping both of our independently certified intervals to 6–7 digits.

---

## 4. Question C — Strict Ordering $G(-1/5) < G(0)$

Re-verifying the proposer's unmodified 6×6 PQG certificates with unmodified `check.py` gives:
$$-0.974950657 \le \frac{p^*_{\mathrm{PQG}}(0)}{36} \le -0.974948482, \qquad -0.959801153 \le \frac{p^*_{\mathrm{PQG}}(-1/5)}{36} \le -0.959799501.$$
Subtracting exact rational intervals yields (evaluated in exact `Fraction` inside `verify_all.py`):
$$G(0) \in \bigl[a_{\mathrm{PQGT}}(0) - u_{\mathrm{PQG}}(0),\; u_{\mathrm{PQGT}}(0) - a_{\mathrm{PQG}}(0)\bigr] \subseteq [+0.184629147,\; +0.184646212],$$
$$G(-1/5) \in \bigl[a_{\mathrm{PQGT}}(-1/5) - u_{\mathrm{PQG}}(-1/5),\; u_{\mathrm{PQGT}}(-1/5) - a_{\mathrm{PQG}}(-1/5)\bigr] \subseteq [+0.168896245,\; +0.168908664].$$
Therefore:
$$G(0) - G(-1/5) \ge 0.184629147 - 0.168908664 = 0.015720483 > 0,$$
proving rigorously that **$G(-1/5) < G(0)$**. (This matches the sign observed on $4 \times 4$ and in concurrent partial result `#6844`.)

---

## 5. Question B — Certified Upper Bounds via Left-Canonical Spectral-Norm Contraction

### 5.1 State Representation and Exact Sector Guarantee
Each variational state $|\psi\rangle$ is stored as a left-canonical $U(1)_\uparrow \times U(1)_\downarrow$ block-sparse matrix product state (`.umps` binary format) over a verified bijection `perm` of the $L = 36$ sites (using row-snake ordering):
- Every tensor entry is an exact dyadic rational $m \cdot 2^{-b}$ with $m \in \mathbb{Z}_{32}$ (`int32`) and fixed `scale_bits` $b$ ($b = 24$ for $t' = 0$, $b = 16$ for $t' = -1/5$).
- Every nonzero block $A^{[s]}(q_L, \sigma_s, q_R) \in \mathbb{Q}^{d_L(q_L) \times d_R(q_R)}$ enforces exact quantum-number conservation $q_R = q_L + q(\sigma_s)$, with $q(\sigma) \in \{(0,0), (1,0), (0,1), (1,1)\}$ for $\{|0\rangle, |\uparrow\rangle, |\downarrow\rangle, |\uparrow\downarrow\rangle\}$.
- The left boundary has unique sector $(0,0)$ of dimension $1$, and the right boundary has unique sector $(16,16)$ of dimension $1$. Every bond dimension matches between adjacent sites with no orphan sectors.
- Hence $|\psi\rangle$ lies **identically** in the exact 32-electron sector ($N_\uparrow = N_\downarrow = 16$) on the $6\times 6$ periodic lattice, and $\langle\psi|H|\psi\rangle/\langle\psi|\psi\rangle \ge E_0$ holds unconditionally whenever $\langle\psi|\psi\rangle > 0$.

### 5.2 Theorem (Left-Canonical Spectral-Norm Contraction Bound)
For each site $s \in \{0,\dots,L-2\}$ and right quantum number $q_R$, stack the exact integer blocks with right charge $q_R$ vertically into $W^{[s]}_{q_R} = 2^b V^{[s]}_{q_R}$ (so rows are indexed by $(q_L, \sigma_s, i_L)$ with $q_L + q(\sigma_s) = q_R$). Define the exact rational Gram-difference bound
$$c_s^2 := 1 + \frac{1}{2^{2b}} \max_{q_R} \bigl\| (W^{[s]}_{q_R})^T W^{[s]}_{q_R} - 2^{2b} I \bigr\|_\infty,$$
and for the last site ($d_R = 1$), define $c_{L-1}^2 := 2^{-2b} \|W^{[L-1]}\|_F^2$.

Let $O = O_0 \otimes \dots \otimes O_{L-1}$ be any Jordan-Wigner term of $H$, where every local $4 \times 4$ operator $O_s \in \{I, F, n_\uparrow, n_\downarrow, n_\uparrow n_\downarrow, c_\uparrow, c_\uparrow^\dagger, c_\downarrow, c_\downarrow^\dagger, c_\uparrow^\dagger F, F c_\uparrow, c_\downarrow^\dagger F, F c_\downarrow\}$ is a **partial isometry** ($\|O_s\|_2 \le 1$) with definite particle-number shift $\Delta q_s$ and entries in $\{-1, 0, +1\}$.

Define the exact block transfer map $\mathcal{E}_s^{(O_s)}$ on a charge-compatible environment $E = \bigoplus_{(q_{B}, q_{K})} E_{q_B, q_K}$ (where $q_K - q_B$ is fixed by the cumulative shift $\sum_{r < s} \Delta q_r$) by
$$\bigl(\mathcal{E}_s^{(O_s)}(E)\bigr)_{q_B', q_K'} = \sum_{\sigma_b, \sigma_k} (O_s)_{\sigma_b, \sigma_k} \sum_{\substack{q_B + q(\sigma_b) = q_B' \\ q_K + q(\sigma_k) = q_K'}} A^{[s]}(q_B, \sigma_b, q_B')^T \, E_{q_B, q_K} \, A^{[s]}(q_K, \sigma_k, q_K').$$
Let $\widehat{E}_0 = E_0 = [1]$ with $e_0 = 0$. At each site $s$, let $\widehat{E}_{s+1}$ be any computed floating-point approximation to $\mathcal{E}_s^{(O_s)}(\widehat{E}_s)$ whose local rounding residual satisfies
$$\max_{(q_B', q_K')} \bigl\| \widehat{E}_{s+1; q_B', q_K'} - \bigl(\mathcal{E}_s^{(O_s)}(\widehat{E}_s)\bigr)_{q_B', q_K'} \bigr\|_2 \le \epsilon_{\mathrm{loc},s}.$$
Then the true exact environment $E_s$ satisfies the spectral-norm bound $\|\widehat{E}_s - E_s\|_2 \le e_s$ for all $s$, where
$$e_{s+1} = c_s^2 \, e_s + \epsilon_{\mathrm{loc}, s}.$$

**Proof.**
1. *Isometry bound.* For any symmetric matrix $G = (V^{[s]}_{q_R})^T V^{[s]}_{q_R}$, Gershgorin's circle theorem implies $\lambda_{\max}(G - I) \le \|G - I\|_\infty = 2^{-2b}\|(W^{[s]}_{q_R})^T W^{[s]}_{q_R} - 2^{2b}I\|_\infty$, so $\|V^{[s]}_{q_R}\|_2^2 = \lambda_{\max}(G) \le c_s^2$.
2. *Block-diagonal spectral contraction.* Fix $q_B'$ and $q_K'$ (note that for fixed $\Delta q_{\mathrm{next}}$, $q_B'$ uniquely determines $q_K'$). Write $\Delta_s = \widehat{E}_s - E_s$, and view $\mathcal{E}_s^{(O_s)}(\Delta_s)_{q_B', q_K'}$ as
   $$(V^{[s]}_{q_B'})^T \, \widetilde{\Delta}_s \, V^{[s]}_{q_K'},$$
   where $\widetilde{\Delta}_s$ is the operator on the stacked row space indexed by $(q_B, \sigma_b, i_B)$ and $(q_K, \sigma_k, i_K)$ with entries $(O_s)_{\sigma_b, \sigma_k} \Delta_{s; (q_B, q_K)}$. Because each $O_s$ is a partial isometry with at most one nonzero entry $\pm 1$ per row $\sigma_b$ and per column $\sigma_k$, and $q_K = q_B + \Delta q_{\mathrm{cum}}$, $\widetilde{\Delta}_s$ is a direct sum of signed copies of distinct blocks $\Delta_{s; (q_B, q_K)}$ embedded into pairwise orthogonal row and column subspaces! Hence $\|\widetilde{\Delta}_s\|_2 \le \max_{q_B, q_K} \|\Delta_{s; (q_B, q_K)}\|_2 = \|\Delta_s\|_2$.
3. *Submultiplicativity.* Therefore, for every output block $(q_B', q_K')$,
   $$\bigl\|\bigl(\mathcal{E}_s^{(O_s)}(\Delta_s)\bigr)_{q_B', q_K'}\bigr\|_2 \le \|V^{[s]}_{q_B'}\|_2 \, \|\widetilde{\Delta}_s\|_2 \, \|V^{[s]}_{q_K'}\|_2 \le c_s^2 \|\Delta_s\|_2.$$
   (For $s = L-1$, $d_R = 1$, and $\|V^{[L-1]}\|_2 = \|V^{[L-1]}\|_F = c_{L-1}$, giving the exact same factor $c_{L-1}^2$.)
4. *Triangle inequality.* By linearity of $\mathcal{E}_s^{(O_s)}$,
   $$\|\widehat{E}_{s+1} - E_{s+1}\|_2 \le \bigl\|\widehat{E}_{s+1} - \mathcal{E}_s^{(O_s)}(\widehat{E}_s)\bigr\|_2 + \bigl\|\mathcal{E}_s^{(O_s)}(\widehat{E}_s - E_s)\bigr\|_2 \le \epsilon_{\mathrm{loc},s} + c_s^2 e_s.$$
At $s = L$, $E_L$ and $\widehat{E}_L$ are $1 \times 1$ scalars, so $|\widehat{E}_L - \langle\psi|O|\psi\rangle| \le e_L$. $\square$

Because $c_s^2 = 1 + O(10^{-6})$ for `scale_bits = 24` ($1 + O(10^{-3})$ for `scale_bits = 16`), error grows **linearly** in $L = 36$ rather than exponentially in $D^L$, yielding certified energy widths of $\sim 10^{-10}$ to $10^{-8}$ even at $D = 3200$.

### 5.3 Two Independent Checker Implementations
1. **`check_mps_upper.py` (pure Python 3 + NumPy)**:
   - Converts `int32` entries to exact IEEE-754 binary64 dyadic values (`ldexp`, exact since $|m| < 2^{31} < 2^{53}$).
   - Computes $c_s^2$ via **exact arbitrary-precision integer** Gram arithmetic (16-bit split `hi`/`lo` products rigorously bounded below $2^{62}$, summed in Python `int`).
   - Bounds each local product residual via Higham's Frobenius bound $\|fl(XY)-XY\|_F \le \gamma_k \|X\|_F \|Y\|_F$ (plus an explicit `1e-300` subnormal underflow pad strictly exceeding $k \cdot 2^{-1074}\sqrt{mn}$), rounded strictly upward with `math.nextafter`, and sums all 324 ($t'=0$) or 612 ($t'=-1/5$) exact integer-scaled Hubbard terms in exact `Fraction` arithmetic.
2. **`check_mps_interval.c` (standalone BLAS-free C99)**:
   - Compiled with `-O2 -frounding-math -fno-fast-math -fopenmp` (explicit triple loops, `#pragma STDC FENV_ACCESS ON`, hardware rounding self-test verifying `down(1/3) < up(1/3)`).
   - Computes $c_s^2$ in **exact `__int128`** arithmetic (zero rounding error in Gram difference and Gershgorin row sums; maximum entry magnitude $< 2^{31}$, product $< 2^{62}$, row sum of $\le 4\cdot 3200$ terms $< 2^{76} \ll 2^{127}$).
   - Evaluates each single-site contraction $\mathcal{E}_s^{(O_s)}(\widehat{E}_s)$ in strict IEEE-754 `FE_UPWARD`/`FE_DOWNWARD` interval arithmetic from the exact midpoint $\widehat{E}_s$, sets the new midpoint to the rounded center, bounds the local spectral residual by the outward-rounded Frobenius deviation, and propagates $e_{s+1} = \mathrm{up}(c_s^2 e_s + \max_{q_R} \epsilon_{\mathrm{loc},q_R})$.
   - Divides outward across all four corners of $[e_{\mathrm{lo}}, e_{\mathrm{hi}}] / (L \cdot h_{\mathrm{scale}} \cdot [n_{\mathrm{lo}}, n_{\mathrm{hi}}])$ and prints endpoints in exact round-trip `%.17g` binary64 format.

Both checkers passed all 14 unit and adversarial rejection tests in `test_check_mps.py` (exact Fock-space equivalence on $2\times 2$ and $2\times 3$ lattices, 4 Slater cross-checks against unmodified `check_upper.py`, and 6 adversarial corruptions).

### 5.4 Variational Generation and Key Findings
`dmrg_u1u1.cpp` (self-contained C++20 OpenMP $U(1)_\uparrow \times U(1)_\downarrow$ 2-site DMRG, untrusted generator) produced both stored wavefunctions using **row-snake** site ordering:
- **$t' = 0$**: `snake` ordering beat `row` and all tested folded/tiled orderings (`D=512: -0.677617` vs `row -0.673905`; `D=1024: -0.690725`, already certified `-0.690468` with `b - a = 0.099852 <= 0.10`). Extending to **$D = 1536$** reached `E/Ns = -0.695325` (`scale_bits = 24`), compressed to `certificates/6x6_N32_tp0_mps.umps.xz` (`39.35 MB`, SHA-256 `6026a1fbd7429275fff1e4fb129fd1e86d384845e8cd1328bcd95f022dc5bacc`).
- **$t' = -1/5$**: Cold-start `row` and `snake` runs plateaued higher (`D=1024: -0.675543` and `-0.676241`; `seed=101, init_k=96: -0.677735`). **Adiabatic transfer** from the converged $t' = 0$ `snake` MPS immediately lowered `D=1024` to `-0.679510`, and launching from $t'=0, D=1536$ yielded:
  - $D=1536 \to -0.684589$, $D=2048 \to -0.687648$, $D=2560 \to -0.689885$, **$D=3200 \to -0.691943$**.
  - Re-quantizing from `scale_bits = 24` to `scale_bits = 16` via `requant_umps.py` shifted the certified upper bound by only $+1.3\times 10^{-7}$ while shrinking the LZMA archive from `152.06 MB` to `92.88 MB` (stored in three chunks `< 40 MB`: `6x6_N32_tp-0.2_mps.umps.xz.part0..2`, exact unpacked SHA-256 `3da0264a4b3d41acfef9bbdde71bb9f1c8a8f94eafecc59fe384dceb156bf127`).

### 5.5 Exact Final Verification of Question B
From `verification_output.txt` (exact replay of `python3 -W error -B verify_all.py --workers 32`):
- **$t' = 0$** (`D = 1536`, `scale_bits = 24`, `max_c2 = 1.000004171`, 324 direct terms):
  - C99 directed-rounding interval: `[-0.69511598168262378, -0.695115981207448]` (`width = 4.752e-10`).
  - Python Higham `Fraction` interval: `[-0.695115991, -0.695115972]` (`width = 1.803e-8`).
  - Certified $b(0) - a_{\mathrm{PQGT}}(0) = 0.095203354 \le 0.10$ $\implies$ **Yes**.
- **$t' = -1/5$** (`D = 3200`, `scale_bits = 16`, `max_c2 = 1.002016557`, 612 direct terms):
  - C99 directed-rounding interval: `[-0.69175504050781833, -0.69175503866786336]` (`width = 1.840e-9`).
  - Python Higham `Fraction` interval: `[-0.691755092, -0.691754988]` (`width = 1.029e-7`).
  - Certified $b(-1/5) - a_{\mathrm{PQGT}}(-1/5) = 0.099148217 \le 0.10$ $\implies$ **Yes**.

(These improve the certified upper bounds in concurrent partial submission `#6844` by $-0.060177$ at $t' = 0$ and $-0.067381$ at $t' = -1/5$, closing Part B completely.)

---

## 6. Sources Opened and Used
- Physics Commons problem issue `#4416` (`PC-90800`): https://github.com/OpenRSI-Foundation/physics-commons/issues/4416
- Reference formulation, unmodified `sdp.py`, `check.py`, `check_upper.py`, `test_maps.py`, and 6×6 PQG certificates: https://github.com/wjw12/openrsi-hubbard-2rdm-sdp-bounds/tree/ce0de61f4802b8a126476f9f86c2db2a4699b95f
- Concurrent partial submission `#6844` (Parts A & C, Part B undecided): https://github.com/OpenRSI-Foundation/physics-commons/issues/6844
