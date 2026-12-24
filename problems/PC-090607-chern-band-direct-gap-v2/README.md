# PC-090607 (v2): Uniform All-Flux Direct Gap ($`h \ge 1/7`$), $`B=\pi`$ Dirac Cone, Tightened Explicit $`O(h^{2/3})`$ Wedges, and Fast 4-Core Standalone Certificate Verifier

**Problem:** `PC-90607` ([proposal #4485](https://github.com/OpenRSI-Foundation/physics-commons/issues/4485)), building on earlier accepted solutions [#5234](https://github.com/OpenRSI-Foundation/physics-commons/issues/5234) (D. Titov), [#5852](https://github.com/OpenRSI-Foundation/physics-commons/issues/5852) (J. Damböck), and [#5854](https://github.com/OpenRSI-Foundation/physics-commons/issues/5854) (Q. Qian, commit `4d6a5bc45352a76a8f4f7f3c3c6b6cfa35aa3aa1`).

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), https://github.com/QingyunQian)

**Claim:** Partial result — extends explicit uniform all-flux ($`0 \le B < \pi`$, including irrational fluxes) direct-gap positivity and full $`B = \pi`$ Dirac-cone ("cone going up") resolution down to $`h \ge 1/7`$ ($`\gamma = h^{-2} \le 49`$, $`49\times`$ deeper than `#5234` and $`1.96\times`$ deeper than `#5854`), sharpens the $`[1, 4]`$ bound over `#5854`, fixes every soundness issue identified in the `#5854` review, adds a **741.0 KiB** standalone binary certificate with a zero-discovery **4-core independent verifier** (`verify_cert.cpp`, **49.95 s** on 4 unloaded cores; **71.09 s** under heavy shared load in `verification_output.txt`), and tightens the explicit pure-analytic $`O(h^{2/3})`$ small-$`h`$ wedges on $`0 < h \le 1/7`$.

---

## Comparison with Prior Accepted Solutions

| Regime | `#5234` (Titov) | `#5852` (Damböck) | `#5854` (Qian v1) | **This Submission (v2)** |
|---|---|---|---|---|
| $`h \ge 4`$, all $`B \in [0, \pi)`$, all $`k`$ | $`\ge \cos(B/2)/400000`$ | — | $`\ge \frac{9}{100}\cos(B/2)`$ | **$`\ge \frac{9}{100}\cos(B/2)`$** (exact rational Thm 1) |
| $`1 \le h \le 4`$, all $`B \in [0, \pi)`$, all $`k`$ | $`\ge \cos(B/2)/400000`$ | — | $`\ge 2.047858\times 10^{-2}\cos(B/2)`$ | **$`\ge 2.376460\times 10^{-2}\cos(B/2)`$** ($`> \frac{1}{43}\cos(B/2)`$) |
| $`1/5 \le h < 1`$, all $`B \in [0, \pi)`$ | Open | — | $`\ge 5.615863\times 10^{-5}\cos(B/2)`$ | **$`\ge 3.280264\times 10^{-5}\cos(B/2)`$** (plus $`B=\pi`$ cone) |
| $`1/7 \le h < 1/5`$, all $`B \in [0, \pi)`$ | Open | — | Open | **$`\ge 4.185431\times 10^{-8}\cos(B/2)`$** ($`\ge 2.169\times 10^{-7}`$ on $`[1/6, 4]`$) |
| $`B = \pi`$ Dirac cone ("cone going up") | Open | — | Resolved for $`h \ge 1/5`$ | **Resolved for $`h \ge 1/7`$** ($`v \ge 2.73\times 10^{-4}`$, $`b \ge 2.94\times 10^{-6}`$, $`g_3 \ge 7.61\times 10^{-2}`$) |
| Small $`h`$, explicit wedge | $`B \le h/2 \implies h/32`$ | Asymptotic $`h + B \to 0`$, $`h \ge C B^{3/4}e^{-4G/B}`$ (non-explicit $`C`$) | $`h \le 1/5`$: $`B \le \frac{6}{5}h^{2/3} \implies \frac{1}{40}h^{4/3}`$ | **$`h \le 1/7`$: $`B \le \frac{7}{5}h^{2/3} \implies \frac{1}{68}h^{4/3}`$**; $`B \le \frac{6}{5}h^{2/3} \implies \frac{15}{68}h^{4/3}`$; $`B \le h^{2/3} \implies \frac{15}{34}h^{4/3}`$; $`h \le 1/100`$: $`B \le \frac{9}{5}h^{2/3} \implies \frac{2}{25}h^{4/3}`$ |
| Standalone replay & cert size | — | — | 26.17 s (72 threads, discovery) | **49.95 s (4 cores, zero-discovery replay)**, **741.0 KiB** certs |
| Benchmark $`(3/10, \pi/2, (1/2, 1/2))`$ | — | — | $`[0.097652551222, 0.097652551223]`$ | **$`[0.097652551222, 0.097652551223]`$** |

### Soundness Fixes Applied Relative to `#5854`
1. **Strict Stage 1 contiguity over both $`h`$ and $`p_0 = h^2`$:** Endpoints and every adjacent slice satisfy $`h_{b,i} \ge h_{a,i+1}`$ and $`p_{0b,i} \ge p_{0a,i+1}`$.
2. **Non-vacuous cone coverage (`inside_cone_K`):** Tracks an explicit interval cursor `cov = bx.p0a` (and 2D `(cov_p, cov_d)` across `kind = 1` union `kind = 2`), returning `cov >= bx.p0b` with zero vacuous returns.
3. **Both $`\delta`$-endpoints in `certify_q_lam_ldl`, non-circular `z_shift_max`, and exact $`M_S`$:** Verifies $`\lambda_3`$ at both $`\delta = 0`$ and $`\delta = r_B`$ (for `kind = 1`) and both $`\delta_a, \delta_b`$ (for `kind = 2`); derives $`U_0`$ unconditionally via min-max on $`P_0`$; and restores the missing $`(1 - \theta_W)`$ factor in the 2D-Schur Lipschitz constant $`M_S = 1 + W_{z,\mathrm{full}}^2 / ((1 - \theta_W) g_\perp)`$.
4. **Explicit `k = (k1, k2)` column** on every row of the Part 4 numerical cross-check table in `verify_all.py` and `proof.md`.
5. **Independent standalone verifier** (`verify_cert.cpp`) performing exact EOF checks, zero-trust Stage 1 recomputation, Rump–Weyl–Sylvester 2×2 inertia self-test, and strict `FE_UPWARD` replay of all 142+100 Stage 1 slices and 42,864+4,745 Stage 2 leaves.

---

## Files & Reproduction

| File | Description |
|---|---|
| `proof.md` | Full self-contained proof of Theorems 1, 2 (Order-$`P`$ Taylor cone + shifted $`C_4`$ slices + Rump banded `LDL^*` + 2D-Schur + 4D Affine), and tightened Theorem 3 |
| `verify_cert.cpp` | Standalone zero-discovery C++20 `FE_UPWARD` certificate verifier (compiles with `-O2 -Wall`, 0 warnings) |
| `certify_cap_affine.cpp` | Full C++20 discovery and binary-certificate exporter (`--full` reproduction) |
| `certs/stage1_slices.bin` | Binary Stage 1 slice manifest (`PC91`, 22,304 B) |
| `certs/stage2_tree.bin` | Binary Stage 2 partition tree (`PC92`, 736,504 B) |
| `verify_all.py` | End-to-end verification suite (default: 4-core fast replay + exact rational Theorems 1 & 3 + Part 4 cross-checks; `--full`: from-scratch discovery + replay) |
| `verification_output.txt` | Captured clean output of `verify_all.py` |
| `trace/log.md` | Chronological engineering, optimization, soundness-audit, and verification log |
| `trace/session_trajectory_redacted.jsonl` | Redacted UTC-timestamped session trajectory |
| `SHA256SUMS` | SHA-256 manifest of all tracked files in this directory |

### Reproduction Commands
Default fast verification (4-core certificate replay, exact rational Theorems 1 & 3, Part 4 cross-checks):
```bash
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 CAP_THREADS=4 python3 verify_all.py
```
Optional from-scratch certificate reproduction and cross-verification:
```bash
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 CAP_THREADS=4 FULL_CAP_THREADS=72 python3 verify_all.py --full
```
Verify checksums:
```bash
sha256sum -c SHA256SUMS
```
