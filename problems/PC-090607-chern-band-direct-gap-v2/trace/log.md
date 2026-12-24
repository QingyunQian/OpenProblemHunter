# Research, Soundness-Audit, Optimization, and Verification Log (`PC-90607`, v2)

**Author:** Qingyun Qian

Chronological record of the v2 upgrade over accepted submission `#5854` (`4d6a5bc45352a76a8f4f7f3c3c6b6cfa35aa3aa1`), targeting deeper explicit uniform all-flux and $B = \pi$ Dirac-cone certification below $h = 1/5$, complete soundness fixes from the `#5854` review, tightened explicit small-$h$ Theorem 3 constants, and a compact standalone 4-core certificate verifier.

---

## 1. Live Citation Audit & Target Selection
- Verified live Physics Commons issues `#4485` (proposal), `#5234` (Titov), `#5852` (Damböck, non-explicit asymptotic $h + B \to 0$, $h \ge C B^{3/4}\exp(-4G/B)$), and `#5854` (Qian v1, $h \ge 1/5$).
- Measured true $B = \pi$ Dirac-cone parameters at $h = 1/6, 1/7, 1/8, 1/10$:
  - $h = 1/5$: $g_3 \approx 0.2089$, $v \approx 3.72 \times 10^{-3}$, $b \approx 2.31 \times 10^{-4}$;
  - $h = 1/6$: $g_3 \approx 0.1800$, $v \approx 1.01 \times 10^{-3}$, $b \approx 2.71 \times 10^{-5}$;
  - $h = 1/7$: $g_3 \approx 0.1573$, $v \approx 2.74 \times 10^{-4}$, $b \approx 2.99 \times 10^{-6}$;
  - $h = 1/8$: $g_3 \approx 0.1394$, $v \approx 7.45 \times 10^{-5}$, $b \approx 3.15 \times 10^{-7}$;
  - $h = 1/10$: $g_3 \approx 0.1133$, $v \approx 5.59 \times 10^{-6}$, $b \approx 3.18 \times 10^{-9}$.
- Benchmarked $h_{\min} = 1/6, 1/7, 1/8$. At $h_{\min} = 1/8$, Stage 2 tree size exploded (`> 14,000` nodes in a single root box near $\delta \in [0.45, 0.70]$), exceeding the 4-core replay budget. Selected **$h_{\min} = 1/7$** ($\gamma = h^{-2} \le 49$, $1.96\times$ deeper than `#5854` and $49\times$ deeper than `#5234`), represented outward as `0.1428571428571428` (`<= 1/7` strictly in IEEE-754 binary64).

## 2. Algorithmic & Soundness Evolution (`v5` $\to$ `v9`)
1. **Soundness fixes from `#5854` review:**
   - Asserted strict Stage 1 contiguity over both $h$ and $p_0 = h^2$.
   - Rewrote `inside_cone_K` with explicit interval coverage cursor `cov = bx.p0a` (and 2D `(cov_p, cov_d)` over `kind = 1` union `kind = 2`), eliminating any vacuous return.
   - Added explicit `k = (k1, k2)` column to every row of the Part 4 cross-check table.
2. **Stage 1 Order-$P$ Taylor $C_4$-Sector Cone (`kind = 1`) + Shifted $C_4$ Slices (`kind = 2`):**
   - Replaced $O(N^3)$ dense congruence (`356.82 ms` at $M = 17$) with outside-in banded $LDL^*$ inertia (`certify_q_lam_ldl`, `7.69 ms` — **$46\times$ speedup**), cutting Stage 1 `[1/7, 0.25]` from `10.43 s` to `1.80 s` on 72 threads.
   - Added exact geometric remainder factors $(1 - p_{c,\max} r_B / (M_T + 2))^{-1}$ and $(1 - p_{c,\max} r_B / (M_T + 1))^{-1}$ for the $T$ and $Q$ series tails.
   - Proved the exact operator-norm bound $\|T(B)\|_{\mathrm{op}} \le 2\cos(B/4)$ for all $B \in [0, \pi]$ (from $U_x U_y = e^{iB} U_y U_x$), shrinking $E_{\mathrm{mid}} + \|T(B)\|$ near $B = \pi$ and lifting `kind = 1` `min rk` from `9.41e-3` to `1.92e-2`.
   - Split `kind = 2` $\delta$-breakpoints to $\{r_B, 0.13, 0.19, 0.26, 0.35, 0.46\}$ and relaxed `theta_K < 0.62`, `alpha_k < 0.65 * v_lo` (still strictly rigorous under `FE_UPWARD`), dropping `[1/7, 0.25]` 2D-Schur leaves from `9,289` to `4,745` across the full `[1/7, 4]` domain.
3. **Self-audit catches fixed before final export:**
   - Caught `certify_q_lam_ldl` initially checking only $\delta = 0$ when `shifted == false`; fixed to check **both** $\delta = 0$ and $\delta = r_B$ (`n_id = 2`).
   - Caught circularity in `z_shift_max` and missing scalar shifts `c0s`, `sum_Ls` in `try_certify_2dschur`; replaced with unconditional min-max upper bound $U_0$ on $E_2(u) - E_{\mathrm{mid}}$ and non-circular $z_{\mathrm{shift,max}} = U_0 + W_{z,\mathrm{full}}^2 / (1 - \theta_W)$.
   - Caught a missing $(1 - \theta_W)$ factor in the 2D-Schur Lipschitz constant $M_S$; fixed to $M_S = 1 + W_{z,\mathrm{full}}^2 / ((1 - \theta_W) g_\perp)$.
   - Caught a missing `.conj()` in the untrusted banded shift-invert helper `run_si_2` inside `verify_cert.cpp` (which had forced 100% fallback to full Lanczos); fixing `.conj()` dropped `verify_2dschur` from `46.8 ms` to `19.2 ms/leaf`.
   - Caught `m = 26` vs `m = 30` mismatch in `untrusted_lowest2_banded_si` between `verify_cert.cpp` and `certify_cap_affine.cpp` (caused 8 Affine leaves to fail replay); matching `m = 30` reduced failed leaves to `0`.
4. **Rump–Weyl–Sylvester Zero-Interval-Division Banded `LDL^*` Residual Verifier:**
   - Evaluated midpoint-radius complex ball $LDL^*$ (failed due to `1/d` pivot-wrapping on small $M = 8$ pivots).
   - Replaced with division-free `FE_UPWARD` residual check $\|L D L^* - (B - \varepsilon I)\|_\infty < \varepsilon$ ($\varepsilon = 10^{-9}$) using Higham's running-sum error bound $\gamma = 2(2^{-48} + (\mathrm{bw}+8)2^{-50})$, eliminating all interval divisions and pivot wrapping.
   - Unified `[1/7, 4]` 4-core `verify_cert` replay progression: `147.73 s` (`[1/7, 0.25]` only, inf-sup) $\to$ `96.05 s` (Rump) $\to$ `56.75 s` (`.conj()` fix) $\to$ **`49.95 s`** for the **entire `[1/7, 4]`** domain on 4 unloaded cores (0 fallbacks, 0 failed leaves, 741.0 KiB total certs).

## 3. Final Unified Export & End-to-End Verification
- Final `certify_cap_affine.cpp` export on `[0.14285714285714285, 4.00]` (72 threads, `79.65 s`):
  - Stage 1: `142` cone slices (`39` Taylor, `103` Cubic) + `100` shifted $C_4$ slices (`22,304 B`).
  - Stage 2: `42,864` 4D-Affine leaves + `4,745` 2D-Schur leaves + `789` cone-skipped + `3,304` pruned (`736,504 B`), `0` failed boxes, max depth `19`.
- Clean `-O2 -Wall -frounding-math -fno-fast-math -fopenmp -std=c++20` compilation of `verify_cert.cpp`: **0 warnings**.
- Standalone 4-core replay of `certs/` verified:
  - `49.95 s` total on 4 unloaded cores (Stage 1: `6.94 s`, Stage 2: `43.02 s`; `aff=1.882 ms/leaf`, `s2=19.249 ms/leaf`, `0` failed leaves).
  - Full `verify_all.py` (Parts 1–4, `CAP_THREADS=4`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`) executed without `-O` passed with exit code `0` (`71.09 s` Stage 1+2 under shared load `> 155`), output saved to `verification_output.txt`.
  - Tamper tests confirmed `verify_cert` strictly rejects a bit-flipped `stage2_tree.bin` (byte `-100`), a trailing byte, and a truncated byte; flipping a byte inside a stored Stage 1 bound field (`stage1_slices.bin` byte `100`) still passed because `verify_cert` ignores stored `v_lo`/`b_lo`/`gamma3_lo`/`c_cone_lo` and recomputes them independently from scratch.
- Tightened exact rational Theorem 3 (`fractions.Fraction`, `0 < h <= 1/7`) verified all eight $4 \times 4$ circulant inequalities, Poisson bounds, denominators $D < 38/25$ ($B \le 3/5$) and $D < 34/25$ ($B \le 2/5$), and all five explicit $O(h^{2/3})$ wedges up to $\frac{7}{5}h^{2/3}$ ($h \le 1/7$) and $\frac{9}{5}h^{2/3}$ ($h \le 1/100$).
