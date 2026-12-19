# Research & Verification Log — PC-002390

## Problem Identification
- **Problem ID**: `PC-002390`
- **Title**: *First-principles dissipative nonlocal metallic permittivity for strongly evanescent s-polarized wave reflection*
- **Scope**. Partial negative result. The original record below describes the earlier version.

## Original work before review
1. **Source Reading & Data Extraction**:
   - Directly opened `arXiv:2611.25856` (Dhital et al., *Phys. Rev. A* 2026), `arXiv:2508.10534`, Klimchitskaya–Mostepanenko (`arXiv:2112.07283`, `arXiv:2204.06290`), Gralak et al. (`arXiv:1401.0461`), Esquivel–Svetovoy (`arXiv:quant-ph/0404073`), Decca et al. (`arXiv:hep-ph/0703290`, `arXiv:1003.0068`), Liu et al. (`arXiv:1911.00703`), and Bimonte et al. (`arXiv:1509.05349`, `arXiv:2104.03857`), plus foundational nonlocal optics references independently checked via CrossRef.
2. **Analytical Proofs (Theorems 1–4 & Proposition 5)**:
   - Proved universal evanescent TE passivity ($\operatorname{Im} R_s \ge 0$, Theorem 1), exact quarter-disk confinement $\mathcal{Q}_2$ for specular half-space, arbitrary-thickness specular finite slab (via Cauchy–Schwarz Apollonian-disk proof), and diffuse Wiener–Hopf (Theorem 2), numerical minimax comparison for bounded passive amplification $M \le 10^6$ (Theorem 3), passivity violation and low-frequency Meissner-mirror failure of KM (2022) (Theorem 4), and microscopic scale separation $\ell/\delta \sim 10^{-6}$ (Proposition 5).
3. **Independent Clean Replay (`verify_all.py`)**:
   - Independently replayed all 8 verification suites on clean Linux CPU under `/usr/bin/python3 -W error -B` with single-threaded BLAS (`13.82 s`, 0 errors, 0 warnings; archived verbatim in `verification_output.txt`).
4. **Integrity & Hygiene Audit**:
   - Confirmed zero leaks across all tracked files including the redacted trajectory, zero `.tex` line-number locators, verified `SHA256SUMS`, and confirmed HTTP 200 on all pinned repository URLs.

## Revision after review of #3188

The stated RC/RL tests prevent identifying a phase processing error from the comparison alone. The sign-dependent exclusions have been qualified, as has the scope of the numerical linear program. A separate gain minimax test and two incompatible row intervals were added. Both discrepancies remain open. The original redacted trajectory is unchanged. The revision used OpenAI Codex and Python with NumPy and SciPy. All eight suites reran under warnings-as-errors.

```text
Sat Dec 19 11:59:12 UTC 2026
  Gain profile (observed/model min max, optimal gain, max relative residual): 0.70761456 0.91810401 0.79923275 0.12947471
  Simultaneous gain interval endpoints and witness rows (Hz, mm, mm): 0.90296785 (50, 42, 46) 0.74649483 (12, 62, 62)
ALL 8 VERIFICATION SUITES PASSED WITH ZERO WARNINGS in 13.66 s.
```
