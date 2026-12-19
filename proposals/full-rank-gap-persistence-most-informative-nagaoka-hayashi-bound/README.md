# Full-Rank Gap Persistence Between the Most Informative and Nagaoka–Hayashi Bounds

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for the sole remaining open cell in Table 2 of Conlon, Suzuki, Lam, and Assad (`arXiv:2208.07386v4`, Nov 24, 2026): whether a strict single-copy relaxation gap $C_{\mathrm{MI}}^{(1)} > C_{\mathrm{NH}}^{(1)}$ between the exact locally unbiased bound $C_{\mathrm{MI}}$ and the Nagaoka–Hayashi SDP bound $C_{\mathrm{NH}}$ for a **full-rank** quantum statistical model ($S \succ 0$) must persist for every finite copy number $M \ge 1$.

## Problem Summary

In finite-dimensional multiparameter quantum estimation, full-rank gap persistence is now completely established for $(C_{\mathrm{MI}}, C_{\mathrm{SLD}})$, $(C_{\mathrm{MI}}, C_{\mathrm{H}})$, $(C_{\mathrm{NH}}, C_{\mathrm{H}})$, $(C_{\mathrm{NH}}, C_{\mathrm{SLD}})$, and $(C_{\mathrm{H}}, C_{\mathrm{SLD}})$, while rank-deficient counterexamples closing single-copy gaps at $M = 2$ exist for $(C_{\mathrm{MI}}, C_{\mathrm{NH}})$, $(C_{\mathrm{MI}}, C_{\mathrm{H}})$, $(C_{\mathrm{MI}}, C_{\mathrm{SLD}})$, and $(C_{\mathrm{NH}}, C_{\mathrm{H}})$ (`arXiv:2208.07386v4`, `arXiv:2609.36874v1`). For the remaining pair $(C_{\mathrm{MI}}, C_{\mathrm{NH}})$ with full-rank states $S \succ 0$, strict single-copy gaps exist (certified rationally on a faithful 7-level 3-parameter witness by Yamagata, `arXiv:2612.19789v1`, Prop. C.1: $C_{\mathrm{NH}}^{(1)}(I_3) \le 352/225 < 8/5 \le C_{\mathrm{MI}}^{(1)}(I_3)$), but whether any full-rank model can close this gap at finite $M \ge 2$ remains open.

## Files

- `verify.py`: Independent Python 3 + NumPy verification suite (`~0.05 s` runtime) verifying Yamagata's exact 7-level full-rank single-copy witness (`C_MI - C_NH >= 8/225`), the full-rank qubit baseline and Theorem 27 $O(1/\sqrt{M})$ envelope, and Schur–Weyl reduced dimensions for $d = 7$, $M = 1 \dots 4$.
- `verification_output.txt`: Verbatim stdout from running `verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -B verify.py
```
