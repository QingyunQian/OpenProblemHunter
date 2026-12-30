# PC-004415: Location of the Change in Hessian Spectral Edge Inside the KHGPS Glass Phase

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Summary

Under the marginal full-RSB equations the physical edge change is located by J²χ = k, k = κ_min. Its dimensionless level-set representation covers the stiffness intervals. A new bound 1 ≤ J/k ≤ 3 + √(r + 5 + 3|h|/k^(3/2)) rules out escape to infinite coupling at small field. With k = 0.1 and r = 10 the computed branches reach zero field near J = 0.164 for α = 0 and J = 0.18952 for α = 0.6. The formal zero-field RS continuation is below the interior dAT instability. The ordering relative to the special point and the detailed curve geometry are numerical observations. The singular r → 1 limit has effective stiffness zero. I withdraw the previous numerical value for its continuum susceptibility and endpoint.

These are computational predictions under the assumptions of the full-RSB treatment. Grid differences are resolution diagnostics. Global uniqueness and ordering of the curves are not asserted.

### Key Quantitative Results ($\kappa_{\min} = 0.1$, $\kappa_{\max} = 1.0$, $r = 10$, $\alpha_0 = 1.125$)

| $\alpha$ | $J_c(0)$ (dAT) | $J_{\mathrm{end}}$ ($h=0$, full-RSB) | $J_{\mathrm{sp}}$ (special pt) | $h_{\mathrm{sp}}$ | $(J_{\mathrm{sp}} - J_{\mathrm{end}})/(J_{\mathrm{sp}} - J_c(0))$ |
|---:|---:|---:|---:|---:|---:|
| $-0.25$ | $0.114391$ | $0.1615$ | $0.178739$ | $6.849 \times 10^{-2}$ | $26.8\%$ |
| $0.00$ | $0.137138$ | $0.16375 \pm 0.00007$ | $0.167602$ | $1.780 \times 10^{-2}$ | $12.6\%$ |
| $0.30$ | $0.163156$ | $0.17422 \pm 0.00005$ | $0.174932$ | $4.006 \times 10^{-3}$ | $6.0\%$ |
| $0.60$ | $0.186675$ | $0.189518 \pm 0.00001$ | $0.189602$ | $5.676 \times 10^{-4}$ | $2.9\%$ |
| $0.80$ | $0.200416$ | $0.20097$ | $0.200977$ | $5.841 \times 10^{-5}$ | $1.2\%$ |
| $1.125$ | $0.218282$ | $0.218282$ | $0.218282$ | $0$ | $0\%$ |

## Files

- `proof.md`: Sign criterion, scaling reduction and a finite-coupling bound, full numerical tables across $\alpha$ and $r$, convergence audits, unconstrained GOE-RSB verification, and finite-$N$ L-BFGS ground-state Hessian verification.
- `khgps_fullrsb_solver.cpp`: Self-contained C++17 solver implementing exact RS equations, continuum $T=0$ full-RSB Parisi + Fokker–Planck PDE (Scharfetter–Gummel / Chang–Cooper / Sommers–Dupont), and finite-$N$ L-BFGS + Cholesky Hessian analysis.
- `verify_all.py`: Independent 7-suite verification script (Python 3 standard library + C++17 compiler).
- `verification_output.txt`: Exact captured output of `python3 verify_all.py`.
- `log.md`: Development and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted original AI session trajectory.
- `SHA256SUMS`: SHA-256 checksums for all tracked files in this directory.

## Quick Verification

```bash
python3 verify_all.py
```
