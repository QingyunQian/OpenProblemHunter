# PC-004415: Location of the Change in Hessian Spectral Edge Inside the KHGPS Glass Phase

## Summary

We determine analytically and numerically the exact location, termination, and parameter dependence of the GOE-like to DIAG-like Hessian spectral-edge transition line ($\Lambda = 0$) inside the zero-temperature full replica-symmetry-breaking (full-RSB) glass phase of the KHGPS model with power-law bare stiffness distribution $P(\kappa) \propto (\kappa - \kappa_{\min})^\alpha$ on $[\kappa_{\min}, \kappa_{\max}]$, $\kappa_{\min} > 0$, $r = \kappa_{\max}/\kappa_{\min} > 1$.

### Main Results

1. **Exact Equivalence Inside the Full-RSB Glass Phase (Theorem 1):**
   Using the exact $T \to 0$ full-RSB Parisi–Fokker–Planck PDE and Pastur resolvent relation, we prove that for every $\alpha \in (-1/2, \alpha_0(r))$ (where $\alpha_0(r) = \frac{r-1}{r-2}$ for $r > 2$ and $\alpha_0(r) = +\infty$ for $1 < r \le 2$), the Hessian spectral-edge line $\Lambda = 0$ inside the marginally stable full-RSB phase coincides **identically** with the double-well onset $J^2\chi = \kappa_{\min}$:
   - For $J^2\chi < \kappa_{\min}$: $a_{\min} = \kappa_{\min} > J^2\chi$, $\gamma_{\max} < \infty$, and $\Lambda < \lambda_R(q_{\mathrm{EA}}) = 0$ (strictly GOE-like, $\rho_{\mathcal{M}}(\lambda) \sim \lambda^{1/2}$).
   - At $J^2\chi = \kappa_{\min}$: $a_{\min} = \kappa_{\min} = J^2\chi$ with no double wells, so $\Lambda = \lambda_R(q_{\mathrm{EA}}) = 0$.
   - For $\kappa_{\min} < J^2\chi < \kappa_{\max}$: double-well potentials push $a_{\min} = J^2\chi > \kappa_{\min}$ and generate a strictly positive nonlinear jump contribution $J^2\Delta_{\mathrm{DW}} > 0$ to $\lambda_R = 0$, forcing $\Lambda = J^2\Delta_{\mathrm{DW}} > 0$ (strictly DIAG-like, gapless $\mathcal{D}(\omega) \sim \omega^4$).

2. **Exact Termination & Correction of the Qualitative Sketch in `arXiv:2611.27564` Fig. 1 (Theorem 3):**
   - Contrary to the qualitative sketch in Fig. 1 of Pettinari, Lerner & Düring (`arXiv:2611.27564`), which drew the glass-phase transition line bending down and to the *right* toward $J \to \infty$ as $h \to 0$, the exact full-RSB line bends **down and to the left** ($J_{\mathrm{end}} < J_{\mathrm{sp}}$) and **always terminates at a finite zero-field endpoint $(J_{\mathrm{end}}(\alpha, r), h = 0)$** strictly inside the glass phase:
     $$J_c(h) < J_{\mathrm{RS}}^{\mathrm{cont}}(h) < J_{\mathrm{GD}}^{\mathrm{fRSB}}(h) \le J_{\mathrm{sp}} \qquad (0 \le h \le h_{\mathrm{sp}}).$$
   - Because of approximate Parisi–Toulouse invariance in full-RSB, $J_{\mathrm{GD}}(h)$ approaches $h = 0$ nearly vertically (almost constant over $0 \le h \lesssim 0.4\,h_{\mathrm{sp}}$).
   - At $h = 0$, the GOE-RSB phase occupies only a bounded finite coupling window $J \in (J_c(0), J_{\mathrm{end}}(\alpha, r))$.

3. **Exact Stiffness-Interval Reduction & Non-Monotonic $r$-Dependence (Theorem 2):**
   - Under rescaling by the interval width $w = \kappa_{\max} - \kappa_{\min}$ ($J = w\hat{J}$, $h = w^{3/2}\hat{h}$, $\chi = w^{-1}\hat{\chi}$), both $\kappa_{\min}$ and $\kappa_{\max}$ drop out of the $m_{\min} = 0$ full-RSB PDE. For *any* stiffness interval $[\kappa_{\min}, \kappa_{\max}]$, the entire glass-phase transition line is the level curve $\mathcal{S}_\alpha(\hat{J}, \hat{h}) \equiv \hat{J}^2\hat{\chi}(\hat{J}, \hat{h}; \alpha) = \frac{1}{r - 1}$.
   - At fixed $\kappa_{\min}$, the zero-field endpoint $J_{\mathrm{end}}(\alpha, r)/\kappa_{\min}$ is **strictly non-monotonic** in $r = \kappa_{\max}/\kappa_{\min}$:
     - Wide interval ($r \gg 1$): $J_{\mathrm{end}} \sim \sqrt{\frac{\alpha}{\alpha+1}\kappa_{\min}\kappa_{\max}}$ ($\alpha > 0$) and $\sim C_0 \sqrt{\kappa_{\min}\kappa_{\max}/\ln r}$ ($\alpha = 0$).
     - Narrow interval ($r \to 1^+$, homogeneous Kühn–Horstmann limit): while $(J_{\mathrm{sp}}, h_{\mathrm{sp}}) \to (+\infty, +\infty)$, the zero-field endpoint converges to a finite $\alpha$-independent universal constant $J_{\mathrm{end}}/\kappa_{\min} \to 1/\bar{\chi}_0 \approx 2.49$.
     - Minimum near $r^* \approx 3$: $J_{\mathrm{end}}/\kappa_{\min} \approx 1.312$ ($\alpha = 0.0$) and $\approx 1.154$ ($\alpha = 0.6$).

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

- `proof.md`: Complete analytical derivations (Theorems 1–3), full numerical tables across $\alpha$ and $r$, convergence audits, unconstrained GOE-RSB verification, and finite-$N$ L-BFGS ground-state Hessian verification.
- `khgps_fullrsb_solver.cpp`: Self-contained C++17 solver implementing exact RS equations, continuum $T=0$ full-RSB Parisi + Fokker–Planck PDE (Scharfetter–Gummel / Chang–Cooper / Sommers–Dupont), and finite-$N$ L-BFGS + Cholesky Hessian analysis.
- `verify_all.py`: Independent 7-suite verification script (Python 3 standard library + C++17 compiler).
- `verification_output.txt`: Exact captured output of `python3 verify_all.py`.
- `log.md`: Development and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory.
- `SHA256SUMS`: SHA-256 checksums for all tracked files in this directory.

## Quick Verification

```bash
python3 verify_all.py
```
