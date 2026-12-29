# Real-Time Metastability and Hysteresis in Tilted Dipolar Supersolid Transitions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Problem: **PC-005720** (`PC-5720`) — full analytical and 3D real-time numerical solution.

## Summary of Result

For $^{164}\mathrm{Dy}$ ($N = 200{,}000$, $a_{\mathrm{dd}} = 131\,a_0$, surfboard harmonic trap $(\nu_x, \nu_y, \nu_z) = (40, 20, 150)\,\mathrm{Hz}$, $T = 60\,\mathrm{nK}$, dipole tilt $\alpha$ in the $x$–$z$ plane; anchored to `arXiv:2610.28621` and `arXiv:2608.20327`), we combine multi-mode Landau–Brazovskii theory, Kibble–Zurek and Kurkijärvi–Kramers dynamical scaling, and >220 full 3D real-time TeGPE / TWA-TeGPE / SPTeGPE simulations:

1. **Non-monotonic three-regime real-time hysteresis under opposite $a_s$-ramps:** At $T = 60\,\mathrm{nK}$ ($\gamma = 0.015$), slow-ramp hysteresis ($r = 0.03\,a_0/\mathrm{ms}$) reveals a reentrant transition order:
   - **Small tilt ($\alpha = 0^\circ$, triangular):** First-order cubic-triad transition with persistent plateau $\Delta a_M = +0.791\,a_0$ ($\Delta a_C = +0.841\,a_0$), shrinking $5.3\times$ with temperature ($+4.104 \to +2.622 \to +1.231 \to +0.779\,a_0$ across $T = 0, 30, 60, 100\,\mathrm{nK}$ at $r = 0.06\,a_0/\mathrm{ms}$) and widening to $+2.198\,a_0$ under unitary quantum-only TWA ($\gamma = 0$).
   - **Intermediate tilt ($\alpha = 50^\circ$, pure stripe):** Continuous second-order onset whose apparent fast-ramp hysteresis ($\Delta a_M = +1.990\,a_0$ at $r = 0.25\,a_0/\mathrm{ms}$) collapses as a power law $r^{\zeta_{\mathrm{KZ}}}$ ($\zeta_{\mathrm{KZ}} = 2/3$ unitary, $1/2$ damped) to $\Delta a_M = -0.097\,a_0 \approx 0$ at $r = 0.03\,a_0/\mathrm{ms}$.
   - **Large tilt ($\alpha = 80^\circ$, reentrant multi-stage stripe):** Magnetostrictive quartic-coupling reversal and discrete finite-trap stripe-count barriers restore a strong first-order plateau $\Delta a_M = +1.483\,a_0$ ($\Delta a_C = +1.532\,a_0$, $\mathcal{A}_C = 1.691\,a_0$) at $r = 0.03\,a_0/\mathrm{ms}$.
2. **Triangular-to-stripe tilt ramps & closed-vs-open dichotomy:** At $a_s = 89.0\,a_0$, density contrast remains saturated at $C_{\mathrm{del}} \approx 0.99$ in both directions while the noise-immune angular-sector order parameter $\rho_{\triangle/\parallel}$ exposes a persistent $+14.04^\circ$ morphological hysteresis ($r_\alpha = 0.15\,^\circ/\mathrm{ms}$), which softens $3.8\times$ to $+3.65^\circ$ at $a_s = 93.0\,a_0$. Unlike the unmodulated-to-modulated transition, unitary TWA ($\gamma = 0$) *narrows* the morphological loop to $+6.22^\circ\text{--}7.79^\circ$ (vs $+16.13^\circ$ under $\gamma = 0.015$) because undamped collective stripe-undulation excitations catalyze earlier stripe-to-droplet breakup.
3. **Six real-time trajectory diagnostics separating coexistence & hold nucleation from continuous lag:** (i) zero-rate extrapolation of $\Delta\lambda_{\mathrm{hys}}(r)$ (nonzero plateau + logarithmic Kurkijärvi creep $\ln^{1/\beta_B^\pm}(1/r)$ with asymmetric spinodal barrier exponents $\beta_B^+ = 3/2$ vs $\beta_B^- \in \{2, 3\}$, vs $r^{\zeta_{\mathrm{KZ}}} \to 0$), (ii) two-branch constant-parameter holds ($\alpha = 50^\circ$ collapses to $\Delta M = -0.030, B_C = 0.316$ within $10\,\mathrm{ms}$, whereas $\alpha = 0^\circ$ at $92.85\,a_0$, $\alpha = 80^\circ$ at $96.8\,a_0$, and $a_s = 89\,a_0$ at $60^\circ$ sustain separated plateaus with $B_C = 0.93\text{--}0.996$), (iii) barrier-protected Arrhenius hold nucleation ($\alpha = 0^\circ, 92.55\,a_0$: 0/4 decay over $160\,\mathrm{ms}$ at $T_{\mathrm{noise}} = 0$ vs stochastic $\tau_{\mathrm{MLE}} = 33.3 \to 26.4 \to 15.0\,\mathrm{ms}$ at $T_{\mathrm{noise}} = 30, 60, 100\,\mathrm{nK}$ with fixed jump time $\tau_{\mathrm{jump}} \approx 16\text{--}18\,\mathrm{ms}$), (iv) ensemble bimodality $B_C > 5/9$ and transient variance bursts, (v) switching-slope sharpening $\max|dM/da_s| \propto r^{-1}$ vs finite equilibrium saturation, and (vi) contrast/pattern decoupling ($\rho_{\triangle/\parallel}$ vs $C_{\mathrm{del}}$) and transient KZ defect inflation of $R = S_2/S_1$.

## Files

- [proof.md](proof.md): Complete analytical derivations (Theorems 1–3), microscopic calibrations, and full 3D real-time simulation tables.
- [dipolar3d_sim.cpp](dipolar3d_sim.cpp): Standalone C++17 3D TeGPE / TWA-TeGPE / canonical SPTeGPE solver (runtime `libfftw3f` acceleration + built-in double-precision mixed-radix FFT fallback).
- [verify_all.py](verify_all.py): Self-contained 5-suite verification script (Bogoliubov $H_{\mathrm{T}}$ & tilted slab kernel, Landau–Brazovskii & Kibble–Zurek/Kurkijärvi ODEs, live 3D conservation, opposite ramps, holds, and dataset scaling regressions).
- [verification_output.txt](verification_output.txt): Recorded stdout of `python3 verify_all.py --quick` (all 5 suites passing in 41.3 s).
- [log.md](log.md): Research, debugging, and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory.
- [SHA256SUMS](SHA256SUMS): SHA-256 integrity checksums for all committed files.

## Reproduce

```bash
python3 verify_all.py          # full 5-suite verification (48x80x24 live 3D checks)
python3 verify_all.py --quick  # fast compact (32x64x16) live 3D verification (~45 s)
```

Requires Python 3 (`numpy`) and a C++17 compiler (`g++`).
