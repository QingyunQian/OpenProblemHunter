# PC-002390 — First-Principles Dissipative Nonlocal Metallic Permittivity for Strongly Evanescent s-Polarized Wave Reflection

This directory contains a complete first-principles microscopic electrodynamic derivation, universal passivity/nonlocality obstruction theorems (Theorems 1–4 & Proposition 5), experimental systematics diagnostics, and full dual-regime verification against Dhital et al. (2026) and precision Au–Au Casimir benchmarks for Physics Commons problem **PC-002390**.

## Summary of Results

1. **First-Principles Dissipative, Causal, Nonlocal Metallic Response:** Derived both semiclassical Boltzmann–Chambers (`BC`) and gauge-invariant quantum Lindhard–Mermin / Kliewer–Fuchs (`KF`, including exact equilibrium quantum Landau orbital diamagnetism) under specular half-space, specular finite slab ($D = 2.5\,\mathrm{cm}$), and diffuse Wiener–Hopf (`WH`) boundary prescriptions—satisfying upper-half-plane analyticity, Onsager symmetry ($\le 2.23\times 10^{-16}$), strict passivity, Matsubara Kramers–Kronig ($9.70\times 10^{-15}$), exact $f$-sum rule ($5.74\times 10^{-15}$), and exact extreme anomalous ratio $Z_s^{\mathrm{diff}}/Z_s^{\mathrm{spec}} = 9/8$ (to $3.97\times 10^{-15}$).
2. **Exact Universal Passivity & Bounded-Amplification Obstruction Theorems (Theorems 1–3):**
   - **Theorem 1:** By Poynting's theorem, every passive linear planar medium obeys $\operatorname{Im} R_s(\omega, k_\parallel) \ge 0$ for all $\omega > 0, k_\parallel > \omega/c$ in $\exp(-i\omega t)$ (correcting the misreading of Gralak et al. 2015).
   - **Theorem 2:** For every passive nonmagnetic permittivity under specular half-space, specular finite slab of any $D > 0$, or diffuse Wiener–Hopf, $R_s \in \mathcal{Q}_2$ ($\operatorname{Re} R_s \le 0, 0 \le \operatorname{Im} R_s \le 1, |R_s| \le 1$), bounding $\operatorname{Im} B_x^{(r)}(h, x) \le \mathcal{U}(x, h) \in [0.0376, 21.253]\,\mathrm{nT}$—violated by Dhital et al.'s reported $+19.16\text{–}108.74\,\mathrm{nT}$ by **$4.1\times\text{–}649.1\times$ at $12\,\mathrm{Hz}$** and **$116.8\sigma\text{–}405.5\sigma$ at $50\,\mathrm{Hz}$**.
   - **Theorem 3:** Exact convex minimax LP over all 30 $(h, x)$ profiles proves that even hypothetical passive amplification $0 \le \operatorname{Im} R_s \le M = 10^6$ is excluded at **$\ge 18.56\sigma$ ($12\,\mathrm{Hz}$) to $\ge 101.71\sigma$ ($50\,\mathrm{Hz}$)**.
3. **Passivity Violation of KM (2022) & Scale Separation (Theorem 4 & Proposition 5):** Proves Klimchitskaya–Mostepanenko's phenomenological $\varepsilon_T^{\mathrm{KM}}$ emits active energy ($\operatorname{Im}\varepsilon_T^{\mathrm{KM}} < 0$) for all $k > \gamma/v^{\mathrm{Tr}}$ and collapses Cu to a lossless Meissner mirror at $12\text{--}50\,\mathrm{Hz}$ (failing Dhital et al. $13\times$ worse than Drude, $\chi^2/\mathrm{dof}|B| = 845.5$ vs $64.9$), while microscopic Cu nonlocality shifts $R_s$ by only $10^{-12}\text{–}5\times 10^{-7}$ ($\le 2.1\times 10^{-4}\,\mathrm{nT}$).
4. **Dual-Regime Quantitative Confrontation & SR830 Phase-Sign Diagnosis:**
   - **Regime A (Dhital et al., 150 complex + 60 phase points):** Converting the SR830 lock-in phase-lead sign ($e^{+i\omega t}$) to the Maxwell $e^{-i\omega t}$ phasor ($\varphi_{\mathrm{Maxwell}}^{(r)} = -\theta_{\mathrm{SR830}}$) collapses the 150-point median phase residual from **$43.29^\circ \to 0.98^\circ$** and reduces Fig. 5 phase $\chi^2/\mathrm{dof}$ by **$1642\times$** ($22824.1 \to 13.9$); 3D axisymmetric finite-disk modeling ($R = 16.9\,\mathrm{cm}$) rules out lateral edge effects ($+0.13\%\text{--}1.24\%$).
   - **Regime B (100 Au–Au Casimir points: Decca 2007, Liu 2019, Bimonte 2021):** First-principles BC specular, BC diffuse (WH), and KF quantum models shift local Drude by only $-0.002\%$ to $-0.354\%$, leaving all three benchmarks excluded ($0/30, 8/30, 0/40$ in band; vs. non-passive KM and lossless plasma fitting $30/30, 30/30, 40/40$).

## Contents

- `proof.md`: Complete derivation, Theorems 1–4 & Proposition 5, full two-regime comparison tables, experimental systematics diagnostics, and 19 verified references.
- `verify_all.py`: Deterministic, self-contained 8-suite verification script embedding all 150+60 Dhital et al. points and 100 Au–Au Casimir points (zero warnings under `python3 -W error -B`, runs in ~14 s).
- `verification_output.txt`: Verbatim stdout from an independent clean replay of `verify_all.py`.
- `log.md`: Research, derivation, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted AI solver trajectory.
- `SHA256SUMS`: Integrity checksums for all tracked artifacts.

## Reproducibility

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -B verify_all.py
```

Verify checksums:

```bash
shasum -a 256 -c SHA256SUMS
```
