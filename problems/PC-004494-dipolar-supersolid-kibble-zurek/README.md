# PC-004494 — Kibble-Zurek Defect Scaling Across Interaction Quenches into a Two-Dimensional Dipolar Stripe Supersolid

This directory contains an analytical framework and homogeneous periodic mean-field c-field two-dimensional dipolar extended Gross–Pitaevskii (TW-eGPE) and real-time stochastic projected eGPE (SP-eGPE) study (**partial result**, scoped to the homogeneous periodic mean-field c-field model simulated here) for Physics Commons problem **PC-004494** (*Kibble-Zurek defect scaling across interaction quenches into a two-dimensional dipolar stripe supersolid*).

## Summary of Results (Theorems 1–3, Partial Result)

1. **Theorem 1 (Quasi-2D Tilted Dipolar Roton Spectrum, Vanishing Cubic Term, and Two-Sided Tricriticality):** Dipole tilt $`\alpha \in (0, \pi/2)`$ explicitly breaks $`SO(2) \to \mathbb{Z}_2\times\mathbb{Z}_2`$, pinching roton softening onto a single wavevector pair $`\mathbf{k}_R = (0, \pm k_R)`$ with positive anisotropic curvatures $`(c_\parallel, c_\perp)`$, gapping out competing $\pm 60^\circ$ triangular modes, and forcing $`u_3 \equiv 0`$ identically. Slaved-harmonic elimination ($`2k_R, 3k_R`$) gives closed-form canonical and grand-canonical quartic Landau coefficients $`u_4^{\mathrm{can}}`$ and $`u_4^{\mathrm{gc}}`$, pinpointing the continuous stripe window ($`n_0 l_z^2 \in (22.24, 662.44)`$ at $`\alpha = 55^\circ, a_{\mathrm{dd}}/l_z = 0.02`$) flanked by discontinuous boundaries at both low and high density.
2. **Theorem 2 (Stripe-Order Defects, Plaquette Phase-Winding Audit & Nonlinear Anisotropic Kibble–Zurek Scaling in the Homogeneous Mean-Field eGPE Model):** The complex $`U(1)`$ stripe envelope $`\Phi(\mathbf{r}, t)`$ hosts integer-quantized stripe edge dislocations ($`w = \pm 1`$, Burgers vector $`\mathbf{b} = \pm\lambda_R\hat{y}`$). Plaquette phase windings of $\arg\psi$ satisfy $`N_{\mathrm{sfv}} = 0`$ on all 240 runs at both $A = 0.05$ and $`A_{\mathrm{nl}} = 0.28`$, as well as at $75\%$ equilibrium saturation (`nl75`) for $\gamma = 1.0$ and slow ramps; however, **fast ramps at `nl75` ($`\tau_Q \le 200`$ for $\gamma = 0$, $`\tau_Q \le 105`$ for $`\gamma = 0.05`$) overshoot into deeply depleted inter-stripe troughs ($`C \approx 0.985\text{--}1.000`$, $`n_{\min}/\bar{n} \lesssim 0.03`$) where low-density trough phase slips occur** (e.g., $`\tau_Q = 55`$, run 0: $`N_{\mathrm{sfv}} = 130`$ at $\gamma = 0$ and $62$ at $\gamma = 0.05$, median minimum corner densities $0.067\,\bar{n}$ and $0.038\,\bar{n}$, only 1 plaquette above $0.20\,\bar{n}$ across all 240 `nl75` snapshots). Unitary TW-eGPE yields $z = 1$ scaling ($`n_{\mathrm{dis}} \propto \tau_Q^{-0.6755 \pm 0.0186}`$ at $A = 0.28$, $`\hat{t}_{75\%} \propto \tau_Q^{0.3347 \pm 0.0005}`$). Weakly damped SP-eGPE ($`\gamma = 0.05, k_B T = 0.08`$) provides **evidence consistent with $z = 1$ correlation-length scaling** ($`-(\zeta_{\ell_\parallel} + \zeta_{\ell_\perp}) = -0.6748`$ at $A = 0.28$, $-0.6850$ at `nl75`), while raw $`n_{\mathrm{dis}}`$ exponents flatten to $-0.6243 \pm 0.0132$ ($`A = 0.28`$) and $-0.5860 \pm 0.0126$ (`nl75`) via the exact identity $`\zeta_{n_{\mathrm{dis}}} = -(\zeta_{\ell_\parallel} + \zeta_{\ell_\perp}) + \zeta_{\mathrm{HLM}}`$ because fixed-$`k_B T`$ thermal fluctuations cause $`n_{\mathrm{dis}}\ell_\parallel\ell_\perp`$ to drift upward from $0.1651$ to $0.1928$ ($`\zeta_{\mathrm{HLM}} = +0.0505`$ / $`+0.0990`$). Strongly damped SP-eGPE ($`\gamma = 1.0`$) crosses over to $z = 2$ ($`n_{\mathrm{dis}} \propto \tau_Q^{-0.5443 \pm 0.0121}`$ at $A = 0.28$, $-0.5263 \pm 0.0162$ at `nl75`).
3. **Theorem 3 (Discontinuous Boundary — Exact 2D Townes/Thin-Wall Nucleation Barrier & Spinodal-vs.-Nucleation Dichotomy):** Across $`(a_s^{\mathrm{sp}}, a_s^{\mathrm{eq}})`$, critical elliptical stripe droplets obey thin-wall scaling near coexistence and exact linear spinodal vanishing via the 2D Townes soliton bounce, $`E_B^{\mathrm{sp}}(a_s) = \frac{2 I_T \sqrt{\kappa_\parallel\kappa_\perp} r'}{|u_4|}(a_s - a_s^{\mathrm{sp}})`$ with $`I_T = N_T/2 = 5.850448\dots`$. Verified in unitary TW-eGPE and real-time SP-eGPE ($`\gamma = 1.0`$): fast/low-$`T`$ ramps ($`\tau_Q \ll \tau_Q^{\mathrm{nuc}\leftrightarrow\mathrm{sp}}`$) supercool completely past $`a_s^{\mathrm{eq}}`$ and convert via spinodal instability below $`a_s^{\mathrm{sp}}`$ ($`\hat{t}_{\mathrm{sp}} \propto \tau_Q^{0.3303 \pm 0.0027}`$ unitary, $`\tau_Q^{0.5006 \pm 0.0044}`$ dissipative; reverse-ramp hysteresis loop width $`5.62\%`$), whereas slow thermal-bath ramps ($`\tau_Q \gg \tau_Q^{\mathrm{nuc}\leftrightarrow\mathrm{sp}}`$) nucleate localized elliptical droplets ($`\mathcal{K}_\Phi = 4.71 \pm 0.17 \gg 2`$) strictly inside $`(a_s^{\mathrm{sp}}, a_s^{\mathrm{eq}})`$, breaking KZ power-law scaling with logarithmic upward drift of $`a_s^{\mathrm{nuc}}(\tau_Q)`$ toward $`a_s^{\mathrm{eq}}`$.

## Contents

- `proof.md`: Complete self-contained proofs of Lemma 1.1 and Theorems 1–3, nonlinear 2D TW-eGPE and real-time SP-eGPE verification tables with 1000-resample bootstrap $\pm 1\sigma$ uncertainties, and 29 verified references.
- `verify_all.py`: Self-contained deterministic verification suite (Checks 1–5, 240 nonlinear 2D continuous-boundary realizations + Check 5 discontinuous-boundary real-time SP-eGPE/TW-eGPE suites; zero warnings under `python3 -I -W error verify_all.py`).
- `verification_output.txt`: Verbatim stdout from an independent clean replay of `verify_all.py`.
- `log.md`: Research, derivation, revision, and verification log.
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
