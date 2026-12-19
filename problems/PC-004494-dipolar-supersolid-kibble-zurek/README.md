# PC-004494 — Kibble-Zurek Defect Scaling Across Interaction Quenches into a Two-Dimensional Dipolar Stripe Supersolid

This directory contains a complete analytical theory and independent full nonlinear two-dimensional dipolar extended Gross–Pitaevskii (TW-eGPE) and real-time stochastic projected eGPE (SP-eGPE) verification for Physics Commons problem **PC-004494** (*Kibble-Zurek defect scaling across interaction quenches into a two-dimensional dipolar stripe supersolid*).

## Summary of Results (Theorems 1–3)

1. **Theorem 1 (Quasi-2D Tilted Dipolar Roton Spectrum, Vanishing Cubic Term, and Exact Two-Sided Tricriticality):** Dipole tilt $\alpha \in (0, \pi/2)$ explicitly breaks $SO(2) \to \mathbb{Z}_2\times\mathbb{Z}_2$, pinching roton softening onto a single wavevector pair $\mathbf{k}_R = (0, \pm k_R)$ with positive anisotropic curvatures $(c_\parallel, c_\perp)$, gapping out competing $\pm 60^\circ$ triangular modes, and forcing $u_3 \equiv 0$ identically. Exact slaved-harmonic elimination ($2k_R, 3k_R$) gives closed-form canonical and grand-canonical quartic Landau coefficients $u_4^{\mathrm{can}}$ and $u_4^{\mathrm{gc}}$, pinpointing the exact two-sided continuous stripe window (e.g., $n_0 l_z^2 \in (22.24, 662.44)$ at $\alpha = 55^\circ, a_{\mathrm{dd}}/l_z = 0.02$) flanked by discontinuous homogeneous-to-stripe boundaries at both low and high density.
2. **Theorem 2 (Stripe-Order Topological Defects, Real-Time SP-eGPE Dynamical Universality & Nonlinear Anisotropic Kibble–Zurek Scaling):** The complex $U(1)$ stripe envelope $\Phi(\mathbf{r}, t)$ hosts integer-quantized stripe edge dislocations ($w = \pm 1$, Burgers vector $\mathbf{b} = \pm\lambda_R\hat{y}$, unmodulated superfluid cores) with zero superfluid phase vortices ($\max N_{\mathrm{sfv}} = 0$). Real-time SP-eGPE $i\hbar\partial_t\psi = (1 - i\gamma)\mathcal{P}[\hat{H}_{\mathrm{eGPE}}\psi - \mu\psi] + \sqrt{2\gamma\hbar k_B T}\,\mathcal{P}[\xi]$ defines an exact crossover $\tau_Q^\times(\gamma) = \hbar^3(1+\gamma^2)\Omega_0^2 / (\gamma^3 E_{k_R}^3)$: both unitary TW-eGPE ($\gamma = 0$) and realistic weakly damped real-time SP-eGPE ($\gamma = 0.05$, $\tau_Q \ll \tau_Q^\times = 2.72\times 10^4$) dynamically yield underdamped $z = 1, \nu = 1/2$ scaling in the nonlinear regime ($A_{\mathrm{nl}} = 0.28$, $54.8\%$ of $A_{\mathrm{eq}}(4\%)$, non-Gaussian kurtosis $\mathcal{K}_\Phi = 1.61\text{--}1.73$: $n_{\mathrm{dis}} \propto \tau_Q^{-0.6755 \pm 0.0186}$ unitary and $\tau_Q^{-0.6243 \pm 0.0132}$ at $\gamma = 0.05$; $\hat{t}_{75\%} \propto \tau_Q^{0.3347 \pm 0.0005}$ confirming exact $D = 2$ log-cancellation), whereas strongly damped real-time SP-eGPE ($\gamma = 1.0$, $\tau_Q \gg \tau_Q^\times = 6.78$) dynamically crosses over within the same real-time equation to $z = 2$ ($n_{\mathrm{dis}} \propto \tau_Q^{-0.5443 \pm 0.0121}$, $-0.5263 \pm 0.0162$ at $75\%$ saturation; $7.7\sigma$ separation in $\ell_\parallel$ and $4.4\sigma$ in $n_{\mathrm{dis}}$). At $75\%$ equilibrium saturation ($\mathcal{K}_\Phi = 1.27\text{--}1.45$), the defect-area product settles at $n_{\mathrm{dis}}\ell_\parallel\ell_\perp \approx 0.1537\text{--}0.1540$ ($\sim 3\%$ nonlinear renormalization below the linear Gaussian Kac–Rice constant $1/(2\pi) = 0.1592$).
3. **Theorem 3 (Discontinuous Boundary — Exact 2D Townes/Thin-Wall Nucleation Barrier & Spinodal-vs.-Nucleation Dichotomy):** Across $(a_s^{\mathrm{sp}}, a_s^{\mathrm{eq}})$, critical elliptical stripe droplets obey thin-wall scaling near coexistence and exact linear spinodal vanishing via the 2D Townes soliton bounce, $E_B^{\mathrm{sp}}(a_s) = \frac{2 I_T \sqrt{\kappa_\parallel\kappa_\perp} r'}{|u_4|}(a_s - a_s^{\mathrm{sp}})$ with $I_T = N_T/2 = 5.850448\dots$. Verified in unitary TW-eGPE and real-time SP-eGPE ($\gamma = 1.0$): fast/low-$T$ ramps ($\tau_Q \ll \tau_Q^{\mathrm{nuc}\leftrightarrow\mathrm{sp}}$) supercool completely past $a_s^{\mathrm{eq}}$ and convert via spinodal instability below $a_s^{\mathrm{sp}}$ ($\hat{t}_{\mathrm{sp}} \propto \tau_Q^{0.3303 \pm 0.0027}$ unitary, $\tau_Q^{0.5006 \pm 0.0044}$ dissipative; reverse-ramp hysteresis loop width $5.62\%$), whereas slow thermal-bath ramps ($\tau_Q \gg \tau_Q^{\mathrm{nuc}\leftrightarrow\mathrm{sp}}$) nucleate localized elliptical droplets ($\mathcal{K}_\Phi = 4.71 \pm 0.17 \gg 2$) strictly inside $(a_s^{\mathrm{sp}}, a_s^{\mathrm{eq}})$, breaking KZ power-law scaling with logarithmic upward drift of $a_s^{\mathrm{nuc}}(\tau_Q)$ toward $a_s^{\mathrm{eq}}$.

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
  python3 -I -W error verify_all.py
```

Verify checksums:

```bash
shasum -a 256 -c SHA256SUMS
```
