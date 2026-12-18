# PC-004494 — Kibble-Zurek Defect Scaling Across Interaction Quenches into a Two-Dimensional Dipolar Stripe Supersolid

This directory contains a complete analytical theory and independent two-dimensional dipolar extended Gross–Pitaevskii equation (2D eGPE) verification for Physics Commons problem **PC-004494** (*Kibble-Zurek defect scaling across interaction quenches into a two-dimensional dipolar stripe supersolid*).

## Summary of Results (Theorems 1–3)

1. **Theorem 1 (Quasi-2D Tilted Dipolar Roton Spectrum, Vanishing Cubic Term, and Exact Two-Sided Tricriticality):** Dipole tilt $\alpha \in (0, \pi/2)$ explicitly breaks $SO(2) \to \mathbb{Z}_2\times\mathbb{Z}_2$, pinching roton softening onto a single wavevector pair $\mathbf{k}_R = (0, \pm k_R)$ with positive anisotropic curvatures $(c_\parallel, c_\perp)$, gapping out competing $\pm 60^\circ$ triangular modes, and forcing $u_3 \equiv 0$ identically. Exact slaved-harmonic elimination ($2k_R, 3k_R$) gives closed-form canonical and grand-canonical quartic Landau coefficients $u_4^{\mathrm{can}}$ and $u_4^{\mathrm{gc}}$, pinpointing the exact two-sided continuous stripe window (e.g., $n_0 l_z^2 \in (22.24, 662.44)$ at $\alpha = 55^\circ, a_{\mathrm{dd}}/l_z = 0.02$) flanked by discontinuous homogeneous-to-stripe boundaries at both low and high density.
2. **Theorem 2 (Stripe-Order Topological Defects & Exact Anisotropic Kibble–Zurek Scaling at the Continuous Boundary):** The complex $U(1)$ stripe envelope $\Phi(\mathbf{r}, t)$ hosts integer-quantized stripe edge dislocations ($w = \pm 1$, Burgers vector $\mathbf{b} = \pm\lambda_R\hat{y}$, unmodulated superfluid cores) with zero superfluid phase vortices ($\arg\psi$) at freeze-out. Damped Bogoliubov dynamics yields an exact crossover $\tau_Q^\times(\eta_d)$ between underdamped unitary KZ scaling ($z=1, \nu=1/2$: $\hat{t}_{\mathrm{KZ}} \propto \tau_Q^{1/3}$, $\ell_{\parallel,\perp} \propto \tau_Q^{1/3}$, $n_{\mathrm{dis}} \propto \tau_Q^{-2/3}$, with exact $D=2$ log-cancellation in nonlinear-match freeze-out) and overdamped dissipative KZ scaling ($z=2, \nu=1/2$: $\hat{t}_{\mathrm{KZ}} \propto \tau_Q^{1/2}$, $\ell_{\parallel,\perp} \propto \tau_Q^{1/4}$, $n_{\mathrm{dis}} \propto \tau_Q^{-1/2}$). Both regimes share exact universal invariants: Gaussian correlator $G_\Phi$, aspect ratio $\ell_\parallel/\ell_\perp = \sqrt{c_\parallel/c_\perp}$, and Kac–Rice / Halperin–Liu–Mazenko defect-area invariant $n_{\mathrm{dis}}\ell_\parallel\ell_\perp = 1/(2\pi)$.
3. **Theorem 3 (Discontinuous Boundary — Exact 2D Townes/Thin-Wall Nucleation Barrier & Spinodal-vs.-Nucleation Dichotomy):** Across the metastable window $(a_s^{\mathrm{sp}}, a_s^{\mathrm{eq}})$, critical elliptical stripe droplets obey thin-wall scaling near coexistence and exact linear spinodal vanishing via the 2D Townes soliton bounce, $E_B^{\mathrm{sp}}(a_s) = \frac{2 I_T \sqrt{\kappa_\parallel\kappa_\perp} r'}{|u_4|}(a_s - a_s^{\mathrm{sp}})$ with $I_T = N_T/2 = 5.850448\dots$. Fast/low-$T$/quantum-noise ramps ($\tau_Q \ll \tau_Q^{\mathrm{nuc}\leftrightarrow\mathrm{sp}}$) supercool completely past $a_s^{\mathrm{eq}}$ and convert via spinodal roton instability below $a_s^{\mathrm{sp}}$ (obeying spinodal KZ scaling from $a_s^{\mathrm{sp}}$ with wide reverse-ramp hysteresis), whereas slow thermal-bath ramps ($\tau_Q \gg \tau_Q^{\mathrm{nuc}\leftrightarrow\mathrm{sp}}$) nucleate localized elliptical droplets ($\mathcal{K}_\Phi \gg 2$) strictly inside $(a_s^{\mathrm{sp}}, a_s^{\mathrm{eq}})$, breaking KZ power-law scaling with logarithmic upward drift of $a_s^{\mathrm{nuc}}(\tau_Q)$ toward $a_s^{\mathrm{eq}}$.

## Contents

- `proof.md`: Complete self-contained proofs of Lemma 1.1 and Theorems 1–3, nonlinear 2D dipolar eGPE verification tables, and 29 verified references.
- `verify_all.py`: Self-contained deterministic SymPy + 2D dipolar eGPE (TW-eGPE & SP-eGPE) verification suite (Checks 1–5, zero warnings under `python3 -W error -B`).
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
