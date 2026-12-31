# PC-006680: Renormalization-Group Origin of the $1/\ln L$ Corrections at the Integer Quantum Hall Transition

## Overview

This directory contains the complete analytical proof, exact C++17/OpenMP Chalker–Coddington torus network solver, independent Python verification suite, and full redacted session trajectory for **PC-006680** (*Renormalization-group origin of the $1/\ln L$ corrections at the integer quantum Hall transition*).

## Headline Results

1. **Rigorous Elimination of Single-Sector $\mathrm{GL}(r|r)_4$ and Single-Coupling Flows (Theorems 1–3):**
   - Exact Schur-complement calculation shows $\Delta_q(\gamma) = q(1-q)/n + q^2(1-\gamma)/n^2$, so exact finite-$L$ Weyl symmetry ($\Delta_q = \Delta_{1-q}$, $\Delta_1 = 0$) strictly locks the Gade–Wegner coupling to $\gamma(L) \equiv 1$ ($\beta_\gamma \equiv 0$) and excludes $O_M = \mathrm{STr}(J M \bar{J} M^{-1})$.
   - Exact Stokes' theorem (verified to $10^{-14}$) proves that the connected 2-loop spatial integral $\mathcal{I}_2(v; a, R) = \int_{|u|>a,|u-v|>a,|u|<R} \frac{d^2u}{u^2(\bar{u}-\bar{v})^2} = -\pi/R^2 \to 0$ vanishes identically in any symmetric hard-disk UV cutoff, reconciling Zirnbauer (arXiv:2106.01291 Sec. 4.2) with the exact all-orders Guruswamy–LeClair–Ludwig result ($\beta_\delta \equiv 0$, $\beta_\gamma \neq 0$) for $O_I = \mathrm{STr}(J I \bar{J} I^{-1})$.
   - Any analytic single real marginal coupling with two-sided attraction across $\sigma_{xx}^\ast = 2/\pi$ starts at odd cubic order ($\sim \pm (\ln L)^{-1/2}$), incompatible with both $1/\ln L$ scaling and the observed CC1/CC2 sign reversal of $R_{q,L}(x)$.
2. **Proposed Two-Coupling Marginal RG Flow & Exact Point-Contact Coupling Dependence (Theorems 4–5):**
   - A minimal parity-even, Weyl-symmetric ($\gamma=1$) two-coupling marginal flow $(g_1, g_2)$—pairing a one-sided marginally irrelevant extended-sector coupling $g_1 \ge 0$ (nonzero $h^\vee > 0$ flavor-locking sector $\widehat{\mathfrak{sl}}(4)_0$ and/or marginal quartic Goldstone curvature $\varepsilon > 0$ off the nilpotent $\mathrm{U}(1,1|2)$-orbit) with the two-sided stiffness offset $g_2 = \frac{1}{2\pi\sigma_{xx}} - \frac{1}{4}$—satisfies $\dot{g}_1 = -b_1 g_1^2 - b_2 g_2^2 + \dots$, $\dot{g}_2 = -c g_1 g_2 - d g_2^3 + \dots$, yielding two-sided stability and exact $1/\ln L + \mathcal{O}((\ln\ln L)/(\ln L)^2)$ leading residuals across all three stable classes, with a large-$|g_2|$ transient $(\ln L)^{-1/2}$ crossover.
   - Exact first-order conformal perturbation theory of the integrated three-point GFF torus correlator $M_q(c,o)$ shows $R_{q,L}(x) = A_q(L) - g_2(L)\mathcal{D}_q^{\mathrm{GFF}}(x) - [g_2(L) + \lambda_1 g_1(L)]\mathcal{D}_q^{\mathrm{dress}}(x) + \mathcal{O}(g^2)$, predicting a sign-flipping stiffness mode $u_2 = g_2$ and a sign-invariant positive dressing asymmetry $u_1 = \frac{1}{n_d} - \frac{1}{n_g} = \lambda_1 g_1 > 0$.
3. **Exact Chalker–Coddington Torus Verification Across 4 Critical Families (CC1, Geo-CC1, CC2a, CC2b):**
   - Exact unitary Redheffer-star-product torus simulations (`cc_torus.cpp`, matching dense $(I-QU)^{-1}|c\rangle$ to $1.98 \times 10^{-15}$) confirm (i) sign reversal of $R_{q,L}(x)$ between CC1/Geo-CC1 and CC2a/CC2b, (ii) universal positive dressing excess $u_1 > 0$ across all four families ($3\text{–}13\times$ $\chi^2/\mathrm{dof}$ reduction), (iii) shift-invariant shape-ratio asymmetry $3.162 \pm 0.156$ (below $2/\pi$) vs. $2.348 \pm 0.058$ (above $2/\pi$) bracketing the equal-stiffness benchmark $2.6279$ ($4.90\sigma$ from 3 $x$-points; $>15\sigma$ full profile), and (iv) exact Callan–Symanzik anomalous-dimension drift in CC2b.

## Files

- [proof.md](proof.md) — Complete analytical derivation (Theorems 1–5) and numerical analysis.
- [cc_torus.cpp](cc_torus.cpp) — Exact C++17/OpenMP Redheffer-star-product Chalker–Coddington torus solver (CC1, Geo-CC1, CC2).
- [verify_all.py](verify_all.py) — Independent Python/NumPy/SciPy verification suite for Theorems 1–5 and network validation.
- [verification_output.txt](verification_output.txt) — Captured output of `verify_all.py` (`ALL 5 VERIFICATION CHECKS PASSED`).
- [log.md](log.md) — Chronological research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory.
- [SHA256SUMS](SHA256SUMS) — SHA-256 checksums for all tracked files.
