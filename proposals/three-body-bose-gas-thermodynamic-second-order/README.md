# Second-Order Thermodynamic Ground-State Energy of a Dilute 3D Bose Gas with Three-Body Interactions

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration suite for **Conjecture 8** of P. T. Nam, J. Ricaud, and A. Triay (*Dilute Bose gas with three-body interaction: Recent results and open questions*, *J. Math. Phys.* **63**, 061103, 2022; `arXiv:2202.13967v3`, §5.4), sharpened to an explicit second-order coefficient in **Remark 1** of M. Brooks (*Second-order energy expansion of Bose gases with three-body interactions*, *Forum Math. Sigma* **13**, 2025; `arXiv:2406.19886v2`).

## Problem Summary

For $N$ bosons in $\Omega = [-L/2, L/2]^3$ interacting via a smooth, compactly supported, non-negative, three-body permutation-symmetric potential $V \in C_c^\infty(\mathbb{R}^6)$, does the thermodynamic ground-state energy per unit volume satisfy the exact second-order low-density expansion as $\rho \to 0^+$:
$$e_{\mathrm{3B}}(\rho) = \frac{1}{6}\,b_{\mathcal{M}}(V)\,\rho^3 + \bigl(\gamma(V) - \mu(V) - \sigma(V)\bigr)\,\rho^4 + o(\rho^4),$$
where $\gamma(V)$, $\mu(V)$, and $\sigma(V)$ are Brooks's explicit unconfined three-, two-, and four-body microscopic correlation constants?

## Files

- `verify.py`: Pure Python 3 standard-library verification and calibration suite checking the 3-body and 4-body relative-coordinate kinetic matrices $\mathcal{M}, \mathcal{M}_*$, exact dilation scaling and Gross–Pitaevskii-to-thermodynamic matching, exact 6D modified-Bessel spherical-barrier scattering energy, and weak-coupling Gaussian negative-sign and non-universality identities.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -W error -B verify.py
```
