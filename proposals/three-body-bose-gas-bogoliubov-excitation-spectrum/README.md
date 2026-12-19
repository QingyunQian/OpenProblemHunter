# Universal Bogoliubov Excitation Spectrum of a 3D Gross–Pitaevskii Bose Gas with Three-Body Interactions

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration suite for **Conjecture 6** of P. T. Nam, J. Ricaud, and A. Triay (*Dilute Bose gas with three-body interaction: Recent results and open questions*, *J. Math. Phys.* **63**, 061103, 2022; `arXiv:2202.13967v3`, §5.2), still open following M. Brooks (*Forum Math. Sigma* **13**, 2025; `arXiv:2406.19886v2`), whose $O(N^{1/4})$ torus energy resolution leaves the $O(1)$ excitation spectrum unresolved.

## Problem Summary

For $N$ bosons with purely three-body Gross–Pitaevskii interaction $N V(N^{1/2}(x_i - x_j, x_i - x_k))$ (either in a confining trap $V_{\mathrm{ext}}$ or on the flat unit three-torus $\Lambda = [-1/2, 1/2]^3$), does the low-lying excitation spectrum of $H_N^{\mathrm{GP}} - \inf\sigma(H_N^{\mathrm{GP}})$ converge as $N \to \infty$ to finite sums $\sum_{i \ge 1} n_i e_i$ ($n_i \in \mathbb{N}_0$) of the positive eigenvalues of the Bogoliubov operator
$$E = \Bigl(D^{1/2}\bigl(D + b_{\mathcal{M}}(V) u_0^4\bigr)D^{1/2}\Bigr)^{1/2}$$
(which reduces on $\Lambda$ to the universal phonon dispersion $e_p = \sqrt{|p|^4 + b_{\mathcal{M}}(V)|p|^2}$ for $p \in (2\pi\mathbb{Z})^3 \setminus \{0\}$)?

## Files

- `verify.py`: Pure Python 3 standard-library calibration suite verifying flat-torus symplectic Bogoliubov diagonalization and 3D renormalized vacuum-sum UV convergence, solving the trapped 3D quintic Gross–Pitaevskii ground state and radial Bogoliubov–de Gennes excitation spectrum in a harmonic trap, and calibrating the energy-scale hierarchy.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -W error -B verify.py
```
