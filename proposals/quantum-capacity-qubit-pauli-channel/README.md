# Quantum Capacity of a General Qubit Pauli Channel (`op_43d4aca67bd52554`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_43d4aca67bd52554`**: determining the exact unassisted quantum capacity $\mathcal{Q}(\Lambda_{\mathbf{p}})$ of a general qubit Pauli channel across the full three-dimensional probability simplex $\Delta_3$, including the exact two-dimensional boundary surface separating zero and positive capacity.

## Problem Summary

For any probability vector $\mathbf{p} = (p_I, p_X, p_Y, p_Z) \in \Delta_3$ ($p_i \ge 0$, $\sum_i p_i = 1$), the qubit Pauli channel acts on a qubit density operator $\rho$ as
$$\Lambda_{\mathbf{p}}(\rho) = p_I \rho + p_X X\rho X + p_Y Y\rho Y + p_Z Z\rho Z.$$
By the Lloyd–Shor–Devetak theorem (`Dev05`, Proposition 7), its unassisted quantum capacity (without classical communication assistance or preshared entanglement) is the regularized coherent information
$$\mathcal{Q}(\Lambda_{\mathbf{p}}) = \sup_{n \ge 1} \frac{1}{n} \max_{\rho_{A^n}} I_c\!\left(\rho_{A^n}, \Lambda_{\mathbf{p}}^{\otimes n}\right), \qquad I_c(\rho, \mathcal{N}) = S(\mathcal{N}(\rho)) - S(\mathcal{N}^c(\rho)).$$

- **Open question:** Determine $\mathcal{Q}(\Lambda_{\mathbf{p}})$ throughout the entire three-dimensional Pauli probability simplex $\Delta_3$—including rank-3 boundary faces (such as the two-Pauli channel $p_Y = 0$), strongly biased-noise channels ($p_Z \gg p_X, p_Y$), and the exact two-dimensional zero/positive-capacity boundary surface $\partial\{\mathbf{p} \in \Delta_3 : \mathcal{Q}(\Lambda_{\mathbf{p}}) > 0\}$ relative to the algebraic antidegradability surface $\sqrt{p_{\max}} = \sum_{j \ne \max}\sqrt{p_j}$.
- **Distinction from 1D subfamilies (`PC-000248`, `PC-006558`, `PC-008724`):** Those Physics Commons entries restrict to measure-zero one-dimensional slices inside $\Delta_3$—the isotropic depolarizing ray $\mathbf{p} = (1-q, q/3, q/3, q/3)$ and the equal-rate independent $XZ$ curve $\mathbf{p} = ((1-r)^2, r(1-r), r^2, r(1-r))$—leaving rank-3 faces, biased-noise superadditivity regimes, and the full 2D positivity boundary surface across $\Delta_3$ open.

## Files

- `verify.py`: Pure Python 3 standard library calibration suite (`0.0050 s` runtime) verifying the exact quartic factorization of the Pauli antidegradability surface across 200 seeded points and 4 simplex strata, cross-checking the closed-form $m = 3$ repetition-code rate against brute-force $16 \times 16$ matrix diagonalization, certifying degenerate-code superadditivity on both depolarizing and strongly biased interior channels, and checking `--check-json` controls.
- `verification_output.txt`: Verbatim output of `python3 -B -W error verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration suite:
```bash
python3 -B verify.py
```

Check a candidate rate `{"p": [pI, pX, pY, pZ], "rate": Q}`:
```bash
python3 -B verify.py --check-json candidate.json
```
