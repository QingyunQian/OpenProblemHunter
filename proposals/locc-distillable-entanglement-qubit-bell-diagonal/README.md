# LOCC Distillable Entanglement of Qubit Bell-Diagonal States (`op_b93eb7197c926d9e`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_b93eb7197c926d9e`**: determining the exact asymptotic distillable entanglement $D_{\mathrm{LOCC}}(\rho_{\mathbf{p}})$ under local operations and classical communication (LOCC) — together with an optimal achieving LOCC protocol — for entangled two-qubit Bell-diagonal states, equivalently the two-way assisted quantum capacity $Q_2(\Lambda_{\mathbf{p}})$ of qubit Pauli channels.

## Problem Summary

Let $\{|\Phi^\pm\rangle, |\Psi^\pm\rangle\}$ be the standard two-qubit Bell basis, and for a probability vector $\mathbf{p} = (p_I, p_X, p_Y, p_Z)$ ($\sum_i p_i = 1$, ordered so $F := p_I = \max_i p_i$), consider the two-qubit Bell-diagonal state
$$\rho_{\mathbf{p}} = p_I |\Phi^+\rangle\langle\Phi^+| + p_X |\Psi^+\rangle\langle\Psi^+| + p_Y |\Psi^-\rangle\langle\Psi^-| + p_Z |\Phi^-\rangle\langle\Phi^-|,$$
which is entangled if and only if $F > 1/2$ and coincides with the Choi state of the qubit Pauli channel $\Lambda_{\mathbf{p}}(\rho) = \sum_{\sigma \in \{I, X, Y, Z\}} p_\sigma \sigma \rho \sigma$.

- **Open question:** Determine the exact asymptotic vanishing-error LOCC distillable entanglement $D_{\mathrm{LOCC}}(\rho_{\mathbf{p}}) = Q_2(\Lambda_{\mathbf{p}})$ (and an achieving family of LOCC distillation protocols) for entangled qubit Bell-diagonal states with rank $\ge 3$, and in particular for all **full-rank** entangled Bell-diagonal states ($p_I > 1/2$ and $p_X, p_Y, p_Z > 0$), including the canonical isotropic/Werner line $\mathbf{p} = (F, \frac{1-F}{3}, \frac{1-F}{3}, \frac{1-F}{3})$ (depolarizing channel $Q_2$).
- **Key distinction from PPT distillation (`PC-090189`):** While completely PPT-preserving distillation $D_{\mathrm{PPT}}(\rho_{\mathbf{p}})$ is already exact on all rank-$\le 3$ faces ($1 - h_2(F)$, Barber–Pirandola `arXiv:2611.33317v2`, Theorem 1(a)), strictly below $1 - h_2(F)$ on full-rank states (`arXiv:2611.33317v2`, Theorem 1(b)), and enclosed on the benchmark isotropic state $F = 3/4$ within $[0.183805016, 0.188642396]$ (`PC-090189` accepted submission `#2321`), physical LOCC distillation remains vastly below $D_{\mathrm{PPT}}$ (e.g., $0.051266$ via 2-round Greedy recurrence + appended-ebit parity check at $F = 3/4$, and even rank-3 LOCC attainability and whether $D_{\mathrm{LOCC}} < D_{\mathrm{PPT}}$ strictly remain open).

## Files

- `verify.py`: Pure Python 3 standard library calibration suite (`0.0126 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration suite:
```bash
python3 -B verify.py
```

Check a candidate rate for a Bell-diagonal probability vector `{"p": [pI, pX, pY, pZ], "rate": R}`:
```bash
python3 -B verify.py --check-json candidate.json
```
