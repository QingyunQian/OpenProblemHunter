# Proposal: PPT Distillable Entanglement of Full-Rank Two-Qubit Bell-Diagonal States

Lightweight calibration and verification package accompanying the OpenRSI Physics Commons problem proposal on determining the exact vanishing-error PPT distillable entanglement $D_{\mathrm{PPT}}(\rho_{\mathbf{p}})$ of full-rank entangled two-qubit Bell-diagonal states (and equivalently the PPT-assisted quantum capacity $Q_{\mathrm{PPT}}(\mathcal{N}_{\mathbf{p}})$ of full-Kraus-rank qubit Pauli channels).

## Contents

- `issue_draft.md` — Formatted Physics Commons `[New problem]` proposal draft.
- `title.txt` — Exact proposed issue title.
- `verify.py` — Standalone Python 3 verification and analysis script (`numpy`, `scipy`, `mpmath`). Verifies the primal/dual Rains bound $U_2 = 1 - h_2(F)$ and $1$-copy Rains LP, Barber–Pirandola's (`arXiv:2611.33317v2`) exact rank-$3$ operator balance identity $2F|G^\Gamma| + 2e|A^\Gamma| = I$, complex-pencil norm $H(z)$ and quadratic tangency at $z = -1$ (plus rank-$3$ cusp negative control), exact reproduction of Table I near-face bounds at $F = 3/4$, Lami's (`arXiv:2610.12454v2`) negativity lower bound and qutrit Werner contact identity, and Wang–Duan's (`arXiv:1601.07940v4`, Proposition 5) $E_\Gamma = E_W = \log_2(3/2) < \log_2(5/3) = E_N$ benchmark. Supports `--check-state p0 p1 p2 p3` for evaluating any Bell-diagonal probability vector.
- `verification_output.txt` — Exact verbatim stdout of `python3 verify.py`.

## Reproduction

```bash
python3 verify.py
# Optional Bell-diagonal state analysis:
python3 verify.py --check-state 0.75 0.0833333333 0.0833333333 0.0833333334
```

## Primary References

- M. Barber and S. Pirandola, *When does a noisy Bell pair attain the Rains bound?*, https://arxiv.org/abs/2611.33317.
- L. Lami, *On PPT entanglement distillation*, https://arxiv.org/abs/2610.12454.
- X. Wang and R. Duan, *Improved semidefinite programming upper bound on distillable entanglement*, Phys. Rev. A **94**, 050301 (2016), https://doi.org/10.1103/PhysRevA.94.050301, https://arxiv.org/abs/1601.07940.
- QIQCOP Zoo catalog pointer: `op_71b04d9dbaac8552`, https://qiqc-op.com/problem/op_71b04d9dbaac8552/.
