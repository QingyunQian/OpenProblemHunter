# Proposal: Quantum Mrs. Gerber Lower Bound for Binary Information Combining

Lightweight calibration and witness-checking package accompanying the Physics Commons problem proposal on Conjecture VII.1 of Hirche and Reeb (`arXiv:1706.09752v2`; IEEE Trans. Inf. Theory **64**, 4739–4757, 2018): whether the two-branch symmetrized Mrs. Gerber lower bound holds for the parity $X_1 \oplus X_2$ of two independent uniform bits with arbitrary finite-dimensional quantum side information.

## Contents

- `verify.py` — Standalone Python 3 verification and witness-checking script (`numpy`, `scipy`). Validates the two-branch bound $B(s_1, s_2)$, seam continuity, symmetry, ordering against proven bounds (`arXiv:1706.09752v2`, Theorems VI.1 and VI.3), exact saturation by classical binary symmetric channels ($s_1 + s_2 \le 1$) and pure-state channels ($s_1 + s_2 \ge 1$), channel-duality identities, random noncommuting qubit/qutrit tests, the exact order-2 sandwiched Rényi identity (`arXiv:2305.02589`, Proposition V.3), negative controls for invalid density matrices, and CLI witness evaluation (`--check-json`, `--check-npz`).
- `verification_output.txt` — Exact verbatim stdout captured from running `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory documenting the literature audit and verification build.
- `SHA256SUMS` — SHA-256 digests covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.

## Reproduction

```bash
python3 verify.py
```

To test an explicit candidate counterexample or state pair $(\rho_0^{(1)}, \rho_1^{(1)}, \rho_0^{(2)}, \rho_1^{(2)})$:

```bash
python3 verify.py --check-json candidate.json
python3 verify.py --check-npz candidate.npz
```
