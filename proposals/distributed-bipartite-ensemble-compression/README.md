# Proposal: Distributed Compression of Bipartite Pure-State Ensembles

Lightweight calibration and witness-checking package accompanying the Physics Commons problem proposal on characterizing the full achievable rate region $\mathcal{R}(\mathcal{E}) \subseteq \mathbb{R}_{\ge 0}^2$ for independent local quantum compression of an arbitrary finite bipartite pure-state ensemble $\mathcal{E} = \{p_i, |\phi_i\rangle^{AB}\}_{i\in\mathcal{I}}$ under average squared fidelity $F_n \to 1$ (`quant-ph/0403042v3`, Section II & Section VI; `quant-ph/0606225`, Section X).

## Contents

- `verify.py` — Standalone Python 3 (`numpy`) calibration and witness-checking script. Validates the Slepian–Wolf outer bounds, the universal Fully Quantum Slepian–Wolf (FQSW) inner bound (`quant-ph/0606225`, Theorem X.1), the irreducible product-state sum-rate converse (`quant-ph/0403042v3`, Theorem III.3), the exact two-qubit Bell-basis rate region and separable-average-state separation from the purification model (`quant-ph/0403042v3`, Theorem IV.1), the hidden-orthogonality protocol with exact 1-copy CPTP encoder/decoder fidelity $F_1 = 1$ (`quant-ph/0403042v3`, Section V.A), the hybrid non-maximally-entangled piggybacking separation (`quant-ph/0403042v3`, Section V.B), negative controls for invalid inputs, and CLI evaluation modes (`--check-json`, `--check-npz`).
- `verification_output.txt` — Exact verbatim stdout captured from running `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory documenting the literature audit and verification build.
- `SHA256SUMS` — SHA-256 digests covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.

## Reproduction

```bash
python3 -B verify.py
```

To evaluate an explicit bipartite pure-state ensemble, candidate rate pair $(R_A, R_B)$, or finite-block CPTP compression protocol $(\mathcal{E}_{A,n}, \mathcal{E}_{B,n}, \mathcal{D}_n)$:

```bash
python3 -B verify.py --check-json candidate.json
python3 -B verify.py --check-npz candidate.npz
```
