# Do EFI Pairs Imply One-Way Puzzles in Quantum Microcrypt?

This proposal formalizes one of the central open structural problems in quantum Microcrypt — the foundations of quantum cryptography weaker than classical one-way functions: whether **EFI pairs** (efficiently preparable, statistically far, computationally indistinguishable quantum state pairs) imply **One-Way Puzzles (OWPuzzs)**, or whether there exists an unrestricted oracle relative to which EFI pairs exist against all polynomial-time coherent quantum-query distinguishers while One-Way Puzzles do not exist. While OWPuzzs are known to imply EFI pairs (Khurana–Tomer, *STOC* 2024; Chung–Goldin–Gray, *CRYPTO* 2024), OWSGs were separated from QEFID/OWPuzz via a quantum oracle (Behera–Malavolta–Morimae–Mour–Yamakawa, *EUROCRYPT* 2025), and Mantri (`arXiv:2609.11901`, September 2026) achieved a classical-oracle separation against adversaries restricted to classical queries plus a single final superposition query, the full coherent multi-query oracle separation and the converse implication remain open.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact finite-dimensional calibration of Mantri's Haar-random half-dimensional subspace EFI pair $(\rho_0(H), \rho_1(H))$ for $n = 8, 16, 32$ (exact trace distance $1$, purity $2/n$, exact orthogonal-complement involution symmetry $H \leftrightarrow H^\perp$ giving zero challenge-only multi-copy bias, exact reference+challenge SWAP-test bias $1/n$) and a finite OWPuzz-to-EFI forward-direction statistical-separation benchmark (`< 0.02 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
