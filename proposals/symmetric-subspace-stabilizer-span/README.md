# Proposal: Minimum Stabilizer Span of the $n$-Qubit Symmetric Subspace

Calibration and verification package accompanying the Physics Commons problem proposal on the asymptotic exponential growth rate $\gamma_{\mathrm{sym}} = \lim_{n \to \infty} n^{-1} \log_2 r_n$ of the minimum number $r_n$ of $n$-qubit pure stabilizer states whose complex linear span contains the symmetric subspace $\operatorname{Sym}^n(\mathbb{C}^2)$.

## Contents

- `verify.py` — Standalone Python 3 (`numpy`) calibration script and witness checker. Enumerates all $n$-qubit stabilizer states for $n = 1, 2, 3$ ($6, 60, 1080$), certifies exact minimal spanning sets $r_n = n + 1$ for $n = 1, \dots, 5$, establishes the exact obstruction $r_6 \ge 8$ together with an explicit $9$-state stabilizer span ($8 \le r_6 \le 9$), calibrates the Lovitz–Steffan (`arXiv:2110.07781`) and Liu–Zhou (`arXiv:2612.02236v1`) asymptotic bounds, verifies negative controls, and supports `--check-span <json>` for checking candidate spanning families.
- `verification_output.txt` — Exact verbatim output of running `python3 verify.py`.
- `title.txt` — Proposed issue title.
- `issue_draft.md` — Full Physics Commons `[New problem]` issue text.

## Reproduction

```bash
python3 verify.py
```

To certify a custom candidate stabilizer spanning set stored in JSON (`{"n": int, "vectors": [[[re, im], ...], ...]}`):

```bash
python3 verify.py --check-span candidate.json
```

## Primary References

- B. Lovitz and V. Steffan, *New techniques for bounding stabilizer rank*, Quantum **6**, 692 (2022), [arXiv:2110.07781](https://arxiv.org/abs/2110.07781).
- Y. Liu and H. Zhou, *Exponential lower bounds on exact stabilizer rank of magic states*, preprint (December 2026), [arXiv:2612.02236v1](https://arxiv.org/abs/2612.02236v1).
- P. Sinha and B. Lovitz, *Improved bounds on stabilizer extent and Clifford rank*, preprint (October 2026), [arXiv:2610.06819](https://arxiv.org/abs/2610.06819).
- Catalog pointer: QIQCOP Zoo record `op_84f38f4f069ab69b` (https://qiqc-op.com/problem/op_84f38f4f069ab69b/).
