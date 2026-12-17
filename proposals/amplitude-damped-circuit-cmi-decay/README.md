# Proposal: Conditional-Correlation Decay in Amplitude-Damped Random Circuits

Calibration and exact small-system simulation package accompanying the Physics Commons problem proposal on depth-uniform exponential decay of the classical conditional mutual information (the average approximate Markov condition) in one-dimensional Haar-random quantum circuits subject to local amplitude-damping noise.

## Contents

- `verify.py` — Standalone Python 3 (`numpy`) calibration and CMI-profile checker. Verifies the CPTP structure, non-unitality, and Mele et al. (`arXiv:2403.13927`) Pauli contraction factor $c(\gamma) = 1 - (4\gamma - 2\gamma^2)/3$ for single-qubit amplitude damping; simulates exact density matrices for $n = 6$ one-dimensional brick-wall Haar-random circuits across $\gamma \in \{0.0, 0.25, 0.5, 1.0\}$ and depths $d \in \{4, 8, 12\}$; verifies Pinsker's local-Markov inequality (`arXiv:2510.06328`, Eq. (4)) and Mele et al.'s Theorem 2 Pauli discrepancy decay; runs negative controls (noiseless circuits, global parity state with CMI $= 1$ bit, and full-reset limit); and exposes `--check-cmi <json>` to evaluate exact CMI profiles on arbitrary $n$-qubit output distributions.
- `verification_output.txt` — Exact verbatim output of running `python3 verify.py`.
- `title.txt` — Proposed issue title.
- `issue_draft.md` — Full Physics Commons `[New problem]` issue text.

## Reproduction

```bash
python3 verify.py
```

To evaluate exact CMI and Pinsker Markov error for a custom $n$-qubit output distribution stored in JSON (`{"n": int, "probs": [float, ...]}`):

```bash
python3 verify.py --check-cmi distribution.json
```

## Primary References

- S.-u. Lee, S. Ghosh, C. Oh, K. Noh, B. Fefferman, and L. Jiang, *Classical simulation of noisy random circuits from exponential decay of correlation*, preprint (October 2025), [arXiv:2510.06328](https://arxiv.org/abs/2510.06328).
- A. A. Mele, A. Angrisani, S. Ghosh, S. Khatri, J. Eisert, D. Stilck França, and Y. Quek, *Noise-induced shallow circuits and the absence of barren plateaus*, Nature Physics **22**, 751–756 (2026), [arXiv:2403.13927](https://arxiv.org/abs/2403.13927).
- S. Shravan, M. Raza, and A. Shlosberg, *Efficient simulation of noisy IQP circuits with amplitude-damping noise*, preprint (April 2026), [arXiv:2604.05036](https://arxiv.org/abs/2604.05036).
- Catalog pointer: QIQCOP Zoo record `op_72937f30974953ba` (https://qiqc-op.com/problem/op_72937f30974953ba/).
