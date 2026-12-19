# Optimal Logical Dimension of 11-Qubit Distance-4 Quantum Codes (`op_3ca7a14810280d8c`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_3ca7a14810280d8c`**: determining the maximum logical Hilbert-space dimension $K_{\max}^{(2)}(11, 4)$ of an unrestricted eleven-qubit quantum error-correcting code of distance at least four.

## Problem Summary

Let $\mathcal{P}_{11} := \{I, X, Y, Z\}^{\otimes 11}$ denote the eleven-qubit Pauli basis, where $\operatorname{wt}(E)$ is the number of tensor factors on which $E \in \mathcal{P}_{11}$ acts nontrivially. Define
$$K_{\max}^{(2)}(11, 4) := \max\Big\{\operatorname{Tr}(P) : P = P^\dagger = P^2 \text{ on } (\mathbb{C}^2)^{\otimes 11},\;\; P E P = \frac{\operatorname{Tr}(PE)}{\operatorname{Tr}(P)}\,P \;\text{ for all } E \in \mathcal{P}_{11} \text{ with } 1 \le \operatorname{wt}(E) \le 3\Big\},$$
allowing arbitrary complex subspaces, degenerate (impure) encodings, and nonadditive (nonstabilizer) codes.

- **Open question:** What is the exact integer value of $K_{\max}^{(2)}(11, 4) \in \{4, 5, 6, 7\}$? In particular, does any nonadditive $((11, K, 4))_2$ code with $K \in \{5, 6, 7\}$ exist, or is $K_{\max}^{(2)}(11, 4) = 4$?
- **Best known bounds:**
  - *Lower bound ($K \ge 4$):* Realized by explicit pure $[[11, 2, 4]]_2$ stabilizer codes (for instance on the $4$-regular circulant graph $C_{11}(1, 2)$ verified in `verify.py`), matching the optimal stabilizer dimension at $(n, \delta) = (11, 4)$.
  - *Upper bound ($K \le 7$):* The quantum weight-enumerator shadow LP yields the exact rational ceiling $K \le 38/5 = 7.6$ without purity or additivity assumptions, ruling out every integer $K \ge 8$ (and hence every $[[11, 3, 4]]_2$ stabilizer code). Anglès Munné and Huber (`arXiv:2603.19901v1`, Table 1 & Section 4.2, March 2026) retain the exact rational-certificate bound $4 \le K_{\max}^{(2)}(11, 4) \le 7$ via semidefinite programming, while closing the neighboring ten-qubit gap $K_{\max}^{(2)}(10, 4) = 4$ (eliminating $((10, 5, 4))_2$).
  - *Exhaustive CWS exclusion at $K \ge 5$:* Rigby, Olivier, and Jarvis (`Phys. Rev. A 100, 062303`, 2019, Section III.C) exhaustively searched all $45{,}144$ local-complementation-isomorphism classes $\mathcal{L}_{11}$ of eleven-vertex graphs for $d = 4$, finding $3{,}060$ classes achieving $K = 4$ and none achieving $K \ge 5$. Any code with $K \in \{5, 6, 7\}$ must therefore lie strictly outside the codeword-stabilized (CWS) family and its local-unitary orbit.

## Files

- `verify.py`: Pure Python 3 standard library calibration and exact-arithmetic verification suite (`0.5252 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check a candidate stabilizer code, explicit $2048 \times K$ isometry, or weight enumerator in JSON format:
```bash
python3 -B verify.py --check-json candidate.json
```
