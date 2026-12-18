# Optimal Dimension of Nine-Qubit Distance-Three Quantum Codes (`op_0d6ac674da115857`)

This directory contains a Physics Commons `[New problem]` proposal and lightweight verification/candidate-checking suite for **QIQCOP `op_0d6ac674da115857`**: determining whether the maximum logical subspace dimension $K_{\max}^{(2)}(9, 3)$ of an unrestricted nine-qubit distance-three quantum error-correcting code is $12$ or $13$.

## Problem Summary

For $\mathcal{P}_9 := \{I, X, Y, Z\}^{\otimes 9}$, define
$$K_{\max}^{(2)}(9, 3) := \max\Big\{ \operatorname{Tr}(P) : P = P^\dagger = P^2 \text{ on } (\mathbb{C}^2)^{\otimes 9},\;\; P E P = c_E P \;\forall E \in \mathcal{P}_9 \text{ with } \operatorname{wt}(E) < 3 \Big\},$$
with no stabilizer, codeword-stabilized (CWS), or purity restrictions.

- **Lower bound ($K \ge 12$):** Yu, Chen, Lai, and Oh (2008) constructed an explicit nonadditive pure $((9, 12, 3))_2$ CWS code spanned by twelve $Z$-translates of the nine-vertex cycle graph state $|L_9\rangle$ (exceeding the optimal stabilizer code $[[9,3,3]]_2$ of dimension $8$).
- **Upper bound ($K \le 13$):** The quantum linear-programming bound gives $K \le 40/3$, hence $K \le 13$ for integer $K$, and the rational semidefinite-programming hierarchy of Anglès Munné and Huber (March 2026, Table 1) still leaves the interval $12 - 13$ open at $(n, \delta) = (9, 3)$.
- **Non-CWS obstruction:** Rigby, Olivier, and Jarvis (2019, §III-B) exhaustively searched all $675$ local-complementation-inequivalent nine-vertex graphs ($\mathcal{L}_9$), finding $8$ classes with $K=12$ and none with $K=13$. Thus any $((9, 13, 3))_2$ code would necessarily be non-CWS (and not local-unitary equivalent to any CWS code).

## Files

- `verify.py`: Self-contained Python 3 + NumPy verification suite and candidate checker (`< 0.5 s`).
- `verification_output.txt`: Verbatim output of `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft GitHub issue title and 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the self-test and bound-certification suite:
```bash
python3 verify.py
```

Check a candidate $((9, K, 3))_2$ basis matrix `V` (shape `512 x K`, $K \ge 13$) or projector `P` (shape `512 x 512`) against all $1 + 27 + 324 = 352$ weight-$\le 2$ Pauli operators:
```bash
python3 verify.py --check-npz candidate.npz
python3 verify.py --check-json candidate.json
```
