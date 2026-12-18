# Existence of an Eleven-Qubit Distance-Three Quantum Code of Dimension Thirty-Three (`op_0ace432292929e70`)

This directory contains a Physics Commons `[New problem]` proposal and lightweight verification/candidate-checking suite for **QIQCOP `op_0ace432292929e70`**: determining whether there exists an unrestricted eleven-qubit distance-three quantum error-correcting code of logical dimension $K = 33$, i.e., a $((11, 33, 3))_2$ code surpassing the optimal $[[11, 5, 3]]_2$ stabilizer baseline ($K = 32$).

## Problem Summary

For $\mathcal{P}_{11} := \{I, X, Y, Z\}^{\otimes 11}$, define the maximum logical dimension of an unrestricted eleven-qubit distance-three quantum error-correcting code by
$$K_{\max}^{(2)}(11, 3) := \max\Big\{ \operatorname{Tr}(P) : P = P^\dagger = P^2 \text{ on } (\mathbb{C}^2)^{\otimes 11},\;\; P E P = c_E P \;\forall E \in \mathcal{P}_{11} \text{ with } \operatorname{wt}(E) < 3 \Big\},$$
with no stabilizer (additivity), codeword-stabilized (CWS), or purity ($c_E = 0$ for $\operatorname{wt}(E) \in \{1, 2\}$) restrictions. Because any distance-three code of dimension $K > 33$ admits a $33$-dimensional subcode, asking whether $((11, 33, 3))_2$ exists is equivalent to asking whether $K_{\max}^{(2)}(11, 3) \ge 33$ or $K_{\max}^{(2)}(11, 3) = 32$.

- **Stabilizer lower bound ($K \ge 32$):** The optimal eleven-qubit distance-three stabilizer code is the pure Type II GF(4) code $[[11, 5, 3]]_2$ of dimension $K = 2^5 = 32$ (Calderbank–Rains–Shor–Sloane 1998, Table III). Rigby, Olivier, and Jarvis (2019, §III-B) scanned all $45{,}144$ local-complementation-inequivalent $11$-vertex graphs ($\mathcal{L}_{11}$) with a heuristic Phased Local Search clique finder, recovering $13{,}709$ $K = 32$ CWS codes and none of dimension $K \ge 33$.
- **Classical and LP upper bounds ($K \le 53$):** The quantum Singleton bound gives $K \le 128$, the pure quantum Hamming bound gives $K_{\mathrm{pure}} \le \lfloor 2048/34 \rfloor = 60$, and the Shor–Laflamme / Rains linear-programming bound gives $K \le 160/3$ ($K \le 53$ for integer $K$).
- **Rational SDP upper bounds ($K \le 42$ unrestricted, $K_{\mathrm{pure}} \le 41$ pure):** Using Terwilliger-algebra state-polynomial semidefinite programming (`arXiv:2408.10323`), Anglès Munné and Huber (`arXiv:2603.19901`, March 2026, Table 1 and Eq. (40)) produced exact $\mathbb{Q}(\sqrt{3})$ dual infeasibility certificates ruling out $((11, 43, 3))_2$ unrestricted and $((11, 42, 3))_2$ pure, narrowing the open interval to $32 \le K_{\max}^{(2)}(11, 3) \le 42$ ($K_{\max,\mathrm{pure}}^{(2)}(11, 3) \le 41$).

## Files

- `verify.py`: Self-contained Python 3 + NumPy verification suite and candidate checker (`< 2 s` in calibration mode). Verifies the explicit $[[11, 5, 3]]_2$ baseline across all $1 + 33 + 495 = 529$ weight-$\le 2$ Paulis, the sharp $d=3$ weight-3 negative control, exact `fractions.Fraction` LP bounds ($K \le 160/3$ and $K=53$ feasibility), and both embedded `AMH26` $\mathbb{Q}(\sqrt{3})$ `LDL^T` SDP dual certificates (`11_43_3` unrestricted and `11_42_3` pure).
- `verification_output.txt`: Verbatim output of `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft GitHub issue title and 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the self-test, stabilizer baseline, rational LP proof, and rational SDP certificate audit:
```bash
python3 verify.py
```

Check a candidate $((11, K, 3))_2$ orthonormal basis matrix `V` (shape `2048 x K`, $K \ge 33$) or orthogonal projector `P` (shape `2048 x 2048`) against all $529$ Pauli operators of weight at most $2$:
```bash
python3 verify.py --check-npz candidate.npz
python3 verify.py --check-json candidate.json
```
