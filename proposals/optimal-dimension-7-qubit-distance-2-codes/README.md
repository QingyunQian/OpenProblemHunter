# Optimal Logical Dimension of Seven-Qubit Distance-Two Quantum Codes (`op_5ea7cb9abb281829`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_5ea7cb9abb281829`**: determining the exact maximum logical dimension $K_{\max}^{(2)}(7, 2)$ of an unrestricted seven-qubit quantum error-detecting code of minimum distance at least $2$.

## Problem Summary

Let $\mathcal{P}_7 := \{I, X, Y, Z\}^{\otimes 7}$ be the seven-qubit Pauli basis, where $\operatorname{wt}(E)$ counts nonidentity tensor factors. A $((7, K, 2))_2$ quantum code is a $K$-dimensional subspace of $(\mathbb{C}^2)^{\otimes 7}$ with orthogonal projector $P = P^\dagger = P^2$ ($\operatorname{Tr}(P) = K$) satisfying the Knill–Laflamme single-error detection conditions
$$P E P = c_E P \qquad \text{for every } E \in \mathcal{P}_7 \text{ with } \operatorname{wt}(E) = 1,$$
where each $c_E \in \mathbb{C}$ depends only on $E$. Arbitrary degenerate (impure), nonadditive, and non-CWS subspaces are permitted.

- **Open question:** Determine $K_{\max}^{(2)}(7, 2)$, the largest integer $K$ admitting a $((7, K, 2))_2$ quantum code.
- **Best known bounds:**
  - *Lower bound ($K \ge 24$):* Rains (1999, Theorem 4 & Lemma 5) lifts the pure nonadditive $((5, 6, 2))_2$ code (Rains–Hardin–Shor–Sloane 1997) to an explicit pure $((7, 24, 2))_2$ code, beating both the seven-qubit distance-two stabilizer ceiling ($K_{\mathrm{stab}} = 16$) and the Smolin–Smith–Wehner $((7, 22, 2))_2$ code. Rigby, Olivier, and Jarvis (2019) exhaustively searched all seven-vertex graph classes up to local complementation and isomorphism and proved no codeword-stabilized (CWS) code achieves $K \ge 25$.
  - *Upper bounds ($K \le 26$ classical LP; $K \le 25$ December 2026 machine-checked proof):* Rains (1999, Theorem 2) proved the shadow linear-programming ceiling $K \le 4^{m-1}(2 - 1/m) = 80/3 \implies K \le 26$, which remained unimproved by Anglès Munné and Huber's rational SDP certificates (2026, Table 1). In December 2026, Chucheng Xiang (`doi:10.5281/zenodo.25004278`) reported a machine-checked Lean 4 + exact rational $LDL^T$ three-copy SDP proof unconditionally ruling out $((7, 26, 2))_2$, narrowing the open set from $\{24, 25, 26\}$ to $\{24, 25\}$ and isolating the single open existence question of a general (necessarily non-CWS) $((7, 25, 2))_2$ code.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.9171 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim stdout from `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check a candidate $((7, K, 2))_2$ CWS code, complex $128 \times K$ isometry, or weight enumerator:
```bash
python3 -B verify.py --check-json candidate.json
```
