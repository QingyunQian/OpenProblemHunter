# Optimal Logical Dimension of Nine-Qubit Distance-Two Quantum Codes (`op_0af3e22238a42d74`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_0af3e22238a42d74`**: determining the exact maximum logical dimension $K_{\max}^{(2)}(9, 2)$ of an unrestricted nine-qubit quantum error-detecting code of minimum distance at least $2$.

## Problem Summary

Let $\mathcal{P}_9 := \{I, X, Y, Z\}^{\otimes 9}$ be the nine-qubit Pauli basis. A $((9, K, 2))_2$ quantum code is a $K$-dimensional subspace of $(\mathbb{C}^2)^{\otimes 9}$ with orthogonal projector $P = P^\dagger = P^2$ ($\operatorname{Tr}(P) = K$) satisfying
$$P E P = c_E P \qquad \text{for every } E \in \mathcal{P}_9 \text{ with } \operatorname{wt}(E) = 1,$$
for scalars $c_E \in \mathbb{C}$ depending only on $E$. Arbitrary degenerate (impure), nonadditive, non-CWS, and asymmetric codes are permitted.

- **Open question:** Determine the exact maximum logical dimension $K_{\max}^{(2)}(9, 2)$ of a nine-qubit distance-two quantum code.
- **Best known bounds:**
  - *Lower bound ($K \ge 100$):* Rigby, Olivier, and Jarvis (2019, `arXiv:1907.04537`, Section III-A and `anc/symCodes.txt`) found four non-LC-isomorphic nine-vertex graph classes yielding explicit $((9, 100, 2))_2$ codeword-stabilized (CWS) codes (improving upon the stabilizer ceiling $K_{\mathrm{stab}} = 64$, Smolin–Smith–Wehner's $K = 93$, and Rains's Lemma 5 pure $((9, 96, 2))_2$ code). Because their nine-qubit clique search used heuristic local search (PLS), larger CWS codes at $n = 9$ are not even excluded.
  - *Upper bounds ($K \le 111$ Rains 1999; $K \le 109$ general / $K_{\mathrm{pure}} \le 108$ December 2026):* Rains (1999, Theorem 2) gives the shadow-LP ceiling $K \le 4^3(2 - 1/4) = 112$ (retained in Anglès Munné–Huber 2026 Table 1), while Rains's Theorem 3 proves nonattainment at $n = 2^3 + 1 = 9$, giving $K \le 111$. In December 2026, Chucheng Xiang (`doi:10.5281/zenodo.25102014`) proved an exact universal odd-$n$ cubic inequality $P_m(K / 4^{m-1}) \ge 0$ yielding $K_{\max}^{(2)}(9, 2) \le 109$ unconditionally ($P_4(110/64) < 0$), and certified via a coupled three-copy Terwilliger SDP that $K_{\max,\mathrm{pure}}^{(2)}(9, 2) \le 108$, leaving $100 \le K_{\max}^{(2)}(9, 2) \le 109$ open.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.2580 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim stdout from `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check a candidate $((9, K, 2))_2$ CWS code or weight enumerator:
```bash
python3 -B verify.py --check-json candidate.json
```
