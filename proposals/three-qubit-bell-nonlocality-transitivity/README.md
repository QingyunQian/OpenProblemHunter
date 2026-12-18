# Three-Qubit Pairwise Bell Nonlocality Transitivity (`op_b42a403999364c59`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_b42a403999364c59`**: determining whether pairwise Bell nonlocality at the quantum-state level can be transitive across a three-qubit chain $A\text{--}B\text{--}C$ when each party holds strictly one qubit.

## Problem Summary

Three separated parties Alice ($A$), Bob ($B$), and Charlie ($C$) hold one qubit each ($\mathbb{C}^2 \otimes \mathbb{C}^2 \otimes \mathbb{C}^2$), with Bob in the middle of the chain $A\text{--}B\text{--}C$. Given two-qubit marginals $\rho_{AB}$ and $\rho_{BC}$, a three-qubit density operator $\sigma_{ABC}$ is a **completion** if $\operatorname{Tr}_C \sigma_{ABC} = \rho_{AB}$ and $\operatorname{Tr}_A \sigma_{ABC} = \rho_{BC}$; the marginals are **compatible** if at least one completion exists. Each bipartite state is tested on single copies using finite menus of local POVMs, and is **Bell-nonlocal** if some finite choice of local POVMs yields joint outcome probabilities lying outside the Bell-local polytope (convex hull of deterministic local response models).

- **Open question:** Do there exist compatible, single-copy Bell-nonlocal two-qubit marginals $\rho_{AB}$ and $\rho_{BC}$ such that **every** three-qubit completion $\sigma_{ABC}$ has a Bell-nonlocal end marginal $\sigma_{AC} := \operatorname{Tr}_B \sigma_{ABC}$?
- **Best known results & structural obstructions:**
  - *Multi-copy and qutrit constructions (`CTH+26`, npj Quantum Information **12**, 37, 2026):* Chen, Tabia, Hsieh, Yin, and Liang proved state-level Bell-nonlocality transitivity in higher local dimensions—explicitly via $k \ge 29$ copies of the three-qubit $W$-state marginal $\tau_3^{\otimes k}$ grouped into $2^k$-dimensional local systems (Theorem 3 & Appendix E.2, using the Khot–Vishnoi nonlocal game) and numerically in $\approx 11.4\%$ of Haar-random three-qutrit ($d=3$) pure states (Section V.2). By contrast, single-copy three-qubit states gave $0\%$ across $100{,}000$ Haar-random samples ($M \le 3$), leaving the three-qubit ($1+1+1$) case open.
  - *Steering transitivity already holds on 3 qubits (`CTH+26`, Appendix F, Corollary 5):* Single-copy $W$-state marginals $\tau_3 = \frac{2}{3}|\Psi^+\rangle\langle\Psi^+| + \frac{1}{3}|00\rangle\langle 00|$ uniquely fix the global completion $|W_3\rangle\langle W_3|$ and have fully entangled fraction $2/3 > 5/8$, establishing steering transitivity on three qubits.
  - *CHSH monogamy rules out 2-setting CHSH examples:* Even allowing Bob to apply completely independent measurements on $\rho_{AB}$ and $\rho_{BC}$, the Horodecki CHSH criterion $S_{\max}(\rho) = 2\sqrt{M(\rho)}$ and three-dimensional Bloch-plane intersection yield $S_{\max}(\rho_{AB})^2 + S_{\max}(\rho_{BC})^2 \le 8$, forbidding simultaneous CHSH violation across both links of any three-qubit state. Any affirmative three-qubit example must therefore exploit Bell inequalities beyond CHSH (such as $I_{3322}$, where the Collins–Gisin state $|\Psi(0.852)\rangle$ simultaneously violates $I_{3322}$ on $\rho_{AB}$ and $\rho_{BC}$, though its $\rho_{AC}$ marginal is $6$-symmetric-extendible).

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.2059 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation, literature-audit, and verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check a candidate three-qubit density matrix `sigma_ABC` or marginal pair `(rho_AB, rho_BC)`:
```bash
python3 -B verify.py --check-json candidate.json
```
