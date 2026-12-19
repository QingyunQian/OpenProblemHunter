# Highest Clifford-Hierarchy Level of Controlled Gates with Higher-Level Targets (`op_e432fc5ff73e63be`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_e432fc5ff73e63be`** (Open Problem 1 of Xu and Wang, `arXiv:2602.22201`): determining the maximum Clifford-hierarchy level $L(n, k, m)$ reachable by a controlled gate $CU = |0\rangle\langle 0| \otimes I + |1\rangle\langle 1| \otimes U$ whose $n$-qubit target $U$ lies in level $k \ge 3$ and has finite Pauli periodicity $m(U) = m$, and whether $L(n, k, m)$ is bounded independently of $n$.

## Problem Summary

Let $\mathcal{P}_n = \{\omega P_1 \otimes \cdots \otimes P_n : \omega \in \{\pm 1, \pm i\},\, P_j \in \{I, X, Y, Z\}\}$ be the $n$-qubit Pauli group under the strict four-phase convention, and define the qubit Clifford hierarchy recursively by $\mathcal{C}_1(n) := \mathcal{P}_n$ and $\mathcal{C}_{k+1}(n) := \{U \in U(2^n) : U P U^\dagger \in \mathcal{C}_k(n)\ \forall P \in \mathcal{P}_n\}$ for $k \ge 1$, with $\mathcal{C}_\infty(n) := \bigcup_{k \ge 1} \mathcal{C}_k(n)$ and exact level $\ell_n(V) := \min\{k \ge 1 : V \in \mathcal{C}_k(n)\}$. Define the Pauli periodicity $m(U) := \min\{t \in \mathbb{Z}_{\ge 0} : U^{2^t} \in \mathcal{P}_n\}$ (or $\infty$ if no such $t$ exists) and, for integers $n \ge 1$, $k \ge 2$, and $m \ge 0$,
$$L(n, k, m) := \max\bigl\{\ell_{n+1}(CU) : U \in \mathcal{C}_k(n),\; m(U) = m,\; CU \in \mathcal{C}_\infty(n+1)\bigr\}.$$

- **Open questions:** Determine $L(n, k, m)$ for all $n \ge 1$, $k \ge 3$, and $m \ge 1$ (the $m = 0$ and $k = 2$ regimes are settled: $L(n, k, 0) = 2$ and $L(n, 2, m) = m + 2$). In particular, for fixed $k \ge 3$ and $m \ge 1$, is $L(n, k, m)$ bounded by a function of $(k, m)$ alone, independent of the number $n$ of target qubits?
- **Best known results & structural obstructions:**
  - *Clifford targets settled (`XW26`, Theorem 3; `SDK26`, Lemma 1):* Every Clifford target $U \in \mathcal{C}_2(n) \setminus \{\pm I\}$ with $m(U) < \infty$ satisfies $\ell_{n+1}(CU) = m(U) + 2$, yielding $L(n, 2, m) = m + 2$. For phase-normalized Cliffords, `XW26` Theorem 4 bounds $m(U) \le \lceil\log_2(2n)\rceil$ (requiring $n \ge 2^{k-4} + 1$ for level $k \ge 4$), whereas unnormalized global phases such as $U = e^{i\pi/16} I_2$ ($n = 1, m = 3, \ell_2(CU) = 5$) illustrate why the strict $\{\pm 1, \pm i\}$ phase convention is essential.
  - *Universal lower bound & diagonal benchmarks (`AW24`, Cor. 2.4.1; `XW26`, Lem. 2; `CGK17`, Thm. 3):* Whenever $U \notin \{\pm I\}$ and $CU \in \mathcal{C}_\infty(n+1)$, both $U$ and $U^\dagger$ lie in $\mathcal{C}_\infty(n)$ and $\ell_{n+1}(CU) \ge \max\{m(U)+2, \ell_n(U)+1, \ell_n(U^\dagger)+1\}$. Phase-shifted multi-controlled-$Z$ gates $e^{i\pi/2^{m+1}} C^{k-1}Z$ certify $L(n, k, m) \ge \max(m + 2, k + 1)$ for all $n \ge k$ and $m \ge 1$.
  - *Third-level permutation dichotomy (`HRT26`, Prop. 5.2 & Thm. 5.4):* He, Robitaille, and Tan's staircase Toffoli permutations $U_r \in \mathcal{C}_3(2^r - 1)$ satisfy $U_r^{-1} \notin \mathcal{C}_r(2^r - 1)$, forcing either $CU_r \notin \mathcal{C}_\infty(2^r)$ or $\ell_{2^r}(CU_r) \ge r + 2$, with $m(U_3) = m(U_4) = 2$ and $m(U_6) \ge 3$.
  - *Necessity of $CU \in \mathcal{C}_\infty(n+1)$ (`dSL26`, Thms. 8.1 & 8.2):* De Silva and Lautsch's 5-qubit gate $U_{\mathrm{dSL}} = \operatorname{ctrl}_c(B)\operatorname{ctrl}_d(A) \in \mathcal{C}_5(5) \setminus \mathcal{C}_4(5)$ satisfies $U_{\mathrm{dSL}}^8 = I_{32}$ ($m(U_{\mathrm{dSL}}) = 3$), yet $U_{\mathrm{dSL}}^\dagger \notin \mathcal{C}_\infty(5)$ via an order-3 symplectic obstruction, forcing $CU_{\mathrm{dSL}} \notin \mathcal{C}_\infty(6)$.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`6.1680 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check a candidate unitary matrix `U` (JSON with `n`, `matrix`, and optional `max_level`):
```bash
python3 -B verify.py --check-json candidate.json
```
