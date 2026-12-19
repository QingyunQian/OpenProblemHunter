# Exact Worst-Case CNOT Count for Arbitrary Three-Qubit Unitaries (`op_8cd24cb9148d9dab`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_8cd24cb9148d9dab`**: determining the exact minimum integer $k \in \{14, 15, 16, 17, 18, 19\}$ such that every three-qubit unitary $U \in U(8)$ can be implemented exactly (up to global phase) by an ancilla-free circuit of single-qubit unitaries and at most $k$ CNOT gates.

## Problem Summary

Consider ancilla-free quantum circuits acting strictly on three qubits $(\mathbb{C}^2)^{\otimes 3}$ built from arbitrary single-qubit unitaries in $U(2)$ (free) and controlled-NOT gates $\mathrm{CNOT}_{c,t}$ between any ordered pair of distinct qubits $(c, t) \in \{0,1,2\}^2$, $c \ne t$. No ancilla qubits, measurements, or classical feedback are permitted, while the entire circuit structure—including the choice and ordering of CNOT pairs—may depend on the target unitary $U \in U(8)$.

- **Open question:** What is the smallest integer $k$ such that every $U \in U(8)$ can be realized exactly, up to a global phase $e^{i\phi}$, by such a circuit using at most $k$ CNOT gates?
- **Best known bounds ($14 \le k \le 19$):**
  - *Parameter-counting lower bound $k \ge 14$ (Shende–Markov–Bullock 2004; Shende–Bullock–Markov 2006, `IEEE TCAD 25, 1000–1010`):* Up to global phase, $\dim \mathrm{PSU}(8) = 4^3 - 1 = 63$. Because $R_z$ on the control and $R_x$ on the target commute past every CNOT, any $k$-CNOT template carries at most $9 + 4k$ independent real parameters, forcing $k \ge \lceil (4^3 - 3\cdot 3 - 1)/4 \rceil = 14$. Any $13$-CNOT template has $\mathfrak{su}(8)$ Jacobian rank at most $61 < 63$, whereas $14$-CNOT templates already reach full local rank $63$.
  - *Block-ZXZ upper bound $k \le 19$ (Krol–Al-Ars 2024, `Phys. Rev. Applied 22, 034019`, `arXiv:2403.13692v2`):* Improves the 2006 Quantum Shannon Decomposition count from $20$ to $19$ CNOTs (`Section 1 Table 1` and `Section 5.3`: $3\cdot 2 + 3 + 2\cdot 3 + 4 = 19$).
  - *QMIEP unitary synthesis (Kang–Oh 2026, `arXiv:2611.37362v2`):* Reduces asymptotic $n$-qubit CNOT counts for all $n \ge 4$ using a $17$-CNOT $PD$-equivalent $3$-qubit base case (`Corollary 3.9`, vs. $18$ for $D$-equivalent synthesis), while exact implementation of an arbitrary $3$-qubit unitary remains at $19$ CNOTs across all three synthesis modes (`Table 1`).
  - *Real orthogonal subgroup $\mathrm{SO}(8)$ (Pawlowski 2025/2026, `arXiv:2512.18049v2` Theorem 5.4):* Uses $\mathrm{PSO}(8)$ triality to synthesize every real determinant-$1$ three-qubit gate ($\dim \mathrm{SO}(8) = 28$) with at most $14$ CNOTs.
  - *Distinct from `PC-001063` and `PC-090129`:* This problem asks for the exact **single-copy** worst-case CNOT count for $n = 3$ (distinct from `PC-001063`, which asks for the *amortized* CNOT cost per copy of $V^{\otimes m}$ as $m \to \infty$, and from `PC-090129`, which asks about solvability of the $3$-qubit QMIEP antipodal-spectrum conjecture).

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.5654 s` runtime) plus `--check-json` exact 3-qubit circuit verifier.
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -W error -B verify.py
```

Verify an explicit ancilla-free 3-qubit circuit implementing a target $8 \times 8$ unitary `target_U`:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
