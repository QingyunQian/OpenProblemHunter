# Addressable Transversal $T$ Gates on Good Quantum LDPC Codes (`op_f8345db004d2e958`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_f8345db004d2e958`**: determining whether an asymptotically good qubit Pauli-LDPC stabilizer code family can apply an individually addressable logical $T$ gate to every logical qubit inside a single code block using physical tensor products of powers of $T$.

## Problem Summary

Consider an infinite family of qubit stabilizer codes $[[n, k_n, d_n]]$ ($n \to \infty$) satisfying three simultaneous requirements:

1. **Asymptotic goodness:** $\liminf_{n\to\infty} k_n/n > 0$ and $\liminf_{n\to\infty} d_n/n > 0$, where $d_n$ is the minimum weight of a Pauli operator preserving the codespace while acting nontrivially on it.
2. **Uniform Pauli-LDPC sparsity:** Each stabilizer group admits a generating set of Pauli operators whose maximum check weight and maximum qubit participation degree are bounded by a constant $w$ independent of $n$.
3. **Individually addressable single-block transversal $T$:** Let $T = \operatorname{diag}(1, e^{i\pi/4})$. For each code, fix one encoding isometry $V_n : (\mathbb{C}^2)^{\otimes k_n} \to (\mathbb{C}^2)^{\otimes n}$. For every logical index $j \in \{1, \dots, k_n\}$, require integers $b_{j,1}, \dots, b_{j,n} \in \mathbb{Z}_8$ and a phase $\theta_j \in \mathbb{R}$ such that
   $$\left(\bigotimes_{i=1}^n T^{b_{j,i}}\right) V_n = e^{i\theta_j}\, V_n T_j,$$
   where $T_j$ acts as $T$ on logical qubit $j$ and trivially on all other logical qubits, with no subsequent Clifford correction.

Recent 2026 breakthroughs achieve every *pair* of these ingredients separately—asymptotically good codes with fully addressable transversal $T$ but dense checks (`arXiv:2609.35129v1`, `arXiv:2609.38996v1`, `arXiv:2611.04964v1`), sparse Pauli-LDPC transversal $T$ at vanishing rate or sparse non-Pauli protected subsystems at $\Omega(\sqrt{n})$ distance (`arXiv:2609.38996v1`), and good qLDPC codes with multi-block transversal controlled-$Z$ (`CCZ`) gates (`arXiv:2609.26691v3`)—while leaving single-block addressable transversal $T$ on good Pauli-LDPC stabilizer codes open.

## Files

- `verify.py`: Pure Python 3 standard-library calibration and candidate-checking suite (`0.2508 s` runtime) plus `--check-json` verifier.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration suite:
```bash
python3 -W error -B verify.py
```

Check a candidate binary CSS code and physical $T$-exponent addressing matrix (`HX`, `HZ`, `LX`, `B`):
```bash
python3 -W error -B verify.py --check-json candidate.json
```
