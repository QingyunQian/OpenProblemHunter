# Linear-Size Logarithmic-Depth Encoders for Good Quantum LDPC Codes (`op_62c9d73ced040f87`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_62c9d73ced040f87`**: determining whether there exists an asymptotically good family of qubit CSS low-density parity-check (LDPC) codes admitting measurement-free unitary Clifford encoding circuits with simultaneously linear gate count $O(n)$ and logarithmic depth $O(\log n)$.

## Problem Summary

Consider a family of qubit CSS codes $[[n, k_n, d_n]]$ ($n \to \infty$) with parity-check matrices $H_X \in \mathbb{F}_2^{m_X \times n}$, $H_Z \in \mathbb{F}_2^{m_Z \times n}$ ($H_X H_Z^\top = 0 \pmod 2$) that is both **asymptotically good** ($k_n = \Omega(n)$ and $d_n = \Omega(n)$) and **LDPC** (maximum check weight and maximum qubit degree of $H_X, H_Z$ bounded by a constant $w = O(1)$ independent of $n$).

- **Open question:** Does there exist such an asymptotically good qubit CSS LDPC family admitting measurement-free, noiseless unitary Clifford encoding circuits $V_n$ on its $n$ physical qubits (with unrestricted all-to-all two-qubit connectivity) satisfying
  $$V_n\!\left(|\psi\rangle \otimes |0\rangle^{\otimes (n - k_n)}\right) = \operatorname{Enc}_n |\psi\rangle \qquad \forall\,|\psi\rangle \in (\mathbb{C}^2)^{\otimes k_n}$$
  (where $\operatorname{Enc}_n$ is an isometry onto the code space) using simultaneously **$O(n)$ one- and two-qubit gates** and **$O(\log n)$ circuit depth**?
- **Best known results:**
  - *Depth-optimal, near-linear-size good qLDPC encoders (Zhu–Lin–Zheng–Wang, `arXiv:2612.26879v1`, Dec 16, 2026, `Theorem 4.1` & `Section 7`):* Explicitly construct binary CSS quantum Tanner LDPC codes of any fixed rate $R \in (0, 1)$ and linear distance $d = \Omega(n)$ admitting ancilla-free exact Hadamard+CNOT encoders of **optimal depth $\Theta(\log n)$** and **gate count $n(\log n)^{1/2 + o(1)}$**, while explicitly leaving elimination of the $(\log n)^{1/2+o(1)}$ overhead to achieve $O(n)$ gates open.
  - *Linear-size, log-depth encoders without LDPC (Wills–Lin–Zhang–Hsieh, `arXiv:2603.04543v2`, `Theorems 1–2`, `Open Problem 3`; Zhang, `arXiv:2610.01277v1`):* Achieve $O(n)$ gates and $O(\log n)$ depth for asymptotically good qubit CSS codes (even approaching the CSS Gilbert–Varshamov bound), but without uniformly bounded check weights or qubit degrees.
  - *Fundamental barriers (`KL97`; `ZLZW26 Proposition 2.1`):* Light-cone spreading forces $d_n \le 2^D \implies D \ge \lceil \log_2 d_n \rceil = \Omega(\log n)$ (and $\Omega(n)$ gates), while any binary right inverse $T$ of a full-row-rank check matrix $H_Z$ of maximum row weight $w_H$ must have $\mathrm{nnz}(T) \ge k_n(d_X - 1)/w_H = \Omega(n^2)$ nonzeros.

## Files

- `verify.py`: Pure Python 3 standard library symplectic Clifford encoder and matrix-density calibration suite (`0.1315 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -W error -B verify.py
```

Verify a candidate CSS code and layered Hadamard+CNOT encoder JSON file:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
