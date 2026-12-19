# Minimal-Support Party Frontier for Absolutely Maximally Entangled States (`op_7a17786328198e24`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_7a17786328198e24`**: determining, for every local dimension $d \ge 2$, the exact largest party count $\mathcal{N}(d)$ admitting an absolutely maximally entangled state $\mathrm{AME}(N, d)$ of minimal computational-basis support $d^{\lfloor N/2 \rfloor}$.

## Problem Summary

A normalized pure state $|\psi\rangle = \sum_{\boldsymbol{x} \in [d]^N} c_{\boldsymbol{x}} |\boldsymbol{x}\rangle \in (\mathbb{C}^d)^{\otimes N}$ is **absolutely maximally entangled**, $\mathrm{AME}(N, d)$, if every reduced density operator on $m = \lfloor N/2 \rfloor$ or fewer parties is maximally mixed: $\operatorname{Tr}_{S^c} |\psi\rangle\langle\psi| = d^{-|S|} I_{d^{|S|}}$ for all $S \subseteq \{1, \dots, N\}$ with $|S| \le m$. Every $\mathrm{AME}(N, d)$ state has computational-basis support size $|\{\boldsymbol{x} : c_{\boldsymbol{x}} \ne 0\}| \ge d^m$, and is of **minimal support** when equality holds.

By Goyeneche et al. (2015) and Bernal (2019), a minimal-support $\mathrm{AME}(N, d)$ state exists if and only if there exists a general (not necessarily linear) classical $d$-ary maximum-distance-separable (MDS) code $\mathcal{C} \subseteq [d]^N$ of cardinality $|\mathcal{C}| = d^{\lfloor N/2 \rfloor}$ and minimum Hamming distance $\lceil N/2 \rceil + 1$ (equivalently, $\lceil N/2 \rceil$ mutually orthogonal Latin $\lfloor N/2 \rfloor$-hypercubes of order $d$), and the admissible $N$ form a downward-closed interval $2 \le N \le \mathcal{N}(d)$.

- **Open question:** Determine $\mathcal{N}(d)$ for every integer $d \ge 2$ (beginning with the smallest unresolved prime power $d = 9$ and composite dimension $d = 10$).
- **Exact known values and contrast with general AME existence:**
  - $\mathcal{N}(2) = 3$, $\mathcal{N}(3) = 4$, $\mathcal{N}(4) = 6$ (exceptional $d + 2$ hyperoval code over $\mathbb{F}_4$), $\mathcal{N}(5) = 6$, $\mathcal{N}(6) = 3$ (Euler–Tarry nonexistence of two orthogonal Latin squares of order $6$, contrasting sharply with the existence of general non-minimal-support $\mathrm{AME}(4, 6)$ and $\mathrm{AME}(7, 6)$!), $\mathcal{N}(7) = 8$, and $\mathcal{N}(8) = 9$ (closed unconditionally by Kokkala–Östergård 2016, `arXiv:1504.06982` Table 4).
  - For $d = 9$: $10 \le \mathcal{N}(9) \le 16$ (settling $\mathcal{N}(9) = 10$ requires the open nonlinear MDS conjecture $M(5, 9) = 10$).
  - For $d = 10$: $4 \le \mathcal{N}(10) \le 15$ (deciding $\mathcal{N}(10) \ge 5$ is equivalent to the classic open existence of three mutually orthogonal Latin squares of order $10$).

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.2259 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim stdout from `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check a candidate minimal-support $\mathrm{AME}(N, d)$ support set $\mathcal{C} \subseteq \{0, \dots, d-1\}^N$:
```bash
python3 -B verify.py --check-json candidate.json
```
