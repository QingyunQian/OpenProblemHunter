# Asymptotic Relative-Distance Attainability of Rains's Bound for Qubit Quantum Codes (`op_edcb345719181830`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_edcb345719181830`**: determining whether any sequence of general binary qubit quantum codes $Q_j \subseteq (\mathbb{C}^2)^{\otimes n_j}$ with $n_j \to \infty$ and $\dim Q_j \ge 2$ can attain Rains's universal shadow-enumerator asymptotic upper bound $\limsup_{j \to \infty} d_j / n_j = (3 - \sqrt{3})/4 \approx 0.3169873$.

## Problem Summary

For a qubit quantum code $Q \subseteq (\mathbb{C}^2)^{\otimes n}$ with orthogonal projector $P = P^\dagger = P^2$ ($\dim Q = \operatorname{Tr}(P) \ge 2$), the exact minimum distance $d$ is the least weight of a Pauli operator $E \in \{I, X, Y, Z\}^{\otimes n}$ such that $P E P$ is not a scalar multiple of $P$. Arbitrary nonadditive, degenerate (impure), and vanishing-rate ($\log_2(\dim Q_j) / n_j \to 0$) code sequences are allowed.

- **Open question:** Does there exist a sequence of qubit quantum codes $Q_j \subseteq (\mathbb{C}^2)^{\otimes n_j}$ with $n_j \to \infty$, $\dim Q_j \ge 2$, and minimum distances $d_j$ satisfying
  $$\limsup_{j \to \infty} \frac{d_j}{n_j} = \frac{3 - \sqrt{3}}{4} \approx 0.3169872981\text{?}$$
- **Best known bounds:**
  - *Universal upper bound (Rains 2003, Theorem 5.6 / `math/0104145`):* Using shadow-enumerator polynomial invariants, Rains proved $\limsup_{j \to \infty} d_j / n_j \le (3 - \sqrt{3})/4$ unconditionally for all binary quantum codes (improving upon the $1/2$ Singleton bound, the $3/8$ non-shadow MacWilliams bound, and the $1/3$ earlier shadow bound). Unlike the Ashikhmin–Litsyn (1999) Aaltonen-type bound—which applies only at rates bounded away from zero—Rains's bound requires no positive-rate, purity, or stabilizer restriction.
  - *Best known lower bound (Quantum Gilbert–Varshamov):* Stabilizer codes achieve positive rate for every $0 < \delta < \delta_{\mathrm{GV}} \approx 0.1892896249$, the unique root of $H_2(\delta) + \delta \log_2 3 = 1$ (realized in $O(\log n)$-depth random Clifford circuits by Anand–Gorokhovsky–Hritz–Sun 2026, `arXiv:2608.18536`; Yuan–Zhu 2026, `arXiv:2611.16447`, gives a $\Theta(n)$-multiplicative code-size improvement leaving $\delta_{\mathrm{GV}}$ unchanged). The gap $[0.189290, 0.316987]$ of width $0.127698$ remains open.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.1168 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim stdout from `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check a candidate code-parameter sequence `[(n_j, K_j, d_j)]`:
```bash
python3 -B verify.py --check-json candidate.json
```
