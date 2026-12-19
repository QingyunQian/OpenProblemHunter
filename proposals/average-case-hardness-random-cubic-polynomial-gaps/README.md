# Average-Case #P-Hardness of Squared Normalized Gaps of Random Cubic Polynomials (`op_406a00f7c5a9398c`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_406a00f7c5a9398c`** (Bremner–Montanaro–Shepherd `BMS16` Conjecture 3 and its nontrivial $(a, b)$ parameterization): determining whether approximating $\operatorname{ngap}(f)^2$ to constant relative multiplicative error $a + o(1)$ ($0 < a < 1$) on a constant fraction $b \in (0, 1]$ of uniformly random degree-$\le 3$ Boolean polynomials over $\mathbb{F}_2$ is $\#\mathrm{P}$-hard.

## Problem Summary

Draw $f \sim \mathcal{P}_3(n)$ uniformly from multilinear degree-$\le 3$ Boolean polynomials over $\mathbb{F}_2$ with zero constant term:
$$f(x) = \sum_{1 \le i < j < k \le n} \alpha_{ijk} x_i x_j x_k + \sum_{1 \le i < j \le n} \beta_{ij} x_i x_j + \sum_{1 \le i \le n} \gamma_i x_i \pmod{2}, \qquad x \in \{0, 1\}^n,$$
with all $\binom{n}{3} + \binom{n}{2} + n$ coefficients i.i.d. uniform bits. Define
$$\operatorname{gap}(f) := \sum_{x \in \{0, 1\}^n} (-1)^{f(x)}, \qquad \operatorname{ngap}(f) := 2^{-n}\operatorname{gap}(f) = \langle 0^n | \mathcal{C}_f | 0^n \rangle,$$
where $\mathcal{C}_f = H^{\otimes n} D_f H^{\otimes n}$ is the $n$-qubit IQP circuit with $D_f|x\rangle = (-1)^{f(x)}|x\rangle$ built from $Z$, $\mathrm{CZ}$, and $\mathrm{CCZ}$ gates.

- **Open question:** For constant parameters $0 < a < 1$ and $0 < b \le 1$ independent of $n$—and specifically for the canonical `BMS16` Conjecture 3 choice $(a, b) = (1/4, 1/24)$—is it $\#\mathrm{P}$-hard to produce an estimate $\widetilde{Q}_f$ satisfying $|\widetilde{Q}_f - \operatorname{ngap}(f)^2| \le (a + o(1))\operatorname{ngap}(f)^2$ on at least a $b$ fraction of polynomials $f \sim \mathcal{P}_3(n)$? *(Note: $a < 1$ is essential because for $a \ge 1$ the constant zero estimator $\widetilde{Q}_f \equiv 0$ trivially succeeds on every instance.)*
- **Why it matters:** By `BMS16` Theorems 1 and 6, an affirmative proof at $(a, b) = (1/4, 1/24)$ implies unconditionally (assuming $\mathrm{PH}$ does not collapse to $\Sigma_3^p$) that no classical polynomial-time algorithm can sample from the output distributions of general $n$-qubit IQP circuits to within $\ell_1$ distance $1/192$.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`< 1 s` runtime) plus `--check-json` checker.
- `verification_output.txt`: Verbatim stdout from `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -B verify.py
```

Check a candidate $(a, b)$ regime or batch of small-instance estimates:
```bash
python3 -B verify.py --check-json candidate.json
```
