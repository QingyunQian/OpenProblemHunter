# Sub-Linear Local Demuth–Hansmann–Katriel Lieb–Thirring Bound for Complex Potentials

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for Question 1 of J.-C. Cuenin and R. L. Frank (*Open problem: Violation of locality for Schrödinger operators with complex potentials*, `arXiv:2409.11285v1`, September 2024; contextualized with the October 2025 resolution of Question 2 in `arXiv:2510.02192v1` & `arXiv:2510.02288v1` and the December 2026 abstract Birman–Schwinger counterexample in `arXiv:2602.02359v4`).

## Problem Summary

Fix $d \ge 1$, $\gamma \in (0, 1)$ (with $\gamma \ge 1/2$ if $d = 1$), and $\sigma > d/2$. For a complex-valued potential $V \in L^{\gamma+d/2}(\mathbb{R}^d)$, let $\{E_j\} \subset \mathbb{C} \setminus [0, \infty)$ be the discrete eigenvalues (counted with algebraic multiplicity) of $H_V = -\Delta + V$ in $L^2(\mathbb{R}^d)$, and set $\delta(E) := \operatorname{dist}(E, [0, \infty))$.

- **Open question:** Does there exist a finite constant $C_{\gamma,\sigma,d} < \infty$ independent of $V$ such that
  $$\sum_j |E_j|^{-\sigma}\,\delta(E_j)^{\gamma+\sigma} \le C_{\gamma,\sigma,d} \int_{\mathbb{R}^d} |V(x)|^{\gamma + d/2}\,dx$$
  for all complex-valued $V \in L^{\gamma + d/2}(\mathbb{R}^d)$?

## Files

- `verify.py`: Pure Python 3 standard library verification and calibration suite (`0.40 s` runtime).
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -W error -B verify.py
```
