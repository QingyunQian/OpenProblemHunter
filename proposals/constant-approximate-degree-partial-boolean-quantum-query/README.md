# Constant Bounded Approximate Degree vs. Unbounded Quantum Query Complexity for Partial Boolean Functions

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration suite for the surviving super-exponential / constant-degree frontier of **Problem 5** of S. Aaronson (*Open Problems Related to Quantum Query Complexity*, *ACM TQC* **2**(4), 2021; `arXiv:2109.06917v1`, §5), explicitly isolated in **Section 5** of A. Ambainis and A. Belovs (*computational complexity* **34**, 2025; `arXiv:2301.09218v2`).

## Problem Summary

Does there exist a constant integer $d \ge 3$ and a family of partial Boolean functions $f_n : D_n \to \{0, 1\}$ ($D_n \subseteq \{0, 1\}^n$) with bounded approximate degree $\widetilde{\deg}(f_n) \le d$ (or even exact bounded degree $\deg_{\mathrm{b}}(f_n) \le d$) whose bounded-error quantum query complexity is unbounded, $Q(f_n) = \omega(1)$ (or $Q(f_n) = n^{\Omega(1)}$)? More generally, can the Ambainis–Belovs exponential gap ($\widetilde{\deg}(f) = O(\log n)$ vs. $Q(f) = \widetilde{\Omega}(n^{1/3})$) on $\{0, 1\}^n$ be strengthened to a super-exponential separation?

## Files

- `verify.py`: Pure Python 3 standard-library calibration suite verifying Ambainis–Belovs's exact degree-9 cubic filter $T(z)$ and an exhaustive finite tripartite satisfiability instance over $\mathbb{Z}_5^6$, the exact degree-1 $\ell_1$-norm converse and degree-2 CHSH Grothendieck ratio $\|f\|_{\mathrm{cb}}/\|f\|_\infty = \sqrt{2}$, and Briët–Escudero Gutiérrez's explicit trilinear Varopoulos commuting-nilpotent matrix decomposition for multilinear cubic forms.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -W error -B verify.py
```
