# Forward Direction of the Property F Conjecture for Weakly Integral Braided Fusion Categories

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for the remaining open forward direction of the **Property F Conjecture** (`Naidu–Rowell 2011`): whether every weakly integral braided fusion category over $\mathbb{C}$ (i.e., $\operatorname{FPdim}(\mathcal{C}) \in \mathbb{Z}$) has finite braid-group images $\rho_n^X(B_n)$ for every object $X$ and all $n \ge 2$.

## Problem Summary

In November–December 2026, the converse implication (`Property F` $\implies$ weakly integral) was proved unconditionally for all braided fusion categories over $\mathbb{C}$ (`Li–Ruan arXiv:2611.06505v1`, `Asher et al. arXiv:2611.12836v1`, and removing the pivotal hypothesis in `Galindo–Rowell–Ruan arXiv:2611.27972v2`, Corollary 8.8). Meanwhile, the forward implication is proved for all weakly group-theoretical braided fusion categories (`Green–Nikshych 2021`), covering all integer Frobenius–Perron dimensions $\le 1799$ (`Etingof–Nikshych–Ostrik 2011`; `Dong 2026`), yet remains open in full generality (beginning at $\operatorname{FPdim}(\mathcal{C}) = 1800 = 2^3 \cdot 3^2 \cdot 5^2$).

## Files

- `verify.py`: Independent Python 3 + NumPy verification suite (`~1.0 s` runtime) certifying Ising ($B_3, B_4$) and $\mathbb{Z}_3$-metaplectic $\mathrm{SO}(3)_2$ ($B_3$) finite braid images, Fibonacci ($B_3$) infinite braid image via Kronecker's Galois-conjugate theorem, and the ENO/Dong dimension taxonomy.
- `verification_output.txt`: Verbatim stdout from running `verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -B verify.py
```
