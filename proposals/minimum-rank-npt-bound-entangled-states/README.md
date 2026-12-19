# Minimum Rank of NPT Bound-Entangled Bipartite States (`op_8418fbac4739a7b6`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_8418fbac4739a7b6`**: determining the smallest joint operator rank $r_{\min}$ of a finite-dimensional bipartite quantum state with negative partial transpose (NPT) that is undistillable under two-way local operations and classical communication (LOCC) across arbitrarily many copies.

## Problem Summary

Let $\rho_{AB}$ be a density operator on a finite-dimensional bipartite Hilbert space $\mathbb{C}^{d_A} \otimes \mathbb{C}^{d_B}$ ($d_A, d_B \ge 2$, $\rho_{AB} \succeq 0$, $\operatorname{Tr}\rho_{AB} = 1$) whose partial transpose $\rho_{AB}^{T_B} := (\mathrm{id}_A \otimes T_B)(\rho_{AB})$ has at least one negative eigenvalue ($\rho_{AB}^{T_B} \not\succeq 0$, i.e., $\rho_{AB}$ is NPT). By the Horodecki–Horodecki–Horodecki finite-copy criterion (`HHH98`), $\rho_{AB}$ is undistillable under two-way LOCC if and only if for every integer $n \ge 1$ and every unit vector $|\psi_n\rangle \in (\mathbb{C}^{d_A})^{\otimes n} \otimes (\mathbb{C}^{d_B})^{\otimes n}$ of Schmidt rank at most $2$ across the cut $A^n : B^n$,
$$\langle\psi_n|(\rho_{AB}^{T_B})^{\otimes n}|\psi_n\rangle \ge 0.$$

- **Open question:** Determine the exact minimum operator rank
  $$r_{\min} := \min_{\rho_{AB}} \operatorname{rank}(\rho_{AB}) \in \{5, 6, 7, 8, 9\}$$
  over all NPT all-copy undistillable bipartite density operators in arbitrary finite local dimensions $d_A, d_B \ge 2$.
- **Best known bounds (`5 <= r_min <= 9`):**
  - *Lower bound $r_{\min} \ge 5$ (Chen–Đoković 2016, `CD16`, Phys. Rev. A **94**, 052318, Theorem 5 & Corollary 6):* Every bipartite NPT state of operator rank $\le 4$ is 1-copy distillable.
  - *Upper bound $r_{\min} \le 9$ (Faisal, `arXiv:2611.34921v2`, December 2026, unrefereed preprint, Theorem 2(c) & Sec. VII.1; Proposition 9):* Constructs an explicit full-rank two-qutrit NPT bound-entangled Werner state $\rho_3 = \frac{1579 I - 543 F}{12582}$ on $\mathbb{C}^3 \otimes \mathbb{C}^3$ (rank $9$, symmetric eigenvalue $518/6291$, antisymmetric eigenvalue $1061/6291$, swap parameter $p = 25/2097$, negative partial-transpose eigenvalue $-25/6291$) as well as a small-integer non-Werner rank-$9$ two-qutrit state $\rho_{\mathrm{int}} = \frac{31 I - 14 F + 14 P_2 + 28 P_3}{279}$. Every state constructed in `arXiv:2611.34921v2` has full rank $\ge 9$.
  - *Rank-5 frontier candidates:* Chen–Đoković (`CD16` Sec. III, Eq. (25), Lemma 8, Conjecture 9) constructed a rank-$5$ two-qutrit NPT family $\rho_\epsilon$ that is $n$-undistillable for every fixed $n \ge 1$ when $\epsilon \in (0, \delta_n]$ and conjectured all-copy undistillability for a fixed $\epsilon > 0$. Lei–Song–Chen–Liu (`arXiv:2608.03710v1`, Propositions 7–8) proved 1-copy undistillability and a $17$-dimensional 2-copy witness obstruction for a symmetric rank-$5$ two-qutrit family on $x \in \big[\frac{24\sqrt{2}-33}{7}, \frac{33-12\sqrt{6}}{25}\big)$, leaving 2-copy and all-copy undistillability open.

## Files

- `verify.py`: Pure Python 3 standard library exact rational + Hermitian Jacobi calibration suite (`3.2340 s` runtime) plus `--check-json` candidate validator.
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and benchmark suite:
```bash
python3 -B verify.py
```

Check a candidate bipartite density matrix $\rho_{AB}$ for rank, NPT status, `CD16` Corollary 6 inertia, and 1-copy Schmidt-rank-2 distillation witnesses:
```bash
python3 -B verify.py --check-json candidate.json
```
