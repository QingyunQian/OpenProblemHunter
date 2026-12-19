# Regularized Zero-Error PPT Distillable Entanglement (`op_75b91a20dd384110`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_75b91a20dd384110`**: finding an exact, efficiently computable characterization of the regularized zero-error (exact) distillable entanglement of an arbitrary bipartite quantum state under completely PPT-preserving operations, or proving that no such characterization exists.

## Problem Summary

Let $\rho_{AB}$ be a bipartite density operator on $\mathbb{C}^{d_A} \otimes \mathbb{C}^{d_B}$ with orthogonal support projector $P := \Pi_{\operatorname{supp}(\rho)}$ and partial transpose $\Gamma$ on subsystem $B$. By Wang–Duan (`Phys. Rev. A` **94**, 050301, 2016) and Regula–Fang–Wang–Gu (`New J. Phys.` **21**, 103017, 2019, Lemma 21 Eq. (96)), exact (unit-fidelity, zero-error) one-shot distillation of a maximally entangled state of integer Schmidt rank $M$ under completely PPT-preserving operations is characterized by the semidefinite program
$$W_0(P) := \min\bigl\{\|E^\Gamma\|_\infty : P \preceq E \preceq I\bigr\}, \qquad E^{(1)}_{0,\mathrm{PPT}}(\rho) := \log_2 \left\lfloor W_0(P)^{-1} \right\rfloor,$$
whose asymptotic regularization depends on $\rho$ solely through its support projector $P$:
$$E^\infty_{0,\mathrm{PPT}}(\rho) := \lim_{n\to\infty}\frac{1}{n} E^{(1)}_{0,\mathrm{PPT}}(\rho^{\otimes n}) = \lim_{n\to\infty} -\frac{1}{n}\log_2 W_0(P^{\otimes n}).$$

- **Open question:** Find an exact, efficiently computable characterization (such as a single-letter formula or polynomial-size convex/semidefinite program in $P$ alone, evaluable to additive error $2^{-k}$ in time $\mathrm{poly}(d_A d_B, L, k)$ on rational projectors $P$ of bit-length $L$) that equals $E^\infty_{0,\mathrm{PPT}}(\rho)$ for every bipartite state $\rho$, or prove that no such efficiently computable characterization exists.
- **Best known results:**
  - *Disproof of the min-Rains conjecture (Zhu–Wang, `arXiv:2608.12135v1`, Aug 2026):* Dropping $E \preceq I$ yields the multiplicative program $M(P) := \min\{\|R^\Gamma\|_\infty : R \succeq P\}$ and the additive min-Rains relative entropy $R_{\min}(\rho) := -\log_2 M(P) \ge E^\infty_{0,\mathrm{PPT}}(\rho)$, long conjectured to be exact (`WD17`, `BDWW19`). Zhu and Wang disproved this conjecture by exploiting the tensor-stable rigidity $EP = PE = P$ (`Lemma 2.1`) to derive a range-supported witness bound $E^\infty_{0,\mathrm{PPT}}(\rho) \le \log_2\|T^\Gamma\|_1$ (`Theorem 2.2`) for any (generally non-Hermitian) operator $T$ with $PT = T$ and $\operatorname{Tr} T = 1$. On an explicit rank-$3$ qutrit–qutrit support $P$, exact rational certificates prove $E^\infty_{0,\mathrm{PPT}}(\rho) \le \log_2\|T^\Gamma\|_1 < \log_2\frac{391}{250} < -\log_2\frac{6393}{10000} \le R_{\min}(\rho)$ (`Theorem 3.1`), ruling out $R_{\min}$ and reopening the search for the exact formula.
  - *Exact tight classes:* $E^\infty_{0,\mathrm{PPT}}(\rho) = R_{\min}(\rho)$ holds for all pure states ($-\log_2 \lambda_{\max} = H_{\min}(A)_\psi$), all full-rank states ($0$ bits), and all $d \times d$ antisymmetric subspaces ($\log_2(1 + 2/d)$ bits).

## Files

- `verify.py`: Deterministic exact-rational (`fractions.Fraction`) + NumPy/SciPy verification suite (`0.0106 s` runtime).
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -W error -B verify.py
```
