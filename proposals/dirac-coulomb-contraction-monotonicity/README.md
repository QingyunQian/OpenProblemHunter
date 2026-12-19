# Contraction Monotonicity of the Lowest Dirac–Coulomb Gap Eigenvalue

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for Conjecture 3 (Contraction Monotonicity) of M. J. Esteban, M. Lewin, and É. Séré (*Which nuclear shape generates the strongest attraction on a relativistic electron?*, LNM **2313**, 487–497, 2023; `arXiv:2203.13484v2`), explicitly confirmed still open in Remark 8.1 of H. Ammari and J. Qiu (`arXiv:2610.28193v2`, November 2026) after their resolution of the united-atom concentration endpoint (Conjectures 1–2).

## Problem Summary

Let $D_0 = -i\boldsymbol{\alpha}\cdot\nabla + \beta$ be the 3D free Dirac operator ($m = c = \hbar = 1$). For any non-negative finite Borel measure $\mu$ on $\mathbb{R}^3$ with $\mu(\mathbb{R}^3) \le 1$, let $H_\mu = D_0 - \mu * |x|^{-1}$ be its distinguished self-adjoint Dirac–Coulomb realization, with lowest spectral-gap eigenvalue $\lambda_1(H_\mu) \in [0, 1)$.

- **Open question:** For every non-negative Borel measure $\mu$ on $\mathbb{R}^3$ with $\mu(\mathbb{R}^3) \le 1$ and every Euclidean contraction $f : \mathbb{R}^3 \to \mathbb{R}^3$ ($|f(x) - f(y)| \le |x - y|$), must
  $$\lambda_1\!\left(D_0 - \mu * \frac{1}{|x|}\right) \ge \lambda_1\!\left(D_0 - (f_*\mu) * \frac{1}{|x|}\right)?$$

## Files

- `verify.py`: Pure Python 3 standard library verification and calibration suite (`0.65 s` runtime), featuring exact $1s_{1/2}$ radial Dirac ODE verification and a collapse-free Dolbeault–Esteban–Séré Schur-complement radial eigensolver.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -W error -B verify.py
```
