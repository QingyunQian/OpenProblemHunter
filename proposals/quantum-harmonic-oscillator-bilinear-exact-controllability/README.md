# Local and Global Exact Controllability of the One-Dimensional Bilinear Quantum Harmonic Oscillator

This proposal formalizes the longstanding infinite-dimensional quantum control open problem of whether the one-dimensional **bilinear quantum harmonic oscillator**
$$i\partial_t \psi(t, x) = (-\partial_{xx} + x^2)\psi(t, x) + u(t)\,\mu(x)\,\psi(t, x), \qquad x \in \mathbb{R},$$
driven by a scalar real control $u \in L^2(0, T; \mathbb{R})$ and a non-quadratic bounded spatial coupling potential $\mu(x)$ (such as a step potential $\mu = \mathbf{1}_{[a, +\infty)}$ or smooth localized potential), is **locally or globally exactly controllable** on the $L^2(\mathbb{R})$ unit sphere in a dense Hermite–Sobolev space (such as the weighted Hermite space $H_{h, a}$ of Boussaïd and Duca, `arXiv:2504.16641`, 2025, where global exact controllability of the *linearized* system holds for $T > \pi$, yet nonlinear exact controllability remains open because the harmonic eigenvalues $\lambda_k = 2k + 1$ are uniformly spaced rather than quadratically growing as in the 1D infinite square well).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact analytical and numerical calibration verifying: (1) the Mirrahimi–Rouchon (2004) dipolar non-controllability obstruction ($\mu(x) = x$, CCR error `5.19e-14`, coherent-state fidelity `0.999999999990`, $|\langle 1|\psi(T)\rangle|^2 = 0.340280 \le e^{-1} = 0.367879$); (2) the exact step-potential Hermite coupling identity $\langle \phi_k, \mathbf{1}_{[a, \infty)} \phi_0 \rangle = \phi_0(a)\phi_{k-1}(a)/\sqrt{2k}$ verified to `9.71e-17` over $k = 1..12$ at $a = 0.37$, plus the $a = 0$ parity-decoupling negative control (`5.98e-17`); (3) the exact Nyquist minimal-time threshold $T_* = \pi$ of the linearized harmonic-oscillator moment problem (`lmin = pi`, `cond = 1.000000` at $T = \pi$ vs. `lmin = 5.95e-07`, `cond = 5.28e+06` at $T = 0.75\pi$) contrasted with the 1D infinite square well (`lmin = 0.1944`, `cond = 1.720` even at $T = 0.25$); and (4) full $\mathfrak{u}(6)$ Lie-algebra generation (`dim = 36`) by $\{iH, i\mathbf{1}_{[a, \infty)}\}$ on 6 Hermite modes (`< 1.4 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
