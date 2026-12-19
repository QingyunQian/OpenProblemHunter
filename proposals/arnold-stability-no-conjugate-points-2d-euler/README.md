# Arnold Stability and Absence of $L^2$ Conjugate Points for 2D Euler Flows on Compact Domains with Boundary

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration suite for **Question 2** of T. D. Drivas, G. Misiołek, B. Shi, and T. Yoneda (*Ann. Math. Qué.* **46**, 207–225, 2022) and **Problem 19(b)** of B. Khesin, G. Misiołek, and A. Shnirelman (*Geometric Hydrodynamics in Open Problems*, *Arch. Ration. Mech. Anal.* **247**, 15, 2023; `arXiv:2205.01143v2`, §7).

## Problem Summary

Let $(M, g)$ be a compact smooth two-dimensional Riemannian manifold with smooth nonempty boundary $\partial M \neq \emptyset$, and let $u \in T_e\mathscr{D}^s_\mu(M)$ ($s > 2$) be a smooth stationary solution of the 2D incompressible Euler equations satisfying Arnold's first or second Lyapunov stability criterion. Must the $L^2$ geodesic $\gamma(t) = \exp_e(t u)$ in $\mathscr{D}^s_\mu(M)$ be completely free of conjugate points for all $t > 0$?

## Files

- `verify.py`: Pure Python 3 standard-library calibration suite verifying the exact Lie-bracket vs. streamfunction identity for Misiołek curvature $MC_{u, Y}$, certifying strictly positive $MC_{u, Y} = 53\pi^2/8 > 0$ for an unstable cellular flow on $\mathbb{T}^2$, verifying $MC_{u, Y} < 0$ and Arnold Hessian positivity for Arnold-stable shear and short-torus flows (Tauchi–Yoneda Theorems 1.4–1.5), and calibrating the boundaryless $S^2$ solid-body rotation conjugate point at $t = 2\pi/\Omega$.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -W error -B verify.py
```
