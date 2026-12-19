# Nontrivial Closed $L^2$ Geodesics in $\mathscr{D}^s_\mu(M)$ for Higher-Genus Surfaces and Multi-Connected Planar Domains

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration suite for **Problem 10** of B. Khesin, G. Misiołek, and A. Shnirelman (*Geometric Hydrodynamics in Open Problems*, *Arch. Ration. Mech. Anal.* **247**, 15, 2023; `arXiv:2205.01143v2`, §5.3).

## Problem Summary

Let $(M, g)$ be either a compact oriented Riemannian surface without boundary of genus $g(M) \ge 2$ or a smooth bounded planar domain $M \subset \mathbb{R}^2$ with at least two holes ($\chi(M) \le -1$). Equipped with Arnold's right-invariant $L^2$ kinetic energy metric, does the Sobolev group $\mathscr{D}^s_\mu(M)$ ($s > 2$) of area-preserving diffeomorphisms admit a non-constant closed geodesic $\gamma : \mathbb{R}/T\mathbb{Z} \to \mathscr{D}^s_\mu(M)$ ($T > 0$)—equivalently, a nontrivial 2D incompressible Euler flow whose Lagrangian flow map satisfies $\gamma(T) = \mathrm{id}_M$?

## Files

- `verify.py`: Pure Python 3 standard-library calibration suite verifying low-genus isometry closed geodesics vs. differential-rotation shear obstruction, Bochner–Hurwitz vanishing of Killing fields for $g \ge 2$, exact discrete Hodge–Kelvin loop-closure uniqueness on a 2-holed planar domain ($\chi = -1, b_1 = 2$), and finite-dimensional $SO(3)$ Euler–Arnold periodic trajectories.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -W error -B verify.py
```
