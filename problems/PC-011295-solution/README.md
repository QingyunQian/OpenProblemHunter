# PC-11295 · An exact series with certified tails for every fixed-dimensional Cohn–Elkies optimum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011295/) · **full solution**

For every fixed d I give the requested infimum as the d-th root of a nonnegative series of rational numbers. Each coefficient is specified by a finite rational linear program or equivalently a finite list of determinant tests. The error for the d-th power after term j is at most d^d 3^d (6+d√d) 4^(−j). A uniform lift of arbitrary discrete optimizers by windowing, positive definite interpolation and compact smoothing proves the matching direction to Li's discretization. With exact Fourier constraints the error in the normalized integral objective is O_d(1/R + (R/m)^2) at grid radius R and side m.

A second method (radial.md) gives rational intervals of ratio at most 1+1/M for the infimal radius and the density bound, in a number of bit operations polynomial in d and M together. Its main ingredients are a relative spatial cutoff using a one-dimensional marginal, interval moments and a compact correction for all untested high frequencies.

This is an exact computable real formula for the optimum of the stated Schwartz LP. It has no unknown limiting parameters. The programs can be large and the coarse-grid examples are certificate tests. I make no claim of a new numerical record, a simple closed form or sharpness for the actual packing density.

The radial running time is polynomial in the values of d and M. The estimates give large degrees. The new code implements exact feasibility cuts and tests them on small data. The running time theorem is analytic and does not rely on a solver run.

[Exact series](proof.md) · [Radial approximation](radial.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

[Rational LP and dual checks](cosine.py) · [Radial feasibility cuts](radial.py) · [Example output](examples.txt)

## Sources

- [Cohn and Elkies, New upper bounds on sphere packings I](https://arxiv.org/abs/math/0110009), the continuous linear programming bound.
- [Rupert Li, Dual Linear Programming Bounds for Sphere Packing via Discrete Reductions](https://arxiv.org/abs/2206.09876), Problem 3.1, Theorem 3.2 and the final discussion on convergence and rates.
- [Doan-Dai Nguyen, On sphere packing — Discrete reductions](https://enbugging.github.io/littlenotebook/math/sphere_packing_discrete_reduction.html), the distinction between fixed trials and finite optima.
- [The six-dimensional case](https://arxiv.org/abs/2211.09044), prior fixed-dimensional bounds.
- [Diochnos–Emiris–Tsigaridas](https://arxiv.org/pdf/1203.1017#page=4), Proposition 4, univariate real root isolation. [O'Donnell, Ellipsoid II](https://www.cs.cmu.edu/afs/cs.cmu.edu/academic/class/15859-f11/www/notes/lecture09.pdf#page=6), Definition 9.4 and Theorem 9.6, weak optimization.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
