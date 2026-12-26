# PC-5032 · Photon boost radius

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5032) · [Analytic proof](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

The proof gives a form upper bound by the helicity-diagonal compression, two incomparability results, a quantitative comparison with the Cartesian square root, and a negative answer for every straight string in the question. One order direction remains unresolved in some sectors.

## How to check the proof

1. Use the flat momentum measure throughout. Projecting the Cartesian derivatives removes the longitudinal component, and differentiating the helicity frame gives the sign of $j-\sigma\zeta/p$. Section 1 fixes the domains before comparisons are made.
2. For the upper bound, use the local first-order curl before inserting the absolute radial coordinate. The opposite-helicity term has a minus sign in (1). The graph-core step is essential to pass to the positive square root.
3. For the strict witnesses, use a broad but finite annulus before choosing a positive-width interval in longitudinal momentum. The gamma ratio inequalities are exact.
4. In the disk calculation check the sign of the wall term in (4) by setting both indices equal. In the zero-angular-momentum case the ground state used for the weighted inequality is $r/p$. In the negative sectors the bound is multiplicative and does not prove unit-factor order.
5. In the string calculation the required object is a pairing with a nonlocal operator on a test function. The positive supersolution bounds its tail. The displacement enters the decisive angular component only as a Bessel multiplier.

## Supplementary checks

From this directory run `python3 -B verify.py` with Python 3.9 or newer. Only the standard library is needed. The same checks run with `python3 -OB verify.py`. The [captured output](trace/recheck.txt) includes

- rational checks of the helicity, the potential derivative, the radial sources and weight bounds,
- 289 disk matrix entries in a separate exactly solvable auxiliary Bessel case, including the outer wall,
- floating evaluations of the limiting Mellin constants, centered flux convergence and an independent angular quadrature.

These are diagnostics. The proofs of the continuum and domain statements are in the text. The finite matrices in the exploratory directory have discretization and boundary errors and are not used to certify an operator order.

## Source

G. M. Koczan, [arXiv:2309.12125](https://arxiv.org/pdf/2309.12125), especially Section 5, definitions of radial operators and discussion of string states. The formulation here is on the physical space, where longitudinal zero-mode extensions are dropped.
