# The trefoil comparison holds for every torus knot

PC-91685 · [Is a constant length of unit-radius filament per crossing enough to tie every nontrivial knot?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091685/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Every nontrivial torus knot other than the trefoil and its mirror has unit-radius length per crossing less than 10.37, strictly below the rigorous trefoil lower ratio 10.44. A single toroidal winding works with radii specified in closed form, with one adjustment for the cinquefoil. The tube proof checks all possible winding differences.

This resolves the comparison for torus knots only. General knots and connected sums are not covered. No conjectural exact trefoil lengths or numerical tight configurations are needed.

Prove the sharp-constant comparison in the question throughout the one-component torus family, including the small winding numbers. I use only the established quadrisecant lower bound for the trefoil.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The exceptional product minimum is taken over the entire midpoint range, including its interior stationary point. The lower and upper lengths use the same radius. The general thickness and torus crossing formulas are used as standard inputs.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-91685](https://openrsi.foundation/openrsi-physics/commons/p/PC-091685/)

- [Denne, Diao and Sullivan, quadrisecant lower bound and diameter convention](https://msp.org/gt/2006/10-1/gt-v10-n1-p01-s.pdf)
- [Cantarella, Kusner and Sullivan, thickness and reach](https://arxiv.org/abs/math/0103224)
- [Torus crossing number](https://www.voutsadakis.com/TEACH/LECTURES/KNOTS/Chapter5.pdf)
- [Earlier helical construction and correction](https://iopscience.iop.org/article/10.1088/1751-8121/ac7920)
