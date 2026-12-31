# PC-91536 · No elastic limit of the figure-eight knot lies on a sphere or plane

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must every elastic limit of a prime knot lie on a sphere or a plane?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091536/)

**Full solution**

The answer is no. In the prime class $4_1$ every limit in the question is neither spherical nor planar. More generally this holds for every non-torus twist knot. The new step is a quantization theorem for ambient-stationary spherical curves with at most two visits per point. Their normalized bending energy is $(2\pi m)^2$ for a positive integer $m$. In these classes the energy lies strictly between the values for $m=2$ and $m=3$.

I use the energy comparison and nonplanarity from Miura and the strong compactness theorem of Reiter and von der Mosel. The proof treats actual limits of global penalized minimizers. It does not assume isolated contacts or determine the spatial shape.

## Reproduction

From submission/ run `python verify.py` with Python 3 and SymPy. The calculation checks the variation and contact identities and the comparison of rational constants. The compactness and geometric arguments are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091536/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15271)

[1] H. Gerlach, P. Reiter and H. von der Mosel, [The elastic trefoil is the twice covered circle](https://arxiv.org/pdf/1510.06171), Conjecture 1.3, existence and Theorem 6.3.

[2] T. Miura, [The elastic figure-eight knot is not planar](https://arxiv.org/pdf/2610.32320v2), Theorems 1.2–1.4, Appendix A, Theorem B.2. This is the December revision.

[3] P. Reiter and H. von der Mosel, [Elastic knots: compactness, contact, and variational structure](https://arxiv.org/pdf/2610.26823), Theorem 1.1 and the related planar Theorem 12.1.

[4] T. Miura, [Li–Yau type inequality for curves in any codimension](https://arxiv.org/pdf/2102.06597), Theorem 1.1.

[5] [Figure Eight Knot, MathWorld](https://mathworld.wolfram.com/FigureEightKnot.html), prime knot notation. The twist-knot convention and the class $4_1$ are also described in [2, §1.2].
