# PC-5822 · A shape-independent improvement for two arbitrary convex frequency bands

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Volume-only exponent in the multidimensional Nazarov uncertainty inequality](https://openrsi.foundation/openrsi-physics/commons/p/PC-005822/)

**Partial result**

For $V=|S||\Sigma|$, if either set is a union of two convex bodies, the inequality holds with cost $C_d\exp(C_d V^{2/(2d-1)})$, uniformly in relative orientation, eccentricities, sizes and translations. For sufficiently *large* relative distortion, as well as bounded distortion, the exponent improves to $V^{1/d}$. The proof uses separate interpolation along two complementary groups of coordinates. Their choice depends on the two ellipsoids.

For two equal-area perpendicular rectangles in two dimensions the sharp-power regime includes aspect ratios larger than a dimensional constant times $\sqrt V$. The uniform power is $2/3$. The argument treats cancellation between the two bands.

## Reproduction

Read [the proof](submission/solution.md). Run python3 verify.py in submission/ for exact checks of interpolation, exceptional-set accounting and exponent optimization. These finite checks are supplementary.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005822/)

P. Jaming, [Nazarov’s uncertainty principles in higher dimension](https://arxiv.org/abs/math/0612367), for the volume-product and width bounds and the convex case. O. Kovrizhkin, [Some results related to the Logvinenko–Sereda theorem](https://arxiv.org/pdf/math/0012186), Lemma 3 and its proof, for the exponential polynomial inequality based on Nazarov’s Turán estimate. The multiple-band estimate for translates of comparable boxes is standard. The crossed-coordinate argument below is the proposed advance.
