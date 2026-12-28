# PC-91174 · Research log

I compared the requested characterization with the proposers' force representation, ellipse result and compactness estimate. The obstacle for a grid calculation was to turn the dual score into a lower bound uniform over all shapes without assuming any regularity of the optimizing force.

I used a symmetric spline operation. In one frequency square the alias sums with Stokes weight and inverse weight both shrink. This proves the energy inequality used in the two-sided parallel-set comparison. I then bounded the loss in passing to outer lattice polygons, retained all near-ties and specified a canonical support function by penalty limits. The research documents spline.md and shape.md in the dated records describe these steps.

I derived a scalar edge recurrence for the Gram integral and ran the two supplied implementations on a remote CPU, repeating the tests after comparing the block signs, the self entry and the disk scaling. No large shape enumeration was performed.

**Subsequent numerical bounds.** After [Denis Titov’s submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/11085) I compared a scalar anisotropic trace estimate with a pair of reflected linear combinations. Cubing trigonometric polynomials permits exact manipulation of the weighted Fourier form and its rearrangement constant. I shrank the numerical candidate to leave strict slack, tested positivity on the whole angular interval, and checked it again by half-angle substitution.

I extended Titov’s second-moment upper comparison to six even moments, finding coefficients by a floating-point quadratic solve and optimization of the support. The search was ill-conditioned at high orders. I used the rounded data only as trial coefficients, making no use of convergence or a numerical inverse in the proof. Independent rational evaluations in two bases agreed exactly for all three scalars used in the final bounds. See [bounds.md](bounds.md) for the derivation.

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
