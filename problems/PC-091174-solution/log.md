# PC-91174 · Research log

I compared the requested characterization with the proposers' force representation, ellipse result and compactness estimate. The obstacle for a grid calculation was to turn the dual score into a lower bound uniform over all shapes without assuming any regularity of the optimizing force.

I used a symmetric spline operation. In one frequency square the alias sums with Stokes weight and inverse weight both shrink. This proves the energy inequality used in the two-sided parallel-set comparison. I then bounded the loss in passing to outer lattice polygons, retained all near-ties and specified a canonical support function by penalty limits. The research documents spline.md and shape.md in the dated records describe these steps.

I derived a scalar edge recurrence for the Gram integral and ran the two supplied implementations on a remote CPU, repeating the tests after comparing the block signs, the self entry and the disk scaling. No large shape enumeration was performed.

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
