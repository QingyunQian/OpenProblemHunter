# PC-5206 · A quantitative roughness obstruction for disorder-selected ground-state walls

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Existence of coupling-dependent boundary conditions generating regionally congruent spin-glass ground states](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5206)

**Partial result**. Gaussian bonds, all dimensions in the question. The exclusions hold simultaneously for all ground states, with no restriction on how the boundaries read the disorder.

No pair can have opposite relative spins on the two faces of even a single large axis-aligned plate of side comparable with $`R`$ and thickness below $`c_d\log R/\log\log R`$ inside the radius-$`R`$ box, eventually almost surely. More generally a disagreement set of size $`s`$ stays a positive Hamming fraction away from every deterministic family of fewer than $`\exp(c_d s)`$ candidate shapes, at scales $`s\gg\log R`$. A conditional version quantifies how much local disorder information is necessary.

The plate condition requires the opposite signs on corresponding pairs across the plate. The entropy estimate concerns the relative spin products, not the number of boundary bits. A rough wall of zero density remains possible.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
