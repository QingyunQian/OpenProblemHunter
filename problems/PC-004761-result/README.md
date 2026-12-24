# PC-4761 · A Maxwell aperture with one retained singular function that needs every propagating lane

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Basis compatibility between operator singular-value functions and physical transverse-aperture wave modes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4761)

**Full solution**. An exact mode-count criterion for prescribed isolated single-mode guides, with a continuous-aperture family requiring arbitrarily many additional modes.

For each $`m\ge2`$ the target has $`C=1`$, yet all m propagating paths are necessary and sufficient. The retained function can be transmitted exactly at unit power. A second rank-one example shows that even a discarded singular-value tail is unnecessary for large overhead.

The cost counts modes across the internal cut. The prescription forbids lateral mixing and bypasses. Continuous guide profiles are power ports at uniform leads. No assertion is made about free-space pupils with arbitrary mode converters or near-field transport.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
