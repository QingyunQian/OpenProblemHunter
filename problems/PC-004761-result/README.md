# PC-4761 · A Maxwell aperture with one retained singular function that needs every propagating lane

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Basis compatibility between operator singular-value functions and physical transverse-aperture wave modes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4761)

**Partial result**. An exact mode-count criterion for prescribed isolated single-mode guides (non-mixing couplers with diagonal transfer), with a continuous-aperture family requiring arbitrarily many additional modes under that restriction.

When couplers cannot mix lanes (isolated guides with diagonal transfer), for each $`m\ge2`$ the target $`D=\tfrac12 I+\tfrac12 P`$ has $`C=1`$, yet all $`m`$ propagating lanes ($`m-1`$ additional modes) are necessary and sufficient, transmitting the retained function at unit power; a second rank-one example ($`D=P`$) shows a discarded singular-value tail is unnecessary for this overhead among diagonal transfers. When lateral lane mixing is permitted, however, a passive combiner and splitter around a single guide realizes $`T=P`$ with error $`1/2<\epsilon`$ and exact unit-power transmission on $`u`$, achieving $`C=1`$ with zero excess; general Maxwell-realizable couplers with lateral mixing remain open.

The cost counts modes across the internal cut. The prescription forbids lateral mixing and bypasses. Continuous guide profiles are power ports at uniform leads. No assertion is made about free-space pupils with arbitrary mode converters or near-field transport.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
