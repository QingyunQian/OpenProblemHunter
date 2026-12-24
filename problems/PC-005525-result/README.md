# PC-5525 · Shared density moments and a strict finite element mode conversion certificate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Semidefinite bounds that account for spatial filtering in topology optimization](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5525)

**Full solution**. An SDP hierarchy for arbitrary nonnegative row-stochastic filters. A reproducible mass-lumped one-dimensional benchmark uses a fixed physical radius. Costs are given as matrix dimensions and dense arithmetic bounds.

On the two-interior-node mesh the independent-box SDP is at least $`1/17`$. The basic filtered relaxation certifies at most $`1/61`$, and its two-variable refinement certifies the exact attainable $`1/65`$. The objective is the fraction of modal intensity converted from even to odd.

The strict test uses an explicitly specified small scalar reaction-diffusion element problem. The mesh analysis gives worst-case resources, with no assertion of a uniform improvement on every refined mesh or a performance claim about a particular waveguide.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
