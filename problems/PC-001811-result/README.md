# PC-1811 · A single stabilizer phase switch must leave a perfectly readable conditional record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Unitary symmetry constraints on pairwise ψ-epistemic models](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1811)

**Full solution**. A sufficient symmetry postulate on arbitrary measurable ontic spaces. It concerns just one binary subgroup at one ray. No topology, invariant volume, measurable choice of null sets over the group or deterministic ontic dynamics is needed.

If the two settings of a phase switch fixing a ray have non-mutually-singular conditional laws almost everywhere for each preparation of that ray (implementations may depend on the preparation), pairwise epistemicity fails. The kernels may both move the input point. A quantitative version bounds preparation overlap by experimental errors.

The postulate is additional physics about an idle control, not implied by the Born rule or by ensemble invariance. It excludes perfectly distinguishable conditional changes on the chosen preparation. The example proves strict weakening at the level of allowed implementations.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
