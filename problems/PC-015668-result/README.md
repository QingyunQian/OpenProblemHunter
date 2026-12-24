# PC-15668 · Finite-patch Kitaev exchange at weak oscillator displacement with a residual damping bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Engineering Kitaev honeycomb exchange using local thermal baths](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15668)

**Partial result**. A finite-patch, small-displacement expansion and a trace-distance estimate for an additional Markovian damping model. The strong-displacement lattice construction is open.

Discrete gapped bond modes induce Kitaev exchange through fourth order when the dimensionless coupling is sufficiently small for the finite patch. With thermal Lindblad broadening, the reduced spin dynamics has an explicit finite-time error relative to the closed model.

The sufficient expansion radius shrinks with patch size. The residual rate model is assumed phenomenologically. No derivation from arbitrary microscopic continuum baths or validity at order-one displacement on a lattice is claimed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
