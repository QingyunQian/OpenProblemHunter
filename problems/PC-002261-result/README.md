# PC-2261 · A matched nonintegrable exchange pair reverses the singlet entropy advantage

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Late-time entanglement in matched local spin chains with commuting and noncommuting charges](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2261)

**Full solution**. Existence answer for a chosen pair as requested. Periodic chains of four-site cells, identical inhomogeneous exchange, isospectral cell fields and explicitly prepared mid-spectrum states. Nonintegrability is proved in the bounded-range conserved-charge sense.

For intervals starting at the third site of a cell and ending on a cell boundary, with any fixed limiting fraction below one half, singlet minus commuting time-mean entropy is exactly $`1-2\log 2<0`$ nats. Both sector Haar predictions are extensive with the same constant correction. The exceptional trajectories miss even the leading difference. A local-charge obstruction for inhomogeneous swaps is included.

This tests the stated freedom to choose initial states. It shows why nonintegrability plus energy concentration alone do not imply typicality. There are extra collective symmetries and an invariant permutation-symmetric subspace. I make no claim about a generic quench with only the three charges.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
