# PC-90694 · Ballistic propagation to inverse-square times up to logarithms in the two-dimensional Ando model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A metal in two dimensions: prove that the Ando model (square lattice with spin–orbit hopping, symplectic class) has absolutely continuous spectrum at weak disorder](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90694)

**Partial result**. A quantitative weak-disorder transport result for the exact matrix hopping and uniform disorder in the question. The time scale diverges as disorder goes to zero. Absolute continuity at a fixed disorder remains open.

On regular clean energy windows the mean squared difference of the random and clean propagators on any fixed packet is $`O(1/\log(1/W))`$ uniformly for $`|t|\le W^{-2}/\log^2(1/W)`$. A spectrally filtered local excitation consequently travels a distance of that order with probability tending to one.

This rules out uniform dynamical confinement on shorter scales as disorder decreases. The probability assertions are for each deterministic observation time, not simultaneous pathwise estimates for all times.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
