# PC-4956 · A subtracted spectator sum and an explicit mixed-mode correction in power-law inflation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Subtraction of the squared Mukhanov–Sasaki Hamiltonian and its intermode terms](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4956)

**Full solution**. Leading mixed contribution of the squared free Hamiltonian in the gauge-fixed interaction picture, with a fixed infrared box, a specified subtraction scheme and a finite observation interval.

A single-mode power only sees a retarded kernel times the summed subtracted spectator energies at first order in a product state. The sum vanishes for the index-three-halves vacuum in this prescription. For power-law inflation with index five halves it is a nonzero absolutely convergent inverse-fifth-power lattice sum. I give a cutoff bound and an omission test.

This computes only the indicated interaction. The finite subtraction is a renormalization condition, not a unique covariant completion of quantum gravity. It can shift quadratic background terms. A prediction combining other gravitational vertices, state preparation and counterterms requires matching in the same scheme.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
