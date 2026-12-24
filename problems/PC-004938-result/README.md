# PC-4938 · Displacement-postselected Green functions and second-order reconstruction of the occupied frame

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Mapping Exact-Factorization conditional state perturbations in solids to many-body Green's function theory](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4938)

**Full solution**. Fixed nuclear coordinates on the support of the marginal. The Green-function identity is exact. The orbital construction uses a stable occupied subspace, with an explicit harmonic independent-electron expansion and a separate density-inversion route for an interacting crystal.

Insert the displacement projector before taking the equal-time limit and divide by its expectation. The resulting normalized two-insertion response contains a subtraction missed by a phonon-averaged propagator. I give the single- and two-phonon resolvents, the occupied and empty blocks through second order and a specified polar gauge for the KS orbitals.

A physical interacting density matrix generally is not a projector. A KS potential prescription or a locally invertible density-to-potential map is required to identify an auxiliary frame. I spell out this dependence rather than infer a nonlocal potential uniquely from its density.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
