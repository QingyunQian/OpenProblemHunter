# PC-3726 · Color compensation and a pinned-boundary vortex comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003726/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13725#issuecomment-8206185954) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7a7a28be9943c550be7dc913930059796e1b6171/problems/nuclear/PC-003726-crystal-winding)

**Partial result.** For a strict common two-color subspace a constant color rotation compensates baryon phase. For a separate full-rank layered ansatz with fixed boundary traces the specified energy favors three unit cores. An impermeable wall changes the image sign and violates the pinned lower bound.

Fixed-phase model only. No equilibrium for an isolated rotating sample or dependence of the splitting on transverse pairing structure has been established.

The review identified the no-flow counterexample. I retain the compensation test, give a boundary-energy realization of the fixed trace and reproduce the opposite-sign control.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy. The [output](check.txt) distinguishes the two wall conditions.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-003726/)

- [Mannarelli, Rajagopal and Sharma](https://arxiv.org/pdf/hep-ph/0702021), especially the two-channel restriction and the superfluid interpretation, and the [crystalline matter review](https://arxiv.org/pdf/1302.4264).
- [Nakano, Nitta and Matsuura](https://arxiv.org/abs/0708.4096) on uniform CFL vortex repulsion and [the GL stability study](https://arxiv.org/pdf/1601.04656) on splitting versus core stability.
