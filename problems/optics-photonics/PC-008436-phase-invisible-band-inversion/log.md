# Research log for PC-8436

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the earlier gap-preserving shift with a reflected active sector plus a fixed reference sector. The second calculation supplies defined phases at finite pulse length and does not enter the topology argument.

## Verification

I checked the north-pole degree, both gap-closing momenta and the active versus fixed blocks. Differentiating the reflection reverses only transverse velocity. I checked the real Fourier integral of the dimer transient and that only finitely many multiplicities need to be excluded.

## Scope

The class allows several orbitals, coherent bulk dynamics and longitudinal detection. One admissible drive direction suffices to refute a diagnostic required to survive changes of drive. Transverse measurements and material-specific calibrations can add information.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008436/)

- [Shift-vector phase proposal](https://arxiv.org/abs/2106.14263)
- [Material dependence of HHG signatures](https://arxiv.org/abs/2303.17300)
- [Chern numbers and two-dimensional band models](https://arxiv.org/abs/1509.02295)
- [Earlier gap-preserving construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/7413)

## Prior work on this problem

Chen [#7413](https://github.com/OpenRSI-Foundation/physics-commons/issues/7413) changed even–odd phases without an inversion. Here a genuine topological change leaves even the individual harmonic amplitudes and phases unchanged, including relations within a single parity.
