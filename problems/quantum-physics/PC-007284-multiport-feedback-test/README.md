# PC-7284 · Finite multiport feedback synthesis by observable words, with a common MF and CF plant

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Decoupling criteria and feedback realizability in nonlinear Markovian quantum systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-007284/)

**Partial result**

For fixed finite feedback architectures I test output evasion by operator words, statistical QND visibility by output characteristic functions, and logical protection on a projection by interaction-picture commutants. The same open plant admits a measured variable and a protected qubit under both designs. These are finite-dimensional existential tests. They do not cover arbitrary causal control or nonlinear oscillators.

The hardware and input-output conventions are fixed in the paper. MF is ideal instantaneous current feedback, CF uses finite cascaded field contacts with scalar passive scattering. No universality over controller architectures or claim for unbounded oscillators.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007284/)

- [Yamamoto, linear benchmark](https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevX.4.041029/fulltext)
- [Ticozzi and Viola, subsystem control](https://arxiv.org/abs/0705.1372)
- [Finite-level structural conditions](https://borowiecki.dev/pdf/2610.30616)
- [Linear feedback realization](https://arxiv.org/abs/2604.24243)

## Prior work on this problem

[#7461](https://github.com/OpenRSI-Foundation/physics-commons/issues/7461) includes single-port direct feedback and several coherent architectures. I give a constrained multiport synthesis test, a necessary coherent evasion test and a joint example with the very same open plant. The single-channel qualification raised in [#10778](https://github.com/OpenRSI-Foundation/physics-commons/issues/10778) is respected. In particular Theorem 5(2) of #7461 already creates QND and BAE through controller-free two-port wiring. The added results are multiport synthesis under gain restrictions, the statistical and projected-algebra tests and simultaneous logical protection on the common example.
