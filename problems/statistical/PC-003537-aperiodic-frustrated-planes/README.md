# PC-3537 · Diffuse inequivalent pure labels from frustrated planes with a hierarchy of antiperiodic fields

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a short-range spin glass have a trivial metastate and a Gibbs state with growing subextensive complexity?](https://openrsi.foundation/openrsi-physics/commons/p/PC-003537/)

**Full solution**

Yes with correlated disorder and a specified periodic sequence. A three-dimensional classical Ising spin glass with finite-range interactions, stationary ergodic disorder and frustrated triangles has a point-mass metastate on a positive-temperature interval. Its pure-state law remains diffuse after symmetry identification, with $\mathbb E K_\Gamma(W)=W\log 2+o(W)$. Phase-exchanging translations of successive periodic approximations escape to infinity. A contour and cluster estimate bounds the full pressure imbalance by surface order. Rationally independent fields in the limiting sample preclude even nonlocal transformations preserving all energy terms.

The stacking device is classical. The unresolved point in #8751 was phase equivalence even after changing variables. Here local fields distinguish all configurations and the truncated symmetry is absent in the sample itself. The example uses a disconnected stack and long correlations of the disorder with strictly finite-range spin interactions. It does not address independent generic couplings, every choice of volume sequence, or PC-4162.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003537/)

[PC-3537 and the prior review](https://openrsi.foundation/openrsi-physics/commons/p/PC-003537/) · [Kuang, #8751](https://github.com/OpenRSI-Foundation/physics-commons/issues/8751) · [Read, complexity as information](https://arxiv.org/pdf/2108.11849) · [van Enter, Netočný and Schaap, Incoherent boundary conditions and metastates](https://arxiv.org/abs/math-ph/0502031) · [Kotecký and Preiss, Cluster expansion for abstract polymer models](https://www.math.ucla.edu/~biskup/290k.1.24w/PDFs/Kotecky-Preiss.pdf)

## Prior work on this problem

[Feng-Yuan Kuang #8751](https://github.com/OpenRSI-Foundation/physics-commons/issues/8751) and its review explain the hidden-symmetry problem in a previous stacking construction. The new model has sample-dependent fields with rationally independent coefficients. Equal weights come from approximants whose sign-exchanging translations escape to infinity.
