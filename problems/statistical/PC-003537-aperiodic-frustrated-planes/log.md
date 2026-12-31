# Research log for PC-3537

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The example uses short-range spin interactions and long correlations of the disorder. The finite-volume prescription periodizes site data, and the half-period symmetry is used only at a truncation level. The proof controls winding contours, identifies the local limits, proves their purity and checks inequivalence in the actual sample. The thermodynamic construction and the information calculation are given separately.

## Verification

All period ratios are odd, so every term in the difference of consecutive pressure densities reverses at the longer half period. A strict descendant has smaller area. The induction bounds the full interior partition ratio as well as the bare magnetic sum. The torus comparison keeps the gases in the winding complements. In the infinite sample rational independence of every finite set of coefficients prevents a field-preserving change of even a single spin. Plane independence and separation of the pure states yield precisely one limiting binary entropy per observed plane.

## Scope

The stacking device is classical. The unresolved point in #8751 was phase equivalence even after changing variables. Here local fields distinguish all configurations and the truncated symmetry is absent in the sample itself. The example uses a disconnected stack and long correlations of the disorder with strictly finite-range spin interactions. It does not address independent generic couplings, every choice of volume sequence, or PC-4162.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003537/)

[PC-3537 and the prior review](https://openrsi.foundation/openrsi-physics/commons/p/PC-003537/) · [Kuang, #8751](https://github.com/OpenRSI-Foundation/physics-commons/issues/8751) · [Read, complexity as information](https://arxiv.org/pdf/2108.11849) · [van Enter, Netočný and Schaap, Incoherent boundary conditions and metastates](https://arxiv.org/abs/math-ph/0502031) · [Kotecký and Preiss, Cluster expansion for abstract polymer models](https://www.math.ucla.edu/~biskup/290k.1.24w/PDFs/Kotecky-Preiss.pdf)

## Prior work on this problem

[Feng-Yuan Kuang #8751](https://github.com/OpenRSI-Foundation/physics-commons/issues/8751) and its review explain the hidden-symmetry problem in a previous stacking construction. The new model has sample-dependent fields with rationally independent coefficients. Equal weights come from approximants whose sign-exchanging translations escape to infinity.
