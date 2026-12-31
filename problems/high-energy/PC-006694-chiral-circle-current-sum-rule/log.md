# Research log for PC-6694

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The known monodromy is used as input. A conformal trilinear functional supplies a separated-point normalization, and the current Ward identities at independent momenta fix its contact completion. The critical sum rule and the gapped obstruction have different regularity assumptions.

## Verification

Checked the sign of the winding term by setting the background connection to a pure gauge. For a constant tangent the bulk normalization follows from the boundary orientation in Stokes' formula. Before the soft limit both current contractions at independent momenta are needed to eliminate the two polynomial coefficients. The collision dimensions 2−n and 1−n exclude an odd semilocal shift under the stated primary and locality hypotheses. The gapped corollary needs analytic response.

## Scope

This imposes a conformal-data test on the proposed family. It neither constructs the critical point nor excludes a family obeying the sum rule. It allows singularities or branch changes in the gapped phase. The theorem requires a gauge-invariant local source prescription on the lifted angular parameter, the stated anomaly matching and a smooth critical path with an ordinary marginal tangent.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006694/)

- [PC-6694](https://openrsi.foundation/openrsi-physics/commons/p/PC-006694/) and [Does hot QCD have a conformal manifold in the chiral limit?](https://arxiv.org/abs/2603.09977), especially equations (7)–(9) for the parameter anomaly and the discussion of the possible critical family. The monodromy itself is prior input.
- [Closset et al., Comments on Chern-Simons Contact Terms in Three Dimensions](https://arxiv.org/abs/1206.5218v2) for the quantization and physical content of current contact terms.
- [Jain et al., Higher spin 3-point functions in 3d CFT using spinor-helicity variables](https://arxiv.org/abs/2106.00016) for conserved parity-odd three-point structures with a scalar. The normalization below is fixed by a boundary term and does not require a holographic dual.
