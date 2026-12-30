# PC-10390 · Signed currents and matched-power ambiguity in illustrative motor models

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010390/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13649#issuecomment-8205229421) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/a9c9f63dd0adae7004dd66b57f3d7f5d8a40a45e/problems/biophysics/PC-010390-signed-transduction)

**Partial result.** Two rate models at identical mechanical power can have opposite information currents. The kinesin point gives −172 nats/s but badly overpredicts published cargo dissipation, even after changing load, spring and diffusivity. The reference synthase runs at only 18.7 rev/s.

Illustrative model rates. Neither the kinesin nor the synthase parameters have been calibrated to biochemical kinetics.

Kato, Ariga and Tanogami already find the negative kinesin sign. I add a sequential kinetic sensitivity test against their heat budget and retain the matched-power ambiguity.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010390/)

- [Leighton and Sivak, Eqs. (9), (18) and applications](https://arxiv.org/pdf/2209.12084) give subsystem bounds, drive scales, step size and cargo diffusivities.
- [Grelier et al.](https://arxiv.org/pdf/2304.06690) analyze information in an autonomous rotary model. [Prior kinesin work](https://arxiv.org/abs/2607.18905) discusses discrete two-state stepping and time-scale separation.
- [Watt et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2947889/) give the animal mitochondrial ring count. [Bovine rotation experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC6983367/) and [substep comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC7703542/) motivate the unequal substep test.

[Kato, Ariga and Tanogami, §V.1 and Table I](https://arxiv.org/abs/2607.18905)
