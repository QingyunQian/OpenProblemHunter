# Research log for PC-13254

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I separated the budget spent reading record quality from the sites needed to recover a phase. Conditioning on the quality record gives a commuting experiment across copies.

## Verification

Checked the logical parity experiment, treatment of the protected flags, both binomial-tail directions, and the restriction of soft-record optimization to unspread seeds.

## Scope

The closed state includes a protected copy of the strength flags which is not available to the interference detector. The budget counts touched record sites per copy, with flag readout and classical communication specified separately. The conclusion is for this specified dynamics and access model.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013254/)

- [Spatial records](https://arxiv.org/abs/1608.05377)
- [Branching and circuit complexity](https://arxiv.org/abs/2609.37375)

## Prior work on this problem

[#2585](https://github.com/OpenRSI-Foundation/physics-commons/issues/2585) and [its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2589) bound hidden readings and discuss prescribed Clifford propagation. Here the optimal accessible set can be chosen after learning a random strength pattern. I derive an exact statistical experiment for that adaptive allocation, including arbitrary joint measurements across copies and a moving threshold under local spreading.

## Revision · 2027-01-01 06:04:50 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17768#issuecomment-8273399130)

Derived the partial-line qubit-plus-flag reduction, a dominance channel at fixed full-line count, an exact finite enumeration for joint tests, and matching fidelity bounds at arbitrary spreading time. Distinguished optimal one-copy allocation from the many-copy optimization.

A separation threshold at all times in the specified closed repetition dynamics and flag-selected site budget, for hard as well as arbitrary soft seeds. No universal threshold for unrestricted dynamics is asserted.
