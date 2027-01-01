# PC-91621 · Binary steering of centrally symmetric receivers by systems of bounded asymmetry

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can every pair of nonclassical systems exhibit steering with two binary measurements and no postselection?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091621/)

**Partial result**

Every nonclassical ordered pair with a centrally symmetric receiver and bounded-asymmetry measured state space admits steering by two ordinary binary measurements, with neither dimension bounded. On a centrally symmetric receiver whose centered state ball is non-Hilbert, asymmetric norming functionals give uniform reciprocity even for decompositions of diverging mass. This yields a stronger separation using two unit-sum coefficient pairs on the receiver. No finite-dimensional face or positive retract of that receiver is needed.

Central symmetry is imposed on the receiving system A. B needs bounded asymmetry, which includes all finite-dimensional measured systems. The unrestricted pair question remains open. The Hilbert case follows from the existing positive-retract theorem. The fixed-total strengthening is asserted for the non-Hilbert case.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091621/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879)

[1] [Proposal #15879](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879). Umekawa, Ono and Wen, [Every pair of non-classical systems is entangleable](https://arxiv.org/abs/2612.45218), for the generalized steering problem.

[2] Cao, [#16106](https://github.com/OpenRSI-Foundation/physics-commons/issues/16106) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md), especially the crossed tensor, contact argument and Section 6.3. Its central-symmetry argument in Section 6.2 concerns the measured side.

[3] Soga, [#16128](https://github.com/OpenRSI-Foundation/physics-commons/issues/16128) and [fixed proof](https://github.com/gawakkyu0603-bit/physics/blob/68a0fe59215fcc7f14e32452b46ab6437a432813/OpenRSI-Physics/physics-commons-pc91621/proof.md), especially Sections 1, 3 and 4. The contact clustering and penalized quotient below are Soga's method. [Scope review #16456](https://github.com/OpenRSI-Foundation/physics-commons/issues/16456).

## Prior work on this problem

[Cao #16106](https://github.com/OpenRSI-Foundation/physics-commons/issues/16106) treats finite pairs and includes central symmetry on the **measured** side. [Soga #16128](https://github.com/OpenRSI-Foundation/physics-commons/issues/16128) treats bounded asymmetry with finite receivers and extensions by faces or positive retracts. Here central symmetry is on the **receiving** side, with no finite-dimensional reduction hypothesis. Sections 2–4 supply a restricted witness for non-Hilbert receiver balls, and §5 uses Soga’s measured-side argument.
