# PC-5176 · Constrained loop characters as a presentation of a partially massless gauge theory

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005176/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13762#issuecomment-8206593033) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5acb45afed8ab6c843c6cab5e6b743c42dc98842/problems/high-energy/PC-005176-loop-condensate)

**Partial result.** With a hard joining constraint, a common modulus, a normal plaquette constraint and tuned trace subtraction, an averaged loop-area action reduces to the partially massless phase action at fixed modulus.

This is a constrained effective description. No transition of unconstrained extended objects, vacuum stability theorem or microscopic origin of the stiffness ratio is established.

[Skvortsov and Vasiliev, §5.1](https://arxiv.org/abs/hep-th/0601095) already give the vector one-form, gauge fixing, antisymmetric constraint and residual symmetry. The increment here is a representation of that local system by additive loop characters and an explicit constrained area action.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 standard library. Run python3 -B verify.py and compare [audit.txt](audit.txt). These symbol and jet checks concern the local reduction only. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005176/)

[Hinterbichler and Joyce](https://arxiv.org/pdf/2507.15932) · [Iqbal and McGreevy](https://arxiv.org/abs/2106.12610) · [PM charges](https://arxiv.org/abs/1507.00355)

[Skvortsov and Vasiliev, section 5.1](https://arxiv.org/abs/hep-th/0601095)

Text and data CC BY 4.0. Code Apache-2.0.
