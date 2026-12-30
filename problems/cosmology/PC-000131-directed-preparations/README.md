# PC-131 · Directed preparation currents with entry-relaxation bias

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000131/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14219#issuecomment-8210509067) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/77d12fe6c22bafd09ffbe49c8275c27301ab0dca/problems/cosmology/PC-000131-directed-preparations)

**Partial result.** Matched forward and reverse traffic cancels. A reversible two-state gate entered with ready probability p contributes [a−(a+b)p]₊/(a+b+κ) per visit. Even a small transient can dominate ordinary observers.

Conditional measure prescription. Suppression of Boltzmann observers requires a separate assumption on entry or the total visit-weighted transient. Its validity in de Sitter vacua is unresolved.

Vilenkin distinguishes fluctuations from ordinary observers. The review exposed the difference between rate balance and stationary entry. I add the exact transient threshold and reproduce the dominant-fluctuation example.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with the standard library. Compare [check.txt](check.txt). The additional inequalities in the response to review are analytic.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-000131/)

[Freivogel](https://arxiv.org/abs/1105.0244) · [Vilenkin](https://arxiv.org/pdf/hep-th/0611271) · [Bousso](https://arxiv.org/abs/1112.3341) · [Khoury and Wong](https://arxiv.org/pdf/2205.11524)

Text and data CC BY 4.0. Code Apache-2.0.
