# PC-11900 · Timing exclusions and conditional impulse bounds for solar precursors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011900/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14227#issuecomment-8210515866) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/38a3d796bf7737e18cb5ddf9c599553bb747efd8/problems/plasma/PC-011900-precursor-impulse)

**Partial result.** Conditional delay bounds exclude the later 2012 bundle as the first trigger. A scalar drag model gives impulse sensitivities and an interval test when a baseline force is known. The first precursor is not causally classified for any event.

Kinematics and a toy drag model only. The event momentum balance is unevaluated.

Cheng et al. use topology and 3D MHD to infer a causal history. The timing exclusions here are weaker. I restrict the ambiguity argument to the unrestricted baseline model and show how independent bounds would change the inference.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SciPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-011900/)

[Cheng et al., 2012 March 13 case, §§3.2–3.4, Figs. 2–5 and Appendix C](https://arxiv.org/pdf/2308.13136). [2022 March 30 microwave and EUV study, §§3.1–3.2, Figs. 1–3](https://arxiv.org/pdf/2507.11998). [Hot-channel discovery study, pp. 2–4](https://arxiv.org/pdf/1203.4859). [Da et al. on thermal and nonthermal onset](https://arxiv.org/pdf/2609.12215). The inputs are approximate values in the published descriptions. No new image extraction or magnetic inversion is asserted.

Text and data CC BY 4.0. Code Apache-2.0.
