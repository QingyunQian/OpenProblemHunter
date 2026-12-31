# PC-10405 · Sharp kinetic intervals and an identifiability limit for facet selection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010405/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13472#issuecomment-8228513286) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e782f33984e7d11b1109df1f6299751d593ff4a9/problems/materials/PC-010405-facet-registry)

**Partial result.** For two registered states I derive sharp join-share bounds for interval-valued sticking rates. Even exact pre-join forces and mobilities leave the entire open interval possible if both terminal rates are unknown. In a hypothetical sensitivity set the two extreme habits retain opposite majorities but the unit-aspect verdict is not robust.

A model identifiability result only. Independent material-specific rates, a roughness calibration and a quantitative application remain missing.

I recover the review counterexample and derive an occupation-time criterion for robust selection under uncertain sticking rates. I cannot infer the material parameters independently from alignment data.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B audit.py with NumPy and SciPy. Compare [audit.txt](audit.txt). Each endpoint and central value is compared to the full 972-state absorbing solve. The old verify.py grid is a hypothetical model only.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010405/)

[Ion-dependent anisotropic potentials and alignment](https://doi.org/10.1038/s41467-025-64494-9), [forces and orientation review](https://haimeizheng.lbl.gov/wp-content/uploads/sites/9/2023/05/158.pdf).

[Wang et al., PNAS (2022)](https://www.pnnl.gov/publications/particle-based-hematite-crystallization-invariant-initial-particle-morphology)

Text and data CC BY 4.0. Code Apache-2.0.


## Shared-rate check

The new final block of audit.py tests inversion on two shapes and prediction of a third under fixed hypothetical interactions. See the [proof](proof.md). The force and kinetic data requested by the reviewer remain missing.
