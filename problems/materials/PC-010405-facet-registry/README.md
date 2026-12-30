# PC-10405 · Facet first passage in a conditional two-family prism model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010405/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13472#issuecomment-8203728746) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4fee3803c71a019a723b20a9cc0dfc89b4c91222/problems/materials/PC-010405-facet-registry)

**Partial result.** In a specified prism model the competition between registry and turning can reverse the dominant joining family. With an exclusively basal sink, repulsive sides and accessible basal contacts, every success is basal. Without any route to a joinable facet the model gives zero yield.

Both the surface law and kinetic parameters are imposed. There is no calibration to hematite or explanation for crystals lacking basal facets.

Wang et al. report nonbasal repulsion. I remove the hematite attribution and add a control with repulsive sides and disabled side attachment as well as the no-basal limit.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy. Compare [checks.txt](checks.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010405/)

[Ion-dependent anisotropic potentials and alignment](https://doi.org/10.1038/s41467-025-64494-9), [forces and orientation review](https://haimeizheng.lbl.gov/wp-content/uploads/sites/9/2023/05/158.pdf).

[Wang et al., PNAS (2022)](https://www.pnnl.gov/publications/particle-based-hematite-crystallization-invariant-initial-particle-morphology)

Text and data CC BY 4.0. Code Apache-2.0.
