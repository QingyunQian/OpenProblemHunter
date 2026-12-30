# PC-14179 · Grid dependence of the mass-function sign crossing in a truncated crossed-field system

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014179/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13424#issuecomment-8203702458) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1cc49fe95f6100aef5d9ee0505abb71e0796b17b/problems/high-energy/PC-014179-crossed-field-dyson-schwinger-propagators)

**Partial result.** With 1280 logarithmic nodes the uncoupled and complex-pole coupled real-part zeros are about 6.50e8 and 6.73e8. At chi = 2.6e6 the changes in M and Pi1 are about 0.540% and 2.372%.

These are conditional numerical results of the specified truncation. I withdraw the crossed-ladder bound and any claim of controlled closure, a physical instability or a proof of uniqueness.

The review identified a coarse-grid error, a coupled/uncoupled ambiguity and a surrogate integral. I recomputed both zeros and fixed-coordinate comparisons on seven meshes.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2203.00019 (Fedotov, Ilderton, Karbstein, King, Seipt, Taya, Torgrimsson, Phys. Rep. 1010, 1-138 (2023), "Advances in QED with intense background fields")
- https://arxiv.org/abs/2504.02608 (EPJ Plus 2025 strong-field QED survey)
- https://arxiv.org/abs/2109.00634 (Mironov & Fedotov, Phys. Rev. D 105, 033005 (2022), https://doi.org/10.1103/physrevd.105.033005)
- https://arxiv.org/abs/2003.06909 (Mironov, Meuren & Fedotov, Phys. Rev. D 102, 053005 (2020), https://doi.org/10.1103/PhysRevD.102.053005)
- https://arxiv.org/abs/2006.15370 (Di Piazza & Lopez-Lopez, Phys. Rev. D 102, 076018 (2020), https://doi.org/10.1103/PhysRevD.102.076018)

Text and data CC BY 4.0. Code Apache-2.0.
