# PC-14179 · Inner-quadrature dependence of two real-part zeros in a cut-off field model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014179/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13424#issuecomment-8232831893) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/01c176ddb0c8a224092b9e8eb7ef2386c6754fcf/problems/high-energy/PC-014179-crossed-field-dyson-schwinger-propagators)

**Partial result.** At 320 χ nodes, refining the internal grids moves the uncoupled zero from 6.463 to 6.795 × 10⁸ and the complex-pole zero from 6.697 to 7.050 × 10⁸. The paired shift is smaller than the individual grid drifts.

Numerical sign changes of the real mass operator for the stated cutoff and closures. No converged physical critical field or cutoff-independent location is claimed.

This replaces the earlier χ-only precision claim. The definition below includes the inner integrations, subtraction and proper-time cutoff.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 grid.py with NumPy and SciPy and the original verify_all.py. [Complete output](grid.txt) includes the last relative step. The earlier audit.py only varied the external mesh.

## Sources

- https://arxiv.org/abs/2203.00019 (Fedotov, Ilderton, Karbstein, King, Seipt, Taya, Torgrimsson, Phys. Rep. 1010, 1-138 (2023), "Advances in QED with intense background fields")
- https://arxiv.org/abs/2504.02608 (EPJ Plus 2025 strong-field QED survey)
- https://arxiv.org/abs/2109.00634 (Mironov & Fedotov, Phys. Rev. D 105, 033005 (2022), https://doi.org/10.1103/physrevd.105.033005)
- https://arxiv.org/abs/2003.06909 (Mironov, Meuren & Fedotov, Phys. Rev. D 102, 053005 (2020), https://doi.org/10.1103/PhysRevD.102.053005)
- https://arxiv.org/abs/2006.15370 (Di Piazza & Lopez-Lopez, Phys. Rev. D 102, 076018 (2020), https://doi.org/10.1103/PhysRevD.102.076018)

Text and data CC BY 4.0. Code Apache-2.0.
