# PC-13345 · Finite-range detuning and linewidth sensitivity for a light Bose impurity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013345/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14286#issuecomment-8231019607) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7b4735c2dc2566685e170e80701dafe1134d5867/problems/atomic-molecular/PC-013345-light-bose-impurity-efimov-resonances)

**Partial result.** Across the five finite positive scattering lengths the model shift falls from 0.02740 to 0.00732 and the half-width from 0.01133 to 0.00436 in first-excited-trimer units. The unitarity width differs by about 54% from the corresponding Blume benchmark, so the finite-range budget is qualitative.

I withdraw the Suite 5B and 5C survival tables and all confirmed tetramer-width or complete-resolution claims. There is no mixture-specific survival verdict.

I specify the softened Born–Oppenheimer surface and shifts, compare with Blume Table III and separate the Gaussian rotation test from the softened model.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B audit.py using the standard library and compare [audit.txt](audit.txt). This reads the archived seven-channel output, checks each printed shift and quality factor and computes the offsets. It does not regenerate the original few-body simulation.

## Sources

- N. Mostaan, N. Goldman, and F. Grusdt, A unified theory of strong coupling Bose polarons: From repulsive polarons to non-Gaussian many-body bound states (DOI: 10.1103/7vdd-8vb4): https://arxiv.org/abs/2305.00835
- A. Christianen, J. I. Cirac, and R. Schmidt, Bose polaron and the Efimov effect: A Gaussian-state approach, Phys. Rev. A 105, 053302 (2022): https://arxiv.org/abs/2108.03175
- A. Christianen, J. I. Cirac, and R. Schmidt, Phase diagram for strong-coupling Bose polarons, SciPost Phys. 16, 067 (2024): https://arxiv.org/abs/2306.09075
- D. Blume, Few-boson system with a single impurity: Universal bound states tied to Efimov trimers, Phys. Rev. A 99, 013613 (2019): https://arxiv.org/abs/1901.03542
- P. Naidon and S. Endo, Efimov physics: a review, Rep. Prog. Phys. 80, 056001 (2017): https://arxiv.org/abs/1610.09805
- M. Sun and X. Cui, Enhancing the Efimov correlation in Bose polarons with large mass imbalance, Phys. Rev. A 96, 022707 (2017): https://arxiv.org/abs/1707.03149
- J. Levinsen, M. M. Parish, and G. M. Bruun, Impurity in a Bose-Einstein condensate and the Efimov effect, Phys. Rev. Lett. 115, 125302 (2015): https://arxiv.org/abs/1505.04530
- S. M. Yoshida, S. Endo, J. Levinsen, and M. M. Parish, Universality of an impurity in a Bose-Einstein condensate, Phys. Rev. X 8, 011024 (2018): https://arxiv.org/abs/1710.02968
