# PC-15038 · A mixed-basis cutoff audit of slab-wedge entropies and their extrapolation ambiguity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015038/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14290#issuecomment-8211262111) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/045e3eb20c945e80df72ed7a7bf586e7ed5c1b2a/problems/gravitation/PC-015038-desitter-slab-sj-entropy)

**Partial result.** At T_max=1.2 the last-octave BD slope moves from 0.02268 to 0.01699 under basis enlargement, compared with a candidate 0.01526. The corresponding enlarged SJ slope is 0.17243 versus 0.15578. Two reasonable extrapolation powers leave materially different intercepts. The leading coefficient remains conjectural.

Finite-basis entropy calculation and cutoff sensitivity only. The internal-cap amplitude, additivity, continuum coefficient and full asymptotic law are not proved.

The review identified a previous-octave comparison and overstated edge and fixed-x agreement. I replace them with a three-basis calculation and two explicit extrapolation families. The claimed universal agreement and exact asymptotics are withdrawn.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- S. Surya, Nomaan X, and Y. K. Yazdi, Entanglement Entropy of Causal Set de Sitter Horizons, Class. Quant. Grav. 38, 115001 (2021): https://arxiv.org/abs/2008.07697
- A. Mathur, S. Surya, and Nomaan X, Spacetime Entanglement Entropy of de Sitter and Black Hole Horizons, Class. Quant. Grav. 39, 035004 (2022): https://arxiv.org/abs/2109.05845
- Y. K. Yazdi, Entanglement Entropy and Causal Set Theory, in Handbook of Quantum Gravity (Springer, 2024): https://arxiv.org/abs/2212.13586
- A. Mathur, Quantum Fields from Causal Order, PhD Thesis (2023): https://arxiv.org/abs/2308.06727
- J. Y. L. Jones and Y. K. Yazdi, Spectral Density of the Causal Propagator (2026): https://arxiv.org/abs/2606.00311
- J. Y. L. Jones and Y. K. Yazdi, Spectral Spacetime Entropy for Quasifree Theories (2026): https://arxiv.org/abs/2602.16782
- R. D. Sorkin, Expressing entropy globally in terms of (4D) field-correlations, J. Phys. Conf. Ser. 484, 012004 (2014): https://arxiv.org/abs/1205.2953
- N. Afshordi, S. Aslanbeigi, and R. D. Sorkin, A Distinguished Vacuum State for a Quantum Field in a Curved Spacetime: Formalism, Features, and Cosmology, JHEP 08, 137 (2012): https://arxiv.org/abs/1205.1296
- C. J. Fewster and R. Verch, On a Recent Construction of Vacuum-like Quantum Field States in Curved Spacetime, Class. Quant. Grav. 29, 205017 (2012): https://arxiv.org/abs/1206.1562
- S. Aslanbeigi and M. Buck, A preferred ground state for the scalar field in de Sitter space, JHEP 08, 039 (2013): https://arxiv.org/abs/1306.3231
- M. Saravani, R. D. Sorkin, and Y. K. Yazdi, Spacetime Entanglement Entropy in 1+1 Dimensions, Class. Quant. Grav. 31, 214006 (2014): https://arxiv.org/abs/1311.7146
