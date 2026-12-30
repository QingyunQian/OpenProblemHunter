# PC-3397 · A triplet matching counterexample and benchmark-dependent thermal EFT errors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003397/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13935#issuecomment-8207969578) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/60004fb3f8f8efa5e37179b5c0b034946a9e6bd2/problems/high-energy/PC-003397-smeft-dim8-radiative-ewpt)

**Partial result.** The scalar triplet gives a positive Warsaw coefficient combination after equation-of-motion reduction. At the stated order-six benchmark the code gives positive x_c, v_n/T_n = 1.0658 and E_sph/T_n = 36.518. Order eight improves some observables but slightly worsens the 850 GeV wall-width estimate.

I withdraw Theorem 1, the tree-level impossibility assertion, the universal washout bounds and the uniform improvement factor. A controlled range for the baryon asymmetry across UV completions remains unresolved.

The triplet counterexample is due to the reviewer and follows the matching dictionary cited below. This revision works out the field redefinition and audits specific failures of the proposed quantitative criteria.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B audit.py with NumPy, SciPy and SymPy. Compare [audit.txt](audit.txt). The routine imports the earlier implementation for the counterexample, then directly evaluates the errors of the archived benchmark triples. Earlier pass messages are superseded.

## Sources

- https://arxiv.org/abs/2508.09989 (J. van de Vis, J. de Vries, M. Postma, Bubble Trouble: a Review on Electroweak Baryogenesis)
- https://arxiv.org/abs/2507.16905 (M. Chala, F. Fiore, G. Gil, Hot news on the phase structure of the SMEFT)
- https://arxiv.org/abs/2503.20016 (M. Chala, G. Guedes, The high-temperature limit of the SM(EFT))
- https://arxiv.org/abs/2406.02667 (M. Chala, J. C. Criado, G. Gil, J. L. Miras, Higher-order-operator corrections to phase-transition parameters in dimensional reduction)
- https://arxiv.org/abs/2012.03953 (M. Postma, G. White, Cosmological phase transitions: is effective field theory just a toy?)
- https://arxiv.org/abs/2005.00059 (C. W. Murphy, Dimension-8 operators in the Standard Model Effective Field Theory)
- https://arxiv.org/abs/1706.08945 (I. Brivio, M. Trott, The Standard Model as an Effective Field Theory)
- https://arxiv.org/abs/hep-ph/9508379 (K. Kajantie, M. Laine, K. Rummukainen, M. Shaposhnikov, Generic rules for high temperature dimensional reduction and their application to the Standard Model)
- https://arxiv.org/abs/2205.07238 (O. Gould, S. Guyer, K. Rummukainen, First-order electroweak phase transitions: a nonperturbative update)
- https://arxiv.org/abs/2506.04939 (J. Annala, K. Rummukainen, T. V. I. Tenkanen, Sphaleron rate in the broken electroweak phase from lattice simulations)
- https://arxiv.org/abs/2506.01585 (P. Li, M. J. Ramsey-Musolf, T. V. I. Tenkanen, Y. Wu, Gauge-invariant sphaleron rate and baryon washout in 3D effective field theory)
- https://arxiv.org/abs/2001.00568 (J. M. Cline, K. Kainulainen, Electroweak baryogenesis at high bubble wall velocities)

J. de Blas et al., [tree-level dictionary](https://arxiv.org/abs/1711.10391), Appendix D, as pointed out in review.
