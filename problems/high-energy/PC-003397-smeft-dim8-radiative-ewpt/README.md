# PC-3397 · Uniform coexistence bounds for a static singlet plus top thermal potential

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003397/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13935#issuecomment-8230384200) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1892ea17a72e4441ca4ac27d50152e906a98b118/problems/high-energy/PC-003397-smeft-dim8-radiative-ewpt)

**Partial result.** In a homogeneous singlet plus top thermal model I bound the order-eight error of the coexistence mass by 2Br² and the error of the broken minimum by 16Br²/b on 0 ≤ h/T ≤ 1. Three new positive-quartic examples compare orders six and eight to the exact static singlet denominator.

Partial result at specified leading thermal order. Full finite-temperature SMEFT matching, nucleation, wall dynamics and baryogenesis remain open.

I withdraw the unsupported benchmarks and give a new exact-reference comparison including the squared top interaction. The triplet sign argument is prior work.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B audit.py with SciPy and compare [audit.txt](audit.txt). Order 0 denotes the static reference. The earlier verify_all.py concerns superseded benchmarks and is not used here.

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
