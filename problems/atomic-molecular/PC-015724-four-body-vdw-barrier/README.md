# PC-15724 · A two-term geometric exclusion law and limits of the four-body barrier evidence

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015724/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14137#issuecomment-8209737218) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/458cb88b7c7a7a8684baa5c06aa707278b2bf5a2/problems/atomic-molecular/PC-015724-four-body-vdw-barrier)

**Partial result.** For a uniform four-body Jacobi sphere the probability that any separation is below ε times the hyperradius is (105/4) ε³ (1 − 6ε²/5) + O(ε⁶). Potential rows at radius 3 have both signs across the archived channels.

This establishes a short-distance geometric effect, without a converged universal barrier, Efimov tetramer assignment, tunnelling probability or shielding result. The earlier claims of these properties are withdrawn.

The review identified artificial inner walls and inconsistent summaries. The revision goes one term beyond the leading pair count and audits only reproducible potential rows.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with SciPy. Run python3 -B geometry.py and compare [geometry.txt](geometry.txt). It checks the marginal expansion and reads the radial rows. It does not run or endorse the archived hard-wall test. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- E. Hiyama and M. Kamimura, Universality in Efimov associated tetramers in 4He, Phys. Rev. A 90, 052514 (2014): https://arxiv.org/abs/1409.2501
- J. Wang, J. P. D'Incao, B. D. Esry, and C. H. Greene, Origin of the Three-body Parameter Universality in Efimov Physics, Phys. Rev. Lett. 108, 263001 (2012): https://arxiv.org/abs/1201.1176
- P. Naidon, S. Endo, and M. Ueda, Physical Origin of the Universal Three-body Parameter in Atomic Efimov Physics, Phys. Rev. A 90, 022106 (2014): https://arxiv.org/abs/1208.3912
- P. Naidon, S. Endo, and M. Ueda, Microscopic Origin and Universality Classes of the Efimov Three-Body Parameter, Phys. Rev. Lett. 112, 105301 (2014): https://arxiv.org/abs/1403.0294
- J. von Stecher, J. P. D'Incao, and C. H. Greene, Four-body legacy of the Efimov effect, Nature Physics 5, 417 (2009): https://arxiv.org/abs/0810.3876
