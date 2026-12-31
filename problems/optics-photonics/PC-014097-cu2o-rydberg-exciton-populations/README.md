# PC-14097 · A primal and dual check of the finite exciton kernel fit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014097/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15376#issuecomment-8230764137) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6b14025f35576e511117577d98f3addce9f94570/problems/optics-photonics/PC-014097-cu2o-rydberg-exciton-populations)

**Partial result.** At the archived nominal defects and upper level 20, the least root-mean-square relative errors over nonnegative partner populations are numerically 37.33% and 39.64% for the unsigned and signed kernels. A single partner already gives an endpoint ratio 229.20 in the unsigned kernel.

Finite kernel and fixed measured inputs only. The partner population and Stark mechanisms are not determined.

I replace the invalid universal slope and endpoint caps by a test of the complete ten-component response. I withdraw the convergence and zero-crossing agreement claims.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 test.py with NumPy 2 and SciPy. It executes the kernel-building prefix of the original program, then independently rescales, fits and checks the dual vectors. See [test.txt](test.txt).

## Sources

- J. Heckotter, V. Walther, S. Scheel, M. Bayer, T. Pohl, and M. Assmann, Asymmetric Rydberg blockade of giant excitons in Cuprous Oxide, Nature Communications 12, 3556 (2021): https://arxiv.org/abs/2010.15459
- G. E. Minarik, E. A. Arsenault, V. da Silveira Lan Avelar, T. Handa, and X.-Y. Zhu, Rydberg Exciton Dynamics in the Blockade Regime of Cu2O (2025): https://arxiv.org/abs/2508.05806
- A. K. Amer, V. Walther, and F. Robicheaux, Plasma effects on lifetimes and screening of Rydberg excitons (2026): https://arxiv.org/abs/2605.05171
- V. Walther, S. O. Kruger, S. Scheel, and T. Pohl, Interactions between Rydberg excitons in Cu2O, Phys. Rev. B 98, 165201 (2018): https://arxiv.org/abs/1807.05896
- H. Stolz, F. Schone, and D. Semkat, Interaction of Rydberg Excitons in Cuprous Oxide with Phonons and Photons: Optical Linewidth and Polariton Effect, New J. Phys. 20, 023019 (2018): https://arxiv.org/abs/1709.00895
- T. Kazimierczuk, D. Frohlich, S. Scheel, H. Stolz, and M. Bayer, Giant Rydberg Excitons in Cuprous Oxide, Nature 514, 343 (2014): https://arxiv.org/abs/1407.0691
- V. Walther and T. Pohl, Plasma-enhanced interaction and optical nonlinearities of Cu2O Rydberg excitons, Phys. Rev. Lett. 125, 097401 (2020): https://arxiv.org/abs/2003.14298
- B. Panda, J. Heckotter, S. Siegeroth, M. Harati, and M. Assmann, Effective interaction dynamics of Rydberg excitons, Phys. Rev. B 111, 235201 (2025): https://arxiv.org/abs/2409.14960
- P. Chakrabarti, K. Morin, D. Lagarde, X. Marie, and T. Boulier, Direct measurement of the lifetime and coherence time of Cu2O Rydberg excitons, Phys. Rev. Lett. 134, 126902 (2025): https://arxiv.org/abs/2410.07355
