# PC-15217 · A subtraction null for stress-release correlations and a finite-size exponent audit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015217/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13719#issuecomment-8205998124) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/eec95253ad5c0742355453d1aec6253d32dfdb2a/problems/soft-matter/PC-015217-active-matter-stress-fluctuations)

**Partial result.** Independent pre- and post-event stresses with equal variance already give a 0.707 correlation between release and prior stress. The proposed avalanche formula maps the quoted ranges to 2.72–3.31. Its agreement with the observed tails is withdrawn.

I retain a null-model and consistency test only. The old production tables are withdrawn. No large-system exponent, independent torque mechanism or universal exclusion of exponent two is established.

The review identified mathematical coupling, omitted runs and an inconsistent exponent comparison. The new executable checks a variance-sensitive null and the correct image of the exponent rectangle.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 standard library. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- C. Ruscher and J. Rottler, Residual stress distributions in athermally deformed amorphous solids from atomistic simulations, https://arxiv.org/abs/1908.01081
- P. K. Morse, S. Roy, E. Agoritsas, E. Stanifer, E. I. Corwin, and M. L. Manning, A direct link between active matter and sheared granular systems, https://arxiv.org/abs/2009.07706
- R. Mandal and P. Sollich, How to Study a Persistent Active Glassy System, https://arxiv.org/abs/2012.01195
- D. Korchinski, C. Ruscher, and J. Rottler, Signatures of the spatial extent of plastic events in the yielding transition in amorphous solids, Phys. Rev. E 104, 034603 (2021), https://arxiv.org/abs/2101.10688
- Y.-E. Keta, R. Mandal, P. Sollich, R. L. Jack, and L. Berthier, Intermittent relaxation and avalanches in extremely persistent active matter, Soft Matter 19, 3871 (2023), https://arxiv.org/abs/2212.09836
- T. Ghosh, P. Sollich, and S. K. Nandi, An elastoplastic model approach for the relaxation dynamics of active glasses, https://arxiv.org/abs/2411.10793
- R. Wiese, E. Ferrero, and D. Levis, Avalanches in active glasses with finite persistence, https://arxiv.org/abs/2512.00523
- A. Ghaznavi, S. Rossi, F. Zamponi, and M. L. Manning, Yielding in dense active matter, https://arxiv.org/abs/2512.03252
