# PC-13870 · Separating half-life tables from excitation-slope sensitivity in a survival network

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013870/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15354#issuecomment-8230747123) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/9e4e59bd04234276da75aa24403017034d462cd0/problems/nuclear/PC-013870-rprocess-transactinide-survival)

**Partial result.** For 304Cm in the FRDM2012 and FRLDM2015 HF calculation, changing the assumed γ_GT from 1.25 to 0.25 MeV⁻¹ moves P(hit Z≥104) from 2.065×10⁻¹² to 0.01008 with either half-life table. This is a slope sensitivity. HFB27 with HFB14 fails to reproduce published survival to 290Ds. The lower-N median is larger in four of five comparisons.

A controlled comparison within one absorbing-chain implementation. The cause of the HFB discrepancy and predictive survival probabilities remain open.

The original comparison changed two inputs simultaneously. I withdraw its first-forbidden attribution, the universal neutron-number trend and the claim of reconciliation with Holmbeck et al.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 test.py with the original verify_all.py, rprocess_survival.py and data directory. [Output](test.txt) gives both targets per row. The five medians are from the lines containing med(N=182-192) in verification_output.txt.

## Sources

- E. M. Holmbeck, T. M. Sprouse, and M. R. Mumpower, "Nucleosynthesis and observation of the heaviest elements", Eur. Phys. J. A 59, 28 (2023): https://doi.org/10.1140/epja/s10050-023-00927-7 and https://arxiv.org/abs/2304.01850
- E. M. Holmbeck, J. Barnes, K. A. Lund, T. M. Sprouse, G. C. McLaughlin, and M. R. Mumpower, "Superheavy Elements in Kilonovae", Astrophys. J. Lett. 951, L13 (2023): https://doi.org/10.3847/2041-8213/acd9cb and https://arxiv.org/abs/2304.02125
- A. Ravlic and W. Nazarewicz, "Weak decays in superheavy nuclei" (2024/2025): https://arxiv.org/abs/2409.04620
- A. Ross, A. Imai, M. Ristic, M. R. Mumpower, and R. Wollaeger, "Kilonova Signatures of Nuclear Mass Model and Composition Variations" (2026): https://arxiv.org/abs/2611.36702
- M. R. Mumpower, T. Kawano, T. M. Sprouse, N. Vassh, E. M. Holmbeck, R. Surman, and P. Moller, "Beta-delayed fission in r-process nucleosynthesis", Astrophys. J. 869, 14 (2018): https://doi.org/10.3847/1538-4357/aaeaca and https://arxiv.org/abs/1802.04398 and https://matthewmumpower.com/data
- N. Vassh et al., "Using excitation-energy dependent fission yields to identify key fissioning nuclei in r-process nucleosynthesis", J. Phys. G 46, 065202 (2019): https://doi.org/10.1088/1361-6471/ab0bea and https://arxiv.org/abs/1810.08133
- T. Marketin, L. Huther, and G. Martinez-Pinedo, "Large-scale evaluation of beta-decay rates of r-process nuclei with the inclusion of first-forbidden transitions", Phys. Rev. C 93, 025805 (2016): https://doi.org/10.1103/PhysRevC.93.025805 and https://arxiv.org/abs/1507.07442
- IAEA RIPL-4 nuclear structure and fission barrier tables (BSkG3, WMM, HFB-27, WS4): https://github.com/IAEA-NDS/RIPL-4
- TALYS nuclear reaction database (HFB-14 hfbpath, ETFSI mamdouh fission barriers): https://github.com/arjankoning1/talys
- WinNet nuclear astrophysics reaction network tables (Panov 2010 neutron-induced fission, JINA REACLIB neutron capture, FRDM2012/FRLDM2015/QRPA2019/NUBASE2020): https://github.com/nuc-astro/WinNet

Holmbeck et al., https://arxiv.org/abs/2304.01850
