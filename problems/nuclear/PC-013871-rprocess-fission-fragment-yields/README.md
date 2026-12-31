# PC-13871 · Exact joint mass-window conditions and attainable bounds at fixed neutron loss

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013871/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15477#issuecomment-8232346558) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/61d1410e889581c10330102e498f5c7101af2cbf/problems/nuclear/PC-013871-rprocess-fission-fragment-yields)

**Partial result.** The FRLDM primary masses are published Mumpower et al. (2020) tables with no excitation dependence. They cannot distinguish spontaneous, neutron-induced and beta-delayed fission. I give a joint integer-window test and sharp kinematic bounds for arbitrary allocation of a fixed total loss. At loss 20 the upper bounds are 0.43424 for 291Pu and 0.39819 for 286Cm per event.

Mass accounting for binary events under neutron loss only. No calibration of decay probabilities, astrophysical channel dependence or final network abundances is claimed.

The contribution beyond the primary tables and Vassh et al. (2020) is the conditional allocation bound applied here. The former independent inequalities missed the joint constraint. I withdraw the full-solution and uncertainty claims.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 windows.py. The script exhausts ordered pairs through mass 320, checks the allocation intersection against individual neutron splits and reads the archived primary CSV. [Results](windows.txt).

## Sources

- E. M. Holmbeck, T. M. Sprouse, and M. R. Mumpower, Eur. Phys. J. A 59, 28 (2023), https://doi.org/10.1140/epja/s10050-023-00927-7 and https://arxiv.org/abs/2304.01850
- N. Vassh, M. R. Mumpower, G. C. McLaughlin, T. M. Sprouse, and R. Surman, ApJ 896, 28 (2020), https://arxiv.org/abs/1911.07766
- I. U. Roederer et al., Science 382, 1177 (2023), https://doi.org/10.1126/science.adf1341 and https://arxiv.org/abs/2312.06844
- M. R. Mumpower, Encyclopedia of Nuclear Physics (2026), https://arxiv.org/abs/2610.35424
- M. R. Mumpower, P. Jaffke, M. Verriere, and J. Randrup, Phys. Rev. C 101, 054607 (2020), https://arxiv.org/abs/1911.06344
- N. Vassh et al., J. Phys. G 46, 065202 (2019), https://arxiv.org/abs/1810.08133
- J.-F. Lemaitre, S. Goriely, A. Bauswein, and H.-T. Janka, Phys. Rev. C 103, 025806 (2021), https://arxiv.org/abs/2102.03686
- J. Randrup and P. Moller, Phys. Rev. Lett. 106, 132503 (2011), https://arxiv.org/abs/1103.0535
- P. Moller et al., FRLDM2015 barriers (Phys. Rev. C 91, 024310, 2015), FRDM2012 masses (ADNDT 109-110, 1, 2016), and BeoH 3.5.0 beta-delayed P_xn tables (ADNDT 125, 1, 2019); AME2020/NUBASE2020; ENDF/B-VIII.0 independent fission yields via IAEA Livechart REST API https://nds.iaea.org/relnsd/v1/data and https://github.com/shinokumura/tabfylibs
