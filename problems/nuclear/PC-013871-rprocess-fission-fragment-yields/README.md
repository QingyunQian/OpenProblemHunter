# PC-13871 · Exact joint mass-window conditions and attainable bounds at fixed neutron loss

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013871/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15477#issuecomment-8241417692) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/a33b5e65bd62bb6819b73589d093ac8ff9fa1015/problems/nuclear/PC-013871-rprocess-fission-fragment-yields)

**Partial result.** At loss 20 the sharp mass-only upper bounds per event from the complete FRLDM tables are 0.43420 for 291Pu and 0.39816 for 286Cm. At loss 36 the 304Cm bound is 0.80227. I check both envelopes at all 40 integer losses below 40 by enumeration and cumulative sums.

Mass accounting for binary events under neutron loss only. No calibration of decay probabilities, astrophysical channel dependence or final network abundances is claimed.

The second review identified a yield cutoff and rescaling in the selected CSV. I recomputed the full table from the unmodified Mumpower et al. archive, retaining all printed entries. The result concerns conditional allocation bounds, with no claim of calibrated reaction or abundance predictions.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

From this directory run python3 -B verify_all.py for the archived mass sums. For the source check run python3 -B verify_all.py /path/to/mumpower_frldm_ascii.zip with the unmodified [original archive](https://matthewmumpower.com/media/datasets/mumpower_frldm_ascii.zip). This checks its SHA256, reads all three members directly and reconstructs [the mass sums](data/primary_mass_sums.csv) before testing all 120 parent-loss combinations. Use Python with assertions enabled. Both modes gave the same [results](windows.txt). The former data/frldm2020_selected_yields.csv and simulation sources are historical and excluded from these bounds.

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

[Mumpower data catalogue](https://matthewmumpower.com/data/) and [original ASCII archive](https://matthewmumpower.com/media/datasets/mumpower_frldm_ascii.zip).
