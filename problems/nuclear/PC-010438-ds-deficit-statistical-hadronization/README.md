# PC-10438 · Canonical small-volume expansion and a four-point independent-of-LEP score for open charm

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010438/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14352#issuecomment-8212144764) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8318a025a03ef6edcb9fa722d02641c4786abb63/problems/nuclear/PC-010438-ds-deficit-statistical-hadronization)

**Partial result.** At fixed fugacities the neutral-pair ratio is a small-volume limit. A two-particle convolution gives its initial slope. The constant fragmentation input 0.172 already scores 2.094 on the four pp and p–Pb ratios. Even refitting the constant saves only 0.816 in this diagonal score.

I withdraw the uniform floor, the baryon evidence, the 18-point fit and the inference that the four points require thermalization. The limiting calculation does not determine a unique production mechanism.

Following the review, only the four hadronic meson points enter the diagnostic. The electron–positron fragmentation level is an input. A local convolution criterion replaces the earlier all-volume claim.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3. Run python3 -B audit.py and compare [audit.txt](audit.txt).  The earlier programs and their printed interpretations are historical. Only the revised conclusions in [proof.md](proof.md) apply.

## Sources

- P. Braun-Munzinger, K. Redlich, N. Sharma, and J. Stachel, Emergence of New Systematics for Open Charm Production in High Energy Collisions, JHEP 04 (2025) 058, https://arxiv.org/abs/2408.07496
- A. Andronic, P. Braun-Munzinger, K. Redlich, and J. Stachel, Statistical hadronization: successes and some open issues (2026), https://arxiv.org/abs/2604.07564
- F. Chinu for the ALICE Collaboration, The role of strangeness and baryon enhancement in heavy-quark hadronisation from pp to Pb-Pb collisions with ALICE (2026), https://arxiv.org/abs/2608.28297
- T. Song, E. Bratkovskaya, and K. Redlich, Hadronic final-state effects on open-charm production at LHC energies (2026), https://arxiv.org/abs/2611.11569
- ALICE Collaboration, Measurement of D_{s1}(2536)^+ and D_{s2}^*(2573)^+ production in pp collisions at sqrt(s) = 13 TeV, Phys. Rev. D 111 (2025) 112005, https://arxiv.org/abs/2409.11938
- A. Andronic et al., The multiple-charm hierarchy in the statistical hadronization model, JHEP 07 (2021) 035, https://arxiv.org/abs/2104.12754
- A. Bazavov et al. (HotQCD Collaboration), Chiral crossover in QCD at zero and non-zero chemical potentials, Phys. Lett. B 795 (2019) 15, https://arxiv.org/abs/1812.08235
- L. Altenkort et al. (HotQCD Collaboration), Heavy Quark Diffusion from 2+1 Flavor Lattice QCD with 320 MeV Pion Mass, Phys. Rev. Lett. 130 (2023) 231902, https://arxiv.org/abs/2302.08501
- S. Sharma, F. Karsch, and P. Petreczky, Charm degrees of freedom in hot matter from lattice QCD (2025), https://arxiv.org/abs/2501.01300
- M. He and R. Rapp, Charm-Baryon Production in Proton-Proton Collisions, Phys. Lett. B 795 (2019) 117, https://arxiv.org/abs/1902.08889
- Y. Chen and M. He, Charged-particle multiplicity dependence of charm-baryon-to-meson ratio in high-energy proton-proton collisions, Phys. Lett. B 815 (2021) 136144, https://arxiv.org/abs/2011.14328
- J. Cleymans, P. M. Lo, K. Redlich, and N. Sharma, Multiplicity dependence of (multi)strange baryons in the canonical ensemble with phase shift corrections, Phys. Rev. C 103 (2021) 014904, https://arxiv.org/abs/2009.04844
- L. Gladilin, Fragmentation fractions of c and b quarks into charmed hadrons at LEP, Eur. Phys. J. C 75 (2015) 19, https://arxiv.org/abs/1404.3888
- ALICE Collaboration, Charm production and fragmentation fractions at midrapidity in pp collisions at sqrt(s) = 13 TeV, JHEP 12 (2023) 086, https://arxiv.org/abs/2308.04877
- ALICE Collaboration, Charm fragmentation fractions and c cbar cross section in p-Pb collisions at sqrt(s_NN) = 5.02 TeV, Eur. Phys. J. C 84 (2024) 1286, https://arxiv.org/abs/2405.14571
- ALICE Collaboration, Measurement of prompt D_s^+-meson production and azimuthal anisotropy in Pb-Pb collisions at sqrt(s_NN) = 5.02 TeV, Phys. Lett. B 827 (2022) 136986, https://arxiv.org/abs/2110.10006
- ALICE Collaboration, Prompt D^0, D^+, and D^{*+} production in Pb-Pb collisions at sqrt(s_NN) = 5.02 TeV, JHEP 01 (2022) 174, https://arxiv.org/abs/2110.09420
- ALICE Collaboration, Observation of a multiplicity dependence in the p_T-differential charm baryon-to-meson ratios in proton-proton collisions at sqrt(s) = 13 TeV, Phys. Lett. B 829 (2022) 137065, https://arxiv.org/abs/2111.11948
- ALICE Collaboration, Lambda_c^+ production and baryon-to-meson ratios in pp and p-Pb collisions at sqrt(s_NN) = 5.02 TeV at the LHC, Phys. Rev. C 107 (2023) 064901, https://arxiv.org/abs/2211.14032
- ALICE Collaboration, Measurement of D^0, D^+, D^{*+} and D_s^+ production in pp collisions at sqrt(s) = 5.02 TeV with ALICE, Eur. Phys. J. C 79 (2019) 388, https://arxiv.org/abs/1901.07979
- ALICE Collaboration, Measurement of D-meson production at mid-rapidity in pp collisions at sqrt(s) = 7 TeV, Eur. Phys. J. C 77 (2017) 550, https://arxiv.org/abs/1702.00766
- ALICE Collaboration, Enhanced production of multi-strange hadrons in high-multiplicity proton-proton collisions, Nature Phys. 13 (2017) 535, https://arxiv.org/abs/1606.07424
- LHCb Collaboration, Multiplicity dependence of D_s^+/D^+ in p-Pb collisions at sqrt(s_NN) = 8.16 TeV, Phys. Rev. D 110 (2024) L031105, https://arxiv.org/abs/2311.08490
- STAR Collaboration, Observation of D_s^{+/-}/D^0 Enhancement in Au+Au Collisions at sqrt(s_NN) = 200 GeV, Phys. Rev. Lett. 127 (2021) 092301, https://arxiv.org/abs/2101.11793
