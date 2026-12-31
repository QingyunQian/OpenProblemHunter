# PC-5991 · Sharp range of the quartic first passage at fixed normalized peak height

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005991/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15267#issuecomment-8229978756) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/da26c8e04a0ea1ef5a8578549023f4668a1b2acf/problems/soft-matter/PC-005991-glass-quartic-cutoff-boson-peak)

**Partial result.** For positive continuous, strictly unimodal excess spectra with a quartic tail, the attainable first-passage ratios at fixed $\Gamma$ are exactly $0<t<(2/\Gamma)^{1/4}$ with $t=1$ excluded, plus $t=1$ when $\Gamma=2$. Thus even at fixed $\Gamma<2$ either ordering is possible. The prior 33-state empirical claims are withdrawn.

Part 3 at the level of admissible spectral shapes. The result tests what follows from the definitions. It does not establish the realizability of the examples by structural glasses, constancy across annealing histories or trends across glass formers.

This replaces the previous threshold implication with a necessity and sufficiency proof and an explicit condition for restoring the implication. The earlier 33-state analysis and the regional classification are withdrawn. The missing raw inputs preclude a reliable protocol sensitivity test.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify_all.py with assertions enabled. The test constructs the spectra, checks monotonicity on a grid and brackets first crossings. See [output](verification_output.txt). The other simulation files are historical and support no current claim.

## Sources

- M. Suda, E. Lerner & E. Bouchbinder, Phys. Rev. B 114, 134113 (2026), https://arxiv.org/abs/2607.23603, DOI 10.1103/wtds-jlcz
- A. Moriel, E. Lerner & E. Bouchbinder, Phys. Rev. Research 6, 023053 (2024), https://arxiv.org/abs/2304.03661, DOI 10.1103/PhysRevResearch.6.023053
- L. Wang, A. Ninarello, P. Guan, L. Berthier, G. Szamel & E. Flenner, Nat. Commun. 10, 26 (2019), https://arxiv.org/abs/1804.08765, DOI 10.1038/s41467-018-07978-1
- A. Ninarello, L. Berthier & D. Coslovich, Phys. Rev. X 7, 021039 (2017), https://arxiv.org/abs/1704.08864, DOI 10.1103/PhysRevX.7.021039
- L. Berthier, E. Flenner, C. J. Fullerton, C. Scalliet & M. Singh, J. Stat. Mech. 064004 (2019), https://arxiv.org/abs/1811.12837, DOI 10.1088/1742-5468/ab1910
- C. Rainone, E. Bouchbinder & E. Lerner, Proc. Natl. Acad. Sci. U.S.A. 117, 5228 (2020), https://arxiv.org/abs/1911.07744, DOI 10.1073/pnas.1919958117
- E. Lerner, G. During & E. Bouchbinder, Phys. Rev. Lett. 117, 035501 (2016), https://arxiv.org/abs/1604.05187, DOI 10.1103/PhysRevLett.117.035501
- E. Lerner & E. Bouchbinder, J. Chem. Phys. 155, 200901 (2021), https://arxiv.org/abs/2108.13859, DOI 10.1063/5.0069477
- H. Mizuno, H. Shiba & A. Ikeda, Proc. Natl. Acad. Sci. U.S.A. 114, E9767 (2017), https://arxiv.org/abs/1703.10004, DOI 10.1073/pnas.1709015114
- M. Shimada, H. Mizuno & A. Ikeda, Phys. Rev. E 97, 022609 (2018), https://arxiv.org/abs/1711.04929, DOI 10.1103/PhysRevE.97.022609
- M. Shimada, H. Mizuno & A. Ikeda, Soft Matter 16, 7279 (2020), https://arxiv.org/abs/1907.06851, DOI 10.1039/D0SM00376J
- E. Bouchbinder, E. Lerner, C. Rainone, P. Urbani & F. Zamponi, Phys. Rev. B 103, 174202 (2021), https://arxiv.org/abs/2012.11558, DOI 10.1103/PhysRevB.103.174202
- E. DeGiuli, A. Laversanne-Finot, G. During, E. Lerner & M. Wyart, Soft Matter 10, 5628 (2014), https://arxiv.org/abs/1401.6563
- W. Schirmacher, G. Ruocco & T. Scopigno, Phys. Rev. Lett. 98, 025501 (2007), https://arxiv.org/abs/cond-mat/0701112
- A. Weisse, G. Wellein, A. Alvermann & H. Fehske, Rev. Mod. Phys. 78, 275 (2006), https://arxiv.org/abs/cond-mat/0504627, DOI 10.1103/RevModPhys.78.275
