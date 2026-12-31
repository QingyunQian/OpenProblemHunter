# PC-15716 · A conditional wall-yield test and a finite slip diagnostic

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015716/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15283#issuecomment-8229982066) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8d2a799e9fe619858aac4662116944fa30eb320f/problems/soft-matter/PC-015716-sgr-wall-yielding-bc)

**Partial result.** A wall stress of 0.0028 versus a bulk yield estimate of 0.00308 does not exclude all elevated static noise levels. In a dimensionless local SGR example scaled to this ratio, x₀=0.30 and xw=0.35 still allow an arrested wall. The local equality occurs near 0.420.

A conditional local test and a slip diagnostic. I do not fit a spatial SGR profile or derive an upper bound on wall fluidization in an emulsion.

I withdraw the complete-resolution claim, blanket rejection of static elevation and the 1.25-fold ceiling. The old cosh curves had independent fitted amplitudes and did not solve spatial SGR.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 test.py with NumPy and SciPy for the local threshold example in [test.txt](test.txt). The stated slip numbers are observations from Section 4 of verification_output.txt only.

## Sources

- P. Sollich, Phys. Rev. E 58, 738-759 (1998), https://arxiv.org/abs/cond-mat/9712001
- J. Goyon, A. Colin, G. Ovarlez, A. Ajdari, and L. Bocquet, Nature 454, 84-87 (2008), https://arxiv.org/abs/0803.1352
- S. M. Fielding, M. E. Cates, and P. Sollich, Soft Matter 5, 2378-2382 (2009), https://arxiv.org/abs/0812.3300
- L. Bocquet, A. Colin, and A. Ajdari, Phys. Rev. Lett. 103, 036001 (2009), https://arxiv.org/abs/0903.0439
- S. M. Fielding, Rep. Prog. Phys. 77, 102601 (2014), https://arxiv.org/abs/1309.3422
- V. Mansard, L. Bocquet, and A. Colin, Soft Matter 10, 6984-6989 (2014), https://doi.org/10.1039/c4sm00230j
- J. Paredes, N. Shahidzadeh, and D. Bonn, Phys. Rev. E 92, 042313 (2015), https://doi.org/10.1103/PhysRevE.92.042313
- A. Scagliarini, M. Lulli, M. Sbragaglia, and M. Bernaschi, Europhys. Lett. 114, 64003 (2016), https://arxiv.org/abs/1604.00785
- L. Derzsi, D. Filippi, G. Mistura, M. Pierno, M. Lulli, M. Sbragaglia, M. Bernaschi, and P. Garstecki, Phys. Rev. E 95, 052602 (2017), https://arxiv.org/abs/1611.01980
- A. Nicolas, E. E. Ferrero, K. Martens, and J.-L. Barrat, Rev. Mod. Phys. 90, 045006 (2018), https://arxiv.org/abs/1708.09194
