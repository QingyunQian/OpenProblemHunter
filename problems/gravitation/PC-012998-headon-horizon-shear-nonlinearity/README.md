# PC-12998 · Normalization and interpolation sensitivity in a nine-run horizon-shear model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012998/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13532#issuecomment-8204730049) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e2434c18f1b2580bc598d13a21b216cd39da3a83/problems/gravitation/PC-012998-headon-horizon-shear-nonlinearity)

**Partial result.** Using the time-normalized coefficient 2.2794 gives 9.42% RMS fractional error. A competing overtone sum also improves the S2 fit, and the ranking changes with interpolation. The old 1.49% used an unmatched normalization.

The gauge tone is a candidate only. I withdraw the nine-run agreement, unique attribution, 75–85% share and proof of the origin of the boosted signal.

The reviewer identified an inconsistent null normalization and an ordinary competing tone. I refit the amplitudes for three calibrations and compare both tones on three interpolants.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2306.11142 (N. Khera et al., PRL 131, 231401 (2023), v1 and v2)
- https://arxiv.org/abs/2010.15186 (P. Mourier et al., PRD 103, 044054 (2021))
- https://arxiv.org/abs/2006.03940 (D. Pook-Kolb et al., canonical unit-normal null vector l_PK)
- https://arxiv.org/abs/2406.14611 (B. Bucciotti et al., PRD 110, 104048 (2024))
- https://arxiv.org/abs/2505.23895 (E. Berti et al., Sec. V Horizons)
- https://arxiv.org/abs/2512.00943 (S. Datta et al., Secs. 9 and 12)
- https://arxiv.org/abs/0804.0628 (M. Hannam et al., PRD 78, 064020 (2008), stationary 1+log Schwarzschild trumpet)
- https://arxiv.org/abs/gr-qc/0612097 (M. Hannam et al., J. Phys. Conf. Ser. 66, 012047 (2007))
