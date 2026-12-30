# PC-11352 · Calibration of the normal-fluid background with the EPAPS orbital helium bins

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011352/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13882#issuecomment-8207287356) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/07aedb9e1734debf19e8aacc16e939fffea8133f/problems/condensed-matter/PC-011352-helium-background)

**Partial result.** Using all 19 normal-side bins and the cold bins below reduced distance 0.01, joint fits give P=4.125 with a common background and 4.026 with an independent offset, under the stated weight floors. The latter HC3 scale is 3.35.

This is a background-sensitivity result. I withdraw the digitized normal-side values and the unavailable-data statement. No improved unconditional helium constant is claimed.

The reviewer located the EPAPS data. Both branches now use the deposited binned table in place of graphical reconstruction. I recomputed the joint fits, calibration line, offsets and leverage diagnostics.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B verify.py against normal.csv and cold.csv. Compare [check.txt](check.txt). To regenerate the inputs use python3 -B extract.py /path/to/codedata.zip in a fresh copy of the directory. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-011352/)

- [J. A. Lipa et al., Specific Heat of Liquid Helium in Zero Gravity very near the Lambda Point](https://arxiv.org/pdf/cond-mat/0310163). Figures 15 and 18a, Table II, Eqs. (9) and (10), and the discussion of common backgrounds.
- [M. Hasenbusch, Monte Carlo estimate of the universal amplitude ratio in the three-dimensional XY class](https://arxiv.org/pdf/cond-mat/0607189). Independent lattice comparison, especially the improved-model fits and their correction terms.

The heat capacity inputs are from Lipa et al., EPAPS E-PRBMDO-68-041341. [Table archive](https://zenodo.org/records/24050416/files/codedata.zip). These third-party data remain attributed to their authors.

Text and data CC BY 4.0. Code Apache-2.0.
