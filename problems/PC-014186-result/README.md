# [PC-14186 · A free dimer test mass with matched static compliance and a protected force profile](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14186)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** A finite layered mass with the same mass and static compliance as its uniform control moves a patterned 1% force error into an optical band while retaining acoustic modes. In a specified thermal protocol including a smooth residual error, the calculated phonon contrast rises from 0.09850 to 0.98206. All 63 internal modes are included.

The result is a theoretical design and all-mode evaluation in a finite free longitudinal harmonic model. No device fabrication or measurement is claimed. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Henkel and Folman, internal decoherence and thermal contrast https://arxiv.org/abs/2112.01263

Published problem source https://doi.org/10.1103/PhysRevA.110.042221

Text and data CC BY 4.0. Code Apache-2.0.
