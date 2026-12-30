# PC-12023 · Paired missing-cone and distributed-mask trials in synthetic MicroED

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012023/) · Partial result

On an off-grid four-scatterer target with 1,820 candidate occupancies, at 1.56 Å, 51/257 reflections and RMS intensity SNR 2, the missing-cone change in recovery relative to shell-matched dispersal is −13.33, −9.38, +1.67 and −2.08 percentage points for [001], [100], [110] and [111] respectively. Each estimate uses 480 paired trials. The two small changes are below one paired standard error in magnitude.

These 144 settings measure one structure under a strong candidate-site prior. The old coarse-grid comparison is superseded. Transfer to general crystals, continuous refinement and experimental MicroED remains open.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Standards for MicroED](https://journals.iucr.org/c/issues/2025/07/00/nh3003/), especially the missing-cone examples.

Text and data CC BY 4.0. Code Apache-2.0.
