# PC-12023 · Paired missing-cone and distributed-mask trials in grid MicroED

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012023/) · Full solution

For the specified four-atom synthetic crystal and exhaustive phasing algorithm, at 1.56 Å with 51 of 257 reflections and RMS intensity SNR 2, the cone recovers 111/240 structures versus 230/240 for shell-matched distributed omissions. At 129 of 257 reflections both recover 240/240. All 36 matched conditions and a projection ambiguity are supplied.

Synthetic kinematic data, an exact grid prior, and Gaussian noise on form-factor-corrected intensities. The results concern that specified crystal and solver. The 240 paired trials per condition measure sampling uncertainty, without a claim of universal thresholds.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Standards for MicroED](https://journals.iucr.org/c/issues/2025/07/00/nh3003/), especially the missing-cone examples.

Text and data CC BY 4.0. Code Apache-2.0.
