# [PC-5650 · Complete outer tests for noisy instrument compression and a six-input photonic witness](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5650)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** For finite instruments, a convergent family of semidefinite outer tests yields linear prepare-and-measure witnesses for every family outside the d-simulable set. A two-basis qutrit example tolerates explicit preparation, readout and sampling errors. All trials including erasures count.

This is a witness construction with a theoretical noise demonstration. No laboratory measurements were performed. The analytic threshold is sufficient. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Instrument definition https://arxiv.org/abs/2604.06528

Prior subspace simulation methods for measurements https://arxiv.org/abs/2202.12980

Photonic encodings https://arxiv.org/abs/2608.25010

Text and data CC BY 4.0. Code Apache-2.0.
