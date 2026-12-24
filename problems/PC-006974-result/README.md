# [PC-6974 · Preparing the excited state first beats the proposed dynamical cooling bound](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6974)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** For a thermal qubit with positive upward rate r and initial excitation p, two bounded pulses and one auxiliary reset reduce the leading coefficient of r/g from π(4−p)/16 to 3π/16. The same three auxiliary levels suffice. A six-level variant needs no reset.

The argument is in proof.md. The independent tests cover intermediate claims. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Static proposal and qubit formula, equations (1) and (2) https://arxiv.org/abs/1205.3456

Text and data CC BY 4.0. Code Apache-2.0.
