# [PC-2052 · A correlated-block sufficient condition for the real Mirlin–Evers relation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2052)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**full solution.** Under explicit block scaling, tail transfer and sparse clustering hypotheses, the tail index times the typical exponent equals the mean exponent at the rescaled moment, for every positive real tail index. The criterion allows dependence between box weights and internal fluctuations and even perfectly coincident extremes in neighboring boxes.

This is the explicit-scaling-hypotheses route in the question. Whether the hypotheses hold at every Anderson transition remains open. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Original relation https://arxiv.org/abs/cond-mat/0003332

Cascade approach and independence of generations https://arxiv.org/abs/1004.1537

Anderson scaling background https://arxiv.org/abs/0707.4378

Text and data CC BY 4.0. Code Apache-2.0.
