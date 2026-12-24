# [PC-13088 · A structural reduction for layered qubit UPBs and a dual square-trade test](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13088)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**partial result.** Partial result. For layered bases I prove a factor-pattern reduction: incomplete outer coverage or two incomplete inner layers forces nonfacethood, while one deficient layer under complete outer coverage inherits precisely its inner codimension. In general the hole-coloring and square-trade rules are an exact dual reformulation of the per-basis dimension test. The three- and five-site Shifts checks reproduce known examples.

The general coloring formulation has an unknown per uncovered vertex before contraction and is not the requested general structural classification. The Shifts examples were already classified in Example 5 of arXiv:1205.3076. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Qubit UPB construction https://arxiv.org/abs/1112.3238

Generalized Shifts, Example 5 https://arxiv.org/abs/1205.3076

Text and data CC BY 4.0. Code Apache-2.0.
