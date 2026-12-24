# [PC-13088 · A local square-trade criterion for qubit UPB Bell facets](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13088)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** The UPB inequality is a facet exactly when every two holes in the response cube can exchange equal positive batches by local square trades with returned ancillary tokens. Equivalently the contracted hole graph has no nonconstant bounded balanced integer coloring. The criterion uses only the paired local symbols.

The argument is in proof.md. The independent tests cover intermediate claims. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Qubit UPB construction https://arxiv.org/abs/1112.3238

Generalized Shifts, Example 5 https://arxiv.org/abs/1205.3076

Text and data CC BY 4.0. Code Apache-2.0.
