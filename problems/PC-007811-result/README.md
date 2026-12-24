# [PC-7811 · Pair correlations cannot even determine the sign of an urban scaling change](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7811)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** Two fixed territories have identical joint one-cell laws and all two-site laws at every displacement, yet switching from three-cell to four-cell units moves the exponent in opposite directions. I give an exact multiscale formula using spatial inclusion statistics and verify it against direct fits for four partitions.

The argument is in proof.md. The independent tests cover intermediate claims. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Urban scaling mechanisms and the aggregation question https://publications.pik-potsdam.de/rest/items/item_28210_3/component/file_28255/content

Text and data CC BY 4.0. Code Apache-2.0.
