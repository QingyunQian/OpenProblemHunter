# [PC-9197 · Even-dimensional ball gbits with reduced symmetry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9197)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** Every gate in the connected group acts by a product of rotations, including for proper transitive subgroups and arbitrary numbers of wires. Averaging the second derivative of product probabilities over biased signs excludes the off-diagonal letters. A two-dimensional fixed plane handles the vector multiplicity for $`SU(3)`$.

The companion unequal-ball argument uses the same even-site exclusion lemma. This proof covers the multipartite case without assuming transitivity on joint pure states.

See the [proof](proof.md), [work log](log.md) and [redacted activity](trace/activity.jsonl). Run `python3 -IB check.py` from this directory with Python 3.10 or later (standard library), and compare with [output.txt](output.txt). The checks illustrate parts of the proof. The problem has expert verification.

## Sources

Ball symmetries and the sphere-transitive list, Table I https://arxiv.org/abs/1111.4060

Multipartite product tests and the full rotation group result https://arxiv.org/abs/1804.05736

Text and data CC BY 4.0. Code Apache-2.0.
