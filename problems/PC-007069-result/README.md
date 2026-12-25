# [PC-7069 · Interacting unequal Euclidean balls](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7069)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** No intermediate composite satisfying the hypotheses admits the required interaction. A pure marginal reduces the problem to excluding one off-diagonal site. For the remaining $`SO(3)\times G_2`$ pair, a Lie bracket would equate two inequivalent cross-product actions on the octonions.

The even-site exclusion lemma is shared with the multipartite ball problem. The unequal-dimensional proof also requires the odd-dimensional reduction and the exceptional pair calculation.

See the [proof](proof.md), [work log](log.md) and [redacted activity](trace/activity.jsonl). Run `python3 -IB check.py` from this directory with Python 3.10 or later (standard library), and compare with [output.txt](output.txt). The checks illustrate parts of the proof. The problem has expert verification.

## Sources

Ball symmetries and the sphere-transitive list, Table I https://arxiv.org/abs/1111.4060

Multipartite product tests and the full rotation group result https://arxiv.org/abs/1804.05736

Other restrictions on composites https://arxiv.org/abs/1508.03491

Octonion realization https://math.ucr.edu/home/baez/octonions/node14.html

Text and data CC BY 4.0. Code Apache-2.0.


## Revision of 25 December 2026

The corrected proof uses the second marginal when the first slot has no mixing letter. Antipodal input pairs then prove independence of the other marginal and extend factorization to mixed products.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
