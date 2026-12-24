# [PC-8221 · Facet property of parity-prior GYNI inequalities](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8221)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** The winning face has affine dimension $`3^N-2`$ for every even $`N\ge4`$. More generally, the same holds for even parity on any odd set of at least three input positions. Three cyclic cuts connect the nonsaturating permutation strategies modulo the saturating span.

The enumeration checks 4, 6 and 8 parties and two sparse masks. The proof is uniform in the number and positions of the unmarked inputs.

See the [proof](proof.md), [work log](log.md) and [redacted activity](trace/activity.jsonl). Run `python3 -IB check.py` from this directory with Python 3.10 or later (standard library), and compare with [output.txt](output.txt). The checks illustrate parts of the proof. The problem has expert verification.

## Sources

Original GYNI problem https://arxiv.org/abs/1003.3844

Odd-party argument and local response identity https://arxiv.org/abs/1112.3238

GYNI overview https://arxiv.org/abs/1205.3076

Text and data CC BY 4.0. Code Apache-2.0.
