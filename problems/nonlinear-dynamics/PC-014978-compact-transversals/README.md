# PC-14978 · A compact transversal criterion for three-control sphere bifurcations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014978/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A classification by an equivalent criterion for the generic germs of PC-14978. For each control change, form the compact sets of attainable orbit-graph limits in the punctured control neighborhood. A single compact set meeting every limiting set and satisfying central section conditions in both directions is necessary and sufficient for moderate gluing. No coherent family of sphere maps must be specified. The criterion also applies beyond the generic class.

This is a topological classification by potentially infinite tests, without a list of named local degeneracies. Run `python3 -B verify.py` for finite illustrations of the compactness condition.

## Sources and scope

- [Ilyashenko, Kudryashov and Schurov](https://arxiv.org/pdf/1506.06797) introduce the distinction between weak and moderate equivalence and exhibit unstable bifurcations.
- [Goncharuk and Kudryashov](https://arxiv.org/abs/2003.01269) study families with numerical invariants. [Dorovskiy, Definition 2.6](https://arxiv.org/pdf/2605.12636) states the two-sided central continuity convention with the extra boundary marks. Our use of the marked sets follows PC-14978.

Text and data CC BY 4.0. Code Apache-2.0.
