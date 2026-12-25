# PC-14336 · Every symmetric four-qubit PPT state with two-qubit transpose rank at most seven is separable

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Generic separability at ranks (5,7,7) for symmetric four-qubit PPT states](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14336)

**Full solution**. The entire (5,7,7) family, including nongeneric kernels. More generally the two-qubit partial transpose having rank at most seven suffices under the PPT assumptions of the card.

Every state in the proposed family is a mixture of exactly seven symmetric pure product states in a shortest decomposition. There are no entangled exceptions. The decomposition is unique up to trivial changes when the two balanced kernel equations are coprime. When they have a common factor, there are infinitely many minimal decompositions. The proof uses the one-qubit transpose to obtain positivity on a finite algebra in the first case, and separates a circle from at most two residual points in the second.

Only states supported on the fully symmetric subspace are considered. A state commuting with permutations need not have this support. The result leaves the known (5,7,8) entangled examples untouched. The accompanying checks use exact arithmetic on two types of kernel, including a nonreduced intersection. The proof does not assume that a generic stratum is dense.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

[Original session extracts and separate revision tests](trace/record.md). The additional derivation is dated in [proof.md](proof.md#additional-derivation-25-december-2026).
