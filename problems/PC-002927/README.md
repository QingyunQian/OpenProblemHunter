# PC-2927 · NP-hard Pauli-sparse sign optimization on connected graphs with efficient classical Gibbs queries

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2927) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

The discrete value is NP-hard to inverse-polynomial normalized additive error. A bounded-degree MaxCut gap also transfers at constant scale. The constructed connected Laplacians have O(n) Pauli terms, polynomial diagonal group, all bits active, and a deterministic polynomial-time routine for all required Gibbs expectations.

This gives the requested hardness alternative. The same construction preserves the base SDP relaxation separately and shows why efficient Gibbs queries need not give the discrete optimum.

## Reproduction

Run `python3 verify.py` with the standard library. The cube dimension is reduced to enable exhaustive comparison. The proof covers arbitrary m and sets m=N² for linear Pauli sparsity.

The hard part is polynomial-size in the succinct input. The result does not imply exponential hardness in the number of qubits.

## Sources

[Structured SDP setting](https://arxiv.org/abs/2510.08292), Alimonti–Kann (TCS 2000) on cubic MaxCut and [Berman–Karpinski](https://www.cs.umd.edu/~gasarch/TOPICS/pcp/BK99.pdf) for the gap version.
