# PC-11439 · Collective degradable Pauli flags strictly improve the one-use infimum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11439) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Yes. For every fixed $2/3\le p<1$ I prove
$$ B_1(p)>0,\qquad 0\le B_k(p)\le \frac{\log_2(k+1)+\log_2 e}{k}.$$
Thus for each such $p$, every sufficiently large finite block length gives strict improvement.

Whole existence question. Assign each Pauli string deterministically to one product of two-label sets containing it. After a class-dependent correction the errors commute, giving an explicit degrading map. A geometric first-hit entropy bound controls the flag cost. For one use, compactness and equality in relative entropy data processing exclude zero even for nonorthogonal pure flags and unrestricted degrading maps.

## Reproduction

Run `python3 verify.py` from this directory. No dependencies. The [captured output](trace/check.txt) covers all six pairs, the 38 connected overlap supports, flag ray patterns and exact coverage probabilities for four noise rates through block length four.

No change to the prescribed Pauli representation is made. The proof gives existence of finite improving lengths without locating the smallest one. The original unflagged channel already has zero capacity in this range. Strictness below 2/3 is left open.

## Sources

- [Bounding the quantum capacity with flagged extensions](https://arxiv.org/abs/2008.02461), Pauli construction and discussion of multiple uses.
- [The structure of degradable quantum channels](https://arxiv.org/abs/0802.1360) and [Yard, Devetak and Hayden, Sec. 7.3](https://arxiv.org/pdf/quant-ph/0501045#page=35), single-letter formula and concavity.
- [Jenčová, Recoverability of quantum channels via hypothesis testing](https://arxiv.org/pdf/2303.11707), Petz equality and common recovery.
