# PC-6353 · Exactly 2, 3 and 100 monomial classes for the three Hermitian AME code searches

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6353) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

There are exactly two unrestricted [12,6,7] classes over F25. Among codes admitting the specified group-circulant presentation there are exactly three [18,9,10] classes over F121 and 100 over F169. I give all 105 representatives and their unrestricted and norm-preserving monomial automorphism orders.

Exhausts both parts using minimum-word normalization and character diagonalization, then tests equivalence under arbitrary coordinate permutations by projective contraction and frame recovery. The two known length-twelve classes exhaust that cell.

## Reproduction

Use `python3 -B verify.py` with a C++17 compiler installed as `c++`. Compare stdout with the [complete list and counters](trace/check.txt). The full run is deterministic and requires no data files.

Monomial classes, without a Galois quotient. The two length-eighteen counts concern the stipulated presentation family. Local-unitary classification is separate.

## Sources

[Bevins and Bidav](https://arxiv.org/abs/2608.05781), [Ideosphere, AME–MDS, version 1 and result ame-18](https://ideosphere.ai/papers/ame-mds).
