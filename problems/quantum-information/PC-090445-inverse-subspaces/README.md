# Inverse circuits and the middle rounds of a quantum Tanner encoder

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial result for [PC-90445](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90445). The question asks for linear size and logarithmic depth on the block qubits, with constant rate, linear distance and bounded checks and incidences. This work concerns the group-algebra inversion method of [Zhu, Lin, Zheng and Wang](https://arxiv.org/abs/2612.26879v1) and [Yu and Qian, #4694](https://github.com/OpenRSI-Foundation/physics-commons/issues/4694).

* [Exact subspace bound](proof.md). The earlier single-interval restriction extends to arbitrary binary subspaces with losses allowed at every round and free changes of basis. For $b$ copies and kernel dimension $m$, the minimum loss in the specified universal model is $b\sum_{k=0}^{m-z}\min\{\binom mk,\binom m{k+z}\}$ for $z$ rounds. Common input and output spaces still need $\Omega(\sqrt{m\log m})$ rounds for inverse-polynomial tails even for a specific family of powers of three-term group operators.
* [Individual inverse circuits and support](inverse.md). For each of those operators separately, adapting to its orbit gives an exact inverse adder of linear size and logarithmic depth. For the expanding tower, a product of the specified factors with abelian projected supports, sparse maps and quotient lifts requires $\Omega(\log\log g)$ factors to give the necessary column weight at group order $g$. The fast individual adders therefore do not directly yield the requested encoders.

The general circuit-size question remains open here. The dimension bound does not charge a gate per dimension or per round. The restricted decomposition result does not exclude linear-size circuits.

## Reproduction

Run `python3 -IB -Werror check.py` with Python 3.10 or later. The [finite tests](check.py) use the standard library. Compare [checked.txt](checked.txt). The tests enumerate small monomial spaces, directly expand mixed group products in the square-zero basis and check the compressed inverse on impulse and dense inputs. They do not synthesize a full quantum code or certify the analytical results. See [log](log.md) and [dated records](trace/README.md).
