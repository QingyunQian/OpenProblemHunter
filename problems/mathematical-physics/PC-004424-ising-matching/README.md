# PC-4424 · Local matching layers in the Ising fusion-surface model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004424/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Using the fixed-σ sector in Inamura and Ohmori §5.2, sum occupied edge insertions with a local exclusion on each vertex and two auxiliary unit summands per face. The resulting layer is the independent-set transfer polynomial of the bond frustration graph. Alternating paths prove commutation at arbitrary periods. The third logarithmic derivative has a length-three path density with a five-site commutator witness, excluding even the span of products of plaquette symmetries. This uses decorated local fusion weights and the fixed-edge variant described by the original authors. The claim does not require a tetrahedron equation.

Run `python3 -B verify.py` using Python 3.10 or later, standard library only. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

- [Inamura and Ohmori, Fusion Surface Models](https://arxiv.org/pdf/2305.05774), especially §5.2, Eqs. (5.9)–(5.13), supplies the constrained Ising realization of the [Kitaev model](https://arxiv.org/abs/cond-mat/0506438).
- [Free fermions behind the disguise](https://cdn.amazon.science/8c/f3/c94b00034a99933d7f7ed4c6ae1f/free-fermions-behind-the-disguise.pdf) and [A unified graph-theoretic framework for free-fermion solvability](https://arxiv.org/abs/2305.15625) give the independent-set charge mechanism. The local fusion decoration and the explicit connected-derivative independence test are the steps relating that construction to [the question on constrained integrability](https://arxiv.org/abs/2605.28946).

Text and data CC BY 4.0. Code Apache-2.0.
