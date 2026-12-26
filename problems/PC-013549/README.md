# PC-13549 · Quadratic power threshold for low energy near product states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13549) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For any fixed c > 0, the promise g ≥ c D d_Y² admits a QMA verifier, where g = b − a. For every fixed ν > 0, the regime g ≥ D d_Y^(2+ν) already contains a QMA(2)-complete restriction, even taking D to be the term count.

The upper bound cuts an adaptively chosen constant-degree Krylov prefix and pays only the cross energy of the tail. Two real constraints suffice to remove mixed marginal certificates. A biased first step in the history Hamiltonian gives the lower bound at all fixed powers above two.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

This locates the threshold in fixed powers of d_Y. It leaves the finer transition unresolved, including arbitrary subconstant prefactors at the quadratic scale. No separation of complexity classes is assumed.

## Sources

[Low-energy entanglement paper](https://arxiv.org/abs/2510.06796), Sections 6–7. [Harrow and Montanaro](https://arxiv.org/abs/1001.0017), Theorem 9 on amplification and two unentangled proofs. [Liu on local consistency](https://arxiv.org/abs/quant-ph/0604166).
