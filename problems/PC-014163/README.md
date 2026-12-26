# PC-14163 · Diamond-norm synthesis with one NP language for a hidden sparse core and a dense Frobenius tail

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14163) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Uniform synthesis is possible within polynomial Frobenius distance of any polynomially row-and-column sparse matrix. Only the bounds are supplied. No sparse support oracle, factorization, per-size table or separate NP language per size is needed.

The algorithm handles arbitrary reference entanglement and includes polynomial-rank perturbations of unknown sparse unitaries. The hidden core is handled by dyadic bins and hashing primary strings with existential certificates of heavy rows or columns.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

The general flat dense case remains open. Generator costs depend on fixed polynomial bounds.

## Sources

[Sen](https://arxiv.org/abs/2611.02370), [unitary synthesis context](https://arxiv.org/abs/2611.02819), Stockmeyer approximate counting and [Low–Chuang](https://arxiv.org/abs/1610.06546).
