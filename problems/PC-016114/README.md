# PC-16114 · Deterministic simulation at polynomial smooth rank under a prefix partial-transpose bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16114) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For product inputs with mass 1−δ on R eigenvectors, the decision probability is approximable within δ+ε in time polynomial in R, inverse precision, circuit size and the maximal prefix partial-transpose trace norm at gate boundaries. Separable trajectories of the mixed state give norm one.

The proof handles full-rank tails, degeneracies and gates on distant qubits. It uses a swap witness for each heavy trajectory and nonexpansive singular-value shrinkage to prevent compounding errors.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

This is a sufficient condition. One clean qubit with a maximally mixed register has exponential smooth rank.

## Sources

[Jozsa and Linden](https://arxiv.org/abs/quant-ph/0201143), [Mansell](https://arxiv.org/abs/2611.05046), [mixed-state entanglement context](https://arxiv.org/abs/quant-ph/0611157). Matrix product contraction and the nuclear-norm proximal map are standard.
