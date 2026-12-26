# PC-2698 · A state-for-state energy refinement bound for brick-wall Heisenberg snakes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2698) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For an open square with side L, q memory qubits and G gate and site steps, a factorized classical transfer evaluates the identical variational state in O((3L+5) 4^q G) arithmetic operations. The full-preparation random-Pauli protocol uses Θ(G/ε²) gate and site steps. The comparison includes the six- and eight-qubit widths used in the 6 by 6 data.

I give a finite-window budget ratio for any pair of accuracies, a uniform variance calculation and a fixed-size limit for three-axis grouped measurement. At bounded width the classical evaluation envelope removes the apparent power advantage over dense MPS. There is no need to match errors by independently optimizing different states.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Evaluation costs, ordinary sampling and explicitly bounded width or the stated joint scaling condition. This is an analytical comparison using published circuit widths, not a new runtime fit. It gives no unrestricted large-width conclusion or claim of smaller absolute time.

## Sources

[Haghshenas et al., Fig. 11 and Table II](https://arxiv.org/abs/2107.01307), [Spiers Memorial Lecture](https://doi.org/10.1039/D4FD00141A), [unitary networks](https://arxiv.org/abs/2508.16890), [Lieb and Mattis](https://doi.org/10.1063/1.1724276).
