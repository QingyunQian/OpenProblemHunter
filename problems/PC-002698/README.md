# PC-2698 · Fixed-width evaluation budgets for the 6 by 6 brick-wall Heisenberg snake

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2698) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** At fixed size and memory width, the same prepared state costs O((3L+5)4^q G) classical arithmetic versus Θ(G/ε²) gate and site steps with random-Pauli sampling. The weaker refinement dependence holds for same-width comparisons within the published relative-error window of approximately 0.016–0.074.

Partial fixed-size result. Haghshenas et al. already proposed direct classical simulation of the circuit tensor network. Here the additions are a frontier count, a uniform variance estimate, and an explicit same-state refinement ratio. No unrestricted-width or absolute runtime advantage follows.

[Haghshenas et al., Secs. I and V and Fig. 11](https://arxiv.org/pdf/2107.01307) discuss direct classical simulation, costs, and the finite comparison. The approximate plotted range is as read in the review. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9717#issuecomment-8112492894).

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[Haghshenas et al., Fig. 11 and Table II](https://arxiv.org/abs/2107.01307), [Spiers Memorial Lecture](https://doi.org/10.1039/D4FD00141A), [unitary networks](https://arxiv.org/abs/2508.16890), [Lieb and Mattis](https://doi.org/10.1063/1.1724276).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9717#issuecomment-8112492894) · [Revised argument](proof.md)
