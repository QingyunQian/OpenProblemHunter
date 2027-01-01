# Research log for PC-15465

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

A rank-three output permits a nonmaximal projection. The six path amplitudes were combined after port correction and the internal trace expressed by permutation projectors. The herald and the remote witness use separate events so that remote losses remain in the denominator.

## Verification

The correction phases leave only a common port phase. Six orthogonal remote labels and 27 port records give probability 2/9. The symmetric-minus-alternating identity cancels both three-cycles. The two-dimensional label family saturates the lower bound around the witness threshold. The equal-label effect has eigenvalues 1 and 1/4, giving 11/12 for the ideal swap and at most 3/4 for the null.

## Scope

No laboratory data. The pair bound requires internal labels uncorrelated with rails. The remote test relies on calibrated local analysis. The heralding probability is conditional on resource delivery.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015465/)

[1] Erhard, Krenn and Zeilinger, [Advances in high-dimensional quantum entanglement](https://arxiv.org/abs/1911.10006).

[2] [Entanglement swapping in high dimensions with only linear optics](https://arxiv.org/abs/2509.02817).

[3] Luo et al., [Quantum Teleportation in High Dimensions](https://arxiv.org/abs/1906.09697).

[4] Menssen et al., [Distinguishability and many-particle interference](https://arxiv.org/abs/1609.09804).

## Prior work on this problem

The review [1] and proposal [2] motivate the remote-state requirement. The two-photon rank obstruction and ancillary qutrit teleportation [3] are prior art. I target a nonmaximal swap output, derive its dependence on three-particle interference [4] and give a tight lower bound on this protocol's fidelity from pair controls. No earlier Commons solution was located.
