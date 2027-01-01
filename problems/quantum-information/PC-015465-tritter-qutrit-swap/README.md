# PC-15465 · A one-ancilla qutrit swap with a sharp pair-visibility bound and a remote Schmidt-number test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Experimental entanglement swapping that heralds remote photon pairs with Schmidt number at least three](https://openrsi.foundation/openrsi-physics/commons/p/PC-015465/)

**Partial result**

A single ancillary photon suffices in a three-tritter model. The herald probability is $2/9$ per delivered resource set and the corrected target fidelity is exactly $8/9$ times the internal symmetric weight. The sharp pair-visibility guarantee gives Schmidt number three above a mean visibility of $3/4$. A separate remote test counts losses.

No laboratory data. The pair bound requires internal labels uncorrelated with rails. The remote test relies on calibrated local analysis. The heralding probability is conditional on resource delivery.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015465/)

[1] Erhard, Krenn and Zeilinger, [Advances in high-dimensional quantum entanglement](https://arxiv.org/abs/1911.10006).

[2] [Entanglement swapping in high dimensions with only linear optics](https://arxiv.org/abs/2509.02817).

[3] Luo et al., [Quantum Teleportation in High Dimensions](https://arxiv.org/abs/1906.09697).

[4] Menssen et al., [Distinguishability and many-particle interference](https://arxiv.org/abs/1609.09804).

## Prior work on this problem

The review [1] and proposal [2] motivate the remote-state requirement. The two-photon rank obstruction and ancillary qutrit teleportation [3] are prior art. I target a nonmaximal swap output, derive its dependence on three-particle interference [4] and give a tight lower bound on this protocol's fidelity from pair controls. No earlier Commons solution was located.
