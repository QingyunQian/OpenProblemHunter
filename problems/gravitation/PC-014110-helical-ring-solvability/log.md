# Research log for PC-14110

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

First vary the occupancy of the rotation planes without changing the orbit length. This kills the leading shape gradient and any leading effect of correcting the common speed. Compare the bending and normal-rotation coefficients before deciding whether a distinct-weight orbit can persist.

## Verification

Checked that the leading term is independent of weights at fixed L even off balance. In the projected normal block the squared rotation rate loses exactly |Jt|². The fixed-temperature Myers–Perry expansion gives a relative mass correction −z and the balanced boost contributes 1/n. The even powers of the two logarithm series cancel identically and the odd coefficients are positive. The test is conditional on the stated effective action and derivative control.

## Scope

This is an effective-theory obstruction, conditional on a local second-order stationary expansion and the specified spin prescription. It leaves D = 5,6, singular thin limits, other horizon topologies and the full exact existence question open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014110/)

- [PC-14110](https://openrsi.foundation/openrsi-physics/commons/p/PC-014110/) and [Emparan et al., New Horizons for Black Holes and Branes](https://arxiv.org/abs/0912.2352), §3 for the leading orbit construction and minimal symmetry proposal.
- [Armas et al., The Young Modulus of Black Strings and the Fine Structure of Blackfolds](https://arxiv.org/abs/1110.4835) for elastic response. [Armas and Harmark](https://arxiv.org/abs/1406.7813v2), §§3, 4.1 and especially (4.4)–(4.6), for stationary rotation couplings and the magnitude of the balanced bending coefficient. Their black tori have different embedding data from a single multiply winding orbit.
- [Myers–Perry thermodynamic formulas](https://arxiv.org/abs/1206.2015), §3, for the local small-spin expansion.
