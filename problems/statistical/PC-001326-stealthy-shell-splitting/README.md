# PC-1326 · An exact shell algorithm and a transverse splitting transition for stealthy tori

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Connectivity of the stealthy hyperuniform ground-state set as constraints increase](https://openrsi.foundation/openrsi-physics/commons/p/PC-001326/)

**Full solution**

For any finite box I give a terminating construction of the component maps at all feasible shells. In a rectangular family N=4m the last connected transverse space splits in one shell into 2m−1 distinct unlabelled components. These then disappear in pairs down to one. The same split persists in every d≥2.

Finite N. The general construction takes the actual reciprocal shells as input. It need not be computationally cheap and implies no universal thermodynamic critical χ.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001326/)

- [Stealthy interaction setting](https://arxiv.org/abs/1503.06436)
- [Stacked-slider ground states](https://arxiv.org/abs/1508.04728)
- [Nearest stealthy configurations](https://arxiv.org/abs/2609.22365)

## Prior work on this problem

[The circle result in #10232](https://github.com/OpenRSI-Foundation/physics-commons/issues/10232) treats d=1. I handle arbitrary shell lists and give a higher-dimensional unlabelled split, including a path construction at the immediately preceding shell.
