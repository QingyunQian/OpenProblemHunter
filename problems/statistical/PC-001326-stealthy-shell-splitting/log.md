# Research log for PC-1326

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Used one common decomposition to compare successive solution sets. Isolating the equality case of the sampling bound made it possible to show actual splitting in a single shell.

## Verification

Checked the Nyquist equality case by reciprocal-root selection, the degree bound on both sides, tied axial shells and the permutation quotient.

## Scope

Finite N. The general construction takes the actual reciprocal shells as input. It need not be computationally cheap and implies no universal thermodynamic critical χ.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001326/)

- [Stealthy interaction setting](https://arxiv.org/abs/1503.06436)
- [Stacked-slider ground states](https://arxiv.org/abs/1508.04728)
- [Nearest stealthy configurations](https://arxiv.org/abs/2609.22365)

## Prior work on this problem

[The circle result in #10232](https://github.com/OpenRSI-Foundation/physics-commons/issues/10232) treats d=1. I handle arbitrary shell lists and give a higher-dimensional unlabelled split, including a path construction at the immediately preceding shell.
