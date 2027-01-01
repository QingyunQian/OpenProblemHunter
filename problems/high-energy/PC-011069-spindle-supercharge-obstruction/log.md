# Research log for PC-11069

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The obstruction was stated for a specified ultraviolet boost algebra. The anti-twist and twist fluxes were compared on each internal chirality, then the separate chart characters were checked against global winding.

## Verification

Tensoring the two spin lines with the specified half-flux cancels one weight at each pole and leaves O(−n) and O(m). Converting the homogeneous weights to tangent units gives −1 and +1 at the obstructed charts. Each winding pair has the claimed rational degree, including n=1. The proof needs a definite boost weight and a homogeneous transport equation on the covering charts.

## Scope

A nonchiral internal spinor on the supergravity solution is consistent with this obstruction. Singular defects, nontrivial transformations on the supercharges, a deformed algebra, or emergent IR supersymmetry are outside the proof. I do not identify the full theory dual to type IIB.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011069/)

- [Official problem PC-011069](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/553.json), [D3 branes wrapped on a spindle](https://arxiv.org/abs/2011.10579).
- [Ferrero et al., twist and anti-twist](https://inspirehep.net/files/a930f466d46c8d70651b1f4ebe59ac89), [Orbifold Indices in Four Dimensions](https://arxiv.org/abs/2403.12318).
- [Dumitrescu, Festuccia and Seiberg, rigid equations](https://arxiv.org/abs/1205.1115), [curved-space supersymmetry review](https://arxiv.org/abs/1608.02957).

## Prior work on this problem

The twist/anti-twist classification concerns charged spinors on the internal surface, and the orbifold-index literature leaves a four-dimensional anti-twist background open. I impose a two-dimensional Poincaré algebra in the UV, derive the obstruction from its boost representation and the bulk rigid equation, and evaluate the separate pole charges for the D3 case. No previous PC-11069 solution appeared in the all-state issue search.
