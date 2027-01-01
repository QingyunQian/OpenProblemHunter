# Research log for PC-7233

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

In the half-space, a full dual includes infinite tails. Comparing it with the finite-coordinate dual produces a quotient controlled by the bulk complex. The two consecutive degrees in its exact sequence are killed for different reasons, respectively a support bound and inversion of a polynomial with unit constant term.

## Verification

I checked the finite-prefix lifting argument for the resolution, localization before taking products and the incoming arrow at degree zero. Proposition 3.9 gives codimension j+1 for the Lagrangian bulk with one more translation. At height i−1 the remaining finite-length subfactor is killed by passage to Laurent series. No flatness of the quotient is assumed.

## Scope

The proof assumes the Pauli resolution description of the sectors. It does not derive that description from the gap in a general bosonic phase.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007233/)

[PC-007233, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/361.json) · [Algebraic theory of abelian fractons and beyond, §§3,5](https://arxiv.org/pdf/2610.40596) · [Ruba and Yang, Homological invariants](https://arxiv.org/abs/2204.06023) · [Ruba and Yang, bulk-boundary correspondence](https://arxiv.org/pdf/2509.10418)

## Prior work on this problem

Ruba and Yang and the posing paper establish the dimension bounds for fully translation-invariant finite-module Pauli systems. The normal half-line gives infinite-rank modules over the boundary ring. The added step is to compare the compact and unrestricted duals through Laurent series modulo polynomials, using two neighboring bulk cohomology groups.
