# Research log for PC-15888

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The starting point is the known objection to applying a full multiplicity constraint to a factorized function. Keeping the source sector complete permits a marked-cut identity with no particle interpretation for that sector. Introducing an optional completion count then makes all of its mixed moments explicit. A separate change of variables reconciles differential densities without using multiplicity.

## Verification

I compared the two physical normalization conventions with the Comment and Reply. Differentiating a marked cut counts ordered distinct tags. The inverse expansion requires a rising factorial of the additional records. In the two examples both marginal laws agree but the pair counts average to nine and eleven. The longitudinal Jacobian is ξ^(n−1), and the internal two-body measure gives M dM times the difference-fraction and azimuth measures divided by 32π³.

## Scope

The answer is a no-go for a universal physical QCD sum rule, with an exact cut identity in its place. The orphan decomposition is conditional on an additive convention for source records. Neither that count nor its mixed moments are postulated to be separately measurable hadron observables. The one-record example is an illustration, not a prediction of QCD multiplicities.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015888/)

- [PC-015888 and its prior scope in expert shard 794](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/794.json).
- [Collins and Rogers](https://arxiv.org/pdf/2309.03346), especially the two source-sector examples in Figs. 2–3, and the [factorization discussion](https://arxiv.org/pdf/2412.12282) for the objections to a full multiplicity sum.
- [Comment, Eqs. (1)–(3)](https://arxiv.org/pdf/2502.15817) and [Reply, Sec. II](https://arxiv.org/pdf/2602.09211) for the competing prefactors, parton and hadron variables and internal phase space.

## Prior work on this problem

The published factorization discussion already rejects a naive multiplicity normalization, and Collins and Rogers identify the Wilson-line sector. The result here gives the full ordered factorial correction hierarchy, a non-identifiability example even at fixed total distribution, the fixed-parent phase-space conversion and an endpoint ambiguity argument. No matching PC-15888 solution was located.
