# Research log for PC-3127

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The first criterion concerned a potential close to a line on one rescaled time slice. Analytic rigidity strengthens this to a second singular value test and an exclusion of concentration near any rectifiable curve of bounded scaled length. The proof uses compactness of the limiting curve family and the ancient-flow limit.

## Verification

The rescaling sends viscosity to one, the record to a nonvanishing value and the projected smooth force to zero. In the rank-one argument differentiating the entire line identity in the fixed direction gamma double prime at the given point yields a contradiction unless the second direction is tangent. Symmetry propagates forward by uniqueness and backward by time analyticity only after extending the limiting solution past zero. The planar Liouville result allows a time-dependent spatial constant. The remaining heat and potential bounds force zero.

## Scope

Constants are nonconstructive and can depend on the volume fraction, scaled ball, lag range and potential bound. The argument allows the center, time and curve to vary along the sequence. It does not infer a rank defect from boundedness alone.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003127/)

[PC-003127, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/156.json) · [Bouzekri, Corollary 2](https://arxiv.org/pdf/2611.31565) · [Koch, Nadirashvili, Seregin and Šverák, Lemma 4.1 and Theorem 5.1](https://arxiv.org/pdf/0709.3599) · [Dong and Zhang, Theorem 3.1](https://arxiv.org/pdf/1907.01687)

## Prior work on this problem

Bouzekri gives a small BMO condition. The ancient-flow compactness and planar Liouville framework of Koch, Nadirashvili, Seregin and Šverák and the time analyticity theorem of Dong and Zhang are used here. The extra step is rigidity of analytic divergence-free rank-one potentials, yielding a local single-slice obstruction. No matching submission was found.
