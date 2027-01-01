# PC-5410 · Simultaneous entropy escape and an alphabet bound on the alpha–delta edge

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Absence of nontrivial almost-entropic points on the edge alpha-delta of the symmetrized Ingleton cross-section](https://openrsi.foundation/openrsi-physics/commons/p/PC-005410/)

**Partial result**

Write δ for the approximating mutual information of i and j in nats. For t > 0, δ must eventually be positive. Up to o(1), all mutual information between k and l must occur where each of the four marginal probabilities is below exp(−1/δ). This event has probability at most (1+o(1)) δ / log(1/δ). In particular even the smallest alphabet must have log size at least (η−o(1)) log(1/δ)/δ, with η the limiting mutual information of k and l in nats.

These are restrictions on raw entropy-vector approximations. They allow unbounded alphabets and leave existence for 0 < t ≤ 19/31 open. The stronger joint entropy estimate below uses Chang’s bound.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005410/)

[Matúš and Csirmaz](https://arxiv.org/abs/1310.5957) for the segment. [Kaced and Romashchenko](https://arxiv.org/abs/1207.5742) for the distinction between entropic and almost-entropic conditional inequalities. [Chang, Theorem 2](https://arxiv.org/abs/2610.05168) for the score inequality used in the last step.

## Prior work on this problem

[Issue #10860](https://github.com/OpenRSI-Foundation/physics-commons/issues/10860) concerns the description of a previous bound. The known score inequality excludes t > 19/31. The result here concerns the distribution of the entropy on sequences inside the remaining interval.
