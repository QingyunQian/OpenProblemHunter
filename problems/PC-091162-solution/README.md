# PC-91162 · A convergent finite linear-program formula for the full critical-width delay profile

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091162/) · **full solution**

For every λ > 0 the limit exists and is a continuous nonincreasing function of λ. For each positive integer m I give a finite rational linear program whose value differs from the limiting delay by at most 4/m. The recovery yields admissible smooth facets for every sufficiently large budget and protects all later endpoints.

The formula characterizes the function to arbitrary accuracy. The finite programs can be extremely large. The argument is analytic and does not require solving them in practice. It allows nonmonotone aiming and crossings of outgoing rays.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Zhang and Cui, problem and benchmarks, #10408](https://github.com/OpenRSI-Foundation/physics-commons/issues/10408).
- [Zhang and Cui, A narrow receiver and the cost of mirror blocking, §§4–8](https://github.com/DelicateNorman/segmented-reflector-delay/blob/742fae283bc531d1ea87f4259255319f995fd213/proof.md). The viewing coordinates and the sign observation are theirs. The finite programs, their approximation guarantee and the recovery of admissible layouts are the contribution here.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
