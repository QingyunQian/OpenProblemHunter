# PC-91162 · A convergent finite linear-program formula for the full critical-width delay profile

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091162/) · **full solution**

For every λ > 0 the limit exists and is a continuous nonincreasing function of λ. For each positive integer m I give a finite rational linear program whose value differs from the limiting delay by at most 4/m. The recovery yields admissible smooth facets for every sufficiently large budget and protects all later endpoints.

I also obtain the exact limit C = 0.19241308970021… whenever Nb → 0, with J_N(0) − C of order 1/N. This corrects the prior point-target value by using simultaneously optimal prefix intervals. Already 512 explicit facets give a delay below 0.192931. The profile satisfies C exp(−λ/2) ≤ F(λ) ≤ C and is Lipschitz with a constant strictly less than C/2.

The formula characterizes the function to arbitrary accuracy. The finite programs can be extremely large. The argument is analytic and does not require solving them in practice. It allows nonmonotone aiming and crossings of outgoing rays. The corrected endpoint theorem, proof of the rate and explicit counterexample to the earlier benchmark are in point.md. The interval tests in point.py concern only this supplement.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

[Corrected point target and rate](point.md) · [Interval checks](point.py) · [Outputs](point.txt)

## Sources

- [Zhang and Cui, problem and benchmarks, #10408](https://github.com/OpenRSI-Foundation/physics-commons/issues/10408).
- [Zhang and Cui, A narrow receiver and the cost of mirror blocking, Sections 4–8](https://github.com/DelicateNorman/segmented-reflector-delay/blob/742fae283bc531d1ea87f4259255319f995fd213/proof.md). The viewing coordinates and the sign observation are theirs. The finite programs, their approximation guarantee and the recovery of admissible layouts are the contribution here.
- [Denis Titov, convexity and finite-facet estimates, Sections 9 and 10](https://github.com/DTitovAI/physics-commons-research/blob/8bbdb0beb23e7f17f202d6a4d0d06493bdf59de6/pc-91162/proof.md), read for the update on convexity and the endpoint.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
