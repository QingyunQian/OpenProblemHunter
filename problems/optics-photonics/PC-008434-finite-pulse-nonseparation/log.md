# Research log for PC-8434

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I reviewed the duration restriction in #7412 and tested the weaker requirement of spanning only attainable data. A gapped complement, a mass-regularized pair of Weyl models and an anomalous-bond Chern block give the three different compensation inputs.

## Verification

I checked analytic continuation in the energy scale with the initial projector fixed, relative openness inside the derivative span, and the determinant of the doubled Weyl block. In the pairing model the two auxiliary holes add 2+cos(kx)+cos(ky) to −3 and the two auxiliary electrons subtract the same quantity from 3. No off-diagonal normal hopping enters the current.

## Scope

I use clean independent bands, bulk electric-dipole current, and the fixed-pairing Peierls BdG convention specified in the proof. The class permits arbitrary finite band count and bulk samples. The result excludes universal separation in this class. It does not apply to a stipulated edge coupling, compulsory condensate dynamics, a fixed orbital budget or infinite-time quantized response.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008434/)

- [Earlier distinct-duration construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/7412)
- [Universal signatures in solid-state HHG](https://arxiv.org/abs/2303.17300)
- [Peierls driving in a Majorana HHG model](https://arxiv.org/pdf/2101.09882)
- [Chern models](https://arxiv.org/abs/1509.02295)
- [Topological insulators and superconductors](https://arxiv.org/abs/1002.3895)

## Prior work on this problem

Chen [#7412](https://github.com/OpenRSI-Foundation/physics-commons/issues/7412) proves nonseparation for analytic pulses of pairwise different durations. I remove both pulse assumptions. Instead of interpolating independent entries, I work in the span actually available to the measurement, so exact dependencies between settings cause no difficulty.
