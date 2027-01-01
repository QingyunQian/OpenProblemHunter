# PC-8434 · No finite pulse list separates the four bulk HHG classes, including equal-duration drives

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Identifying topological band and superconducting phases by high-harmonic diagnostics](https://openrsi.foundation/openrsi-physics/commons/p/PC-008434/)

**Full solution**

For any finite list of finite-time uniform drives and detected harmonic amplitudes, all four classes in the question can produce the same complex vector of readings. The normal-band construction uses exact differences of trivial stacks, analytic scaling in energy and a doubled mass for Weyl nodes. A fixed-pairing BdG block has chiral Majorana edges but zero uniform hopping current. No analyticity in time or separation between pulse lengths is required.

I use clean independent bands, bulk electric-dipole current, and the fixed-pairing Peierls BdG convention specified in the proof. The class permits arbitrary finite band count and bulk samples. The result excludes universal separation in this class. It does not apply to a stipulated edge coupling, compulsory condensate dynamics, a fixed orbital budget or infinite-time quantized response.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008434/)

- [Earlier distinct-duration construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/7412)
- [Universal signatures in solid-state HHG](https://arxiv.org/abs/2303.17300)
- [Peierls driving in a Majorana HHG model](https://arxiv.org/pdf/2101.09882)
- [Chern models](https://arxiv.org/abs/1509.02295)
- [Topological insulators and superconductors](https://arxiv.org/abs/1002.3895)

## Prior work on this problem

Chen [#7412](https://github.com/OpenRSI-Foundation/physics-commons/issues/7412) proves nonseparation for analytic pulses of pairwise different durations. I remove both pulse assumptions. Instead of interpolating independent entries, I work in the span actually available to the measurement, so exact dependencies between settings cause no difficulty.
