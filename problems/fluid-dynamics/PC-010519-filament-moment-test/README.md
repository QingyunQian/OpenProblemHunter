# A single-separation constraint on a common filament explanation of saturation

PC-10519 · [Vortex-filament origin of transverse and tracer exponent saturation](https://openrsi.foundation/openrsi-physics/commons/p/PC-010519/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For each fixed 1<p<∞ the longitudinal and transverse Lᵖ increments averaged over directions control each other at exactly the same separation with flow-independent constants. Thus asymptotically different fixed-order powers are impossible. A pressure-inclusive trajectory estimate and an explicit circular filament calculation show how a common plateau of two can occur, and a further longitudinal signature it requires.

This constrains possible limiting laws. It does not identify which events dominate the DNS, nor is the filament ensemble asserted to solve forced Navier–Stokes. The constants depend on moment order.

Test whether thin filaments can give a transverse and tracer plateau without a longitudinal counterpart, and determine the tracer scaling forced or allowed by spatial moment bounds.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The high-frequency inversion uses interpolation at fixed p only. The pressure shell sum converges strictly for p>2. The circular example computes an actual tracer increment instead of substituting a turnover time into a spatial exponent.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-10519](https://openrsi.foundation/openrsi-physics/commons/p/PC-010519/)

- [DNS saturation measurements](https://arxiv.org/pdf/2307.04846)
- [Related fractional Korn estimates](https://arxiv.org/abs/2011.12407)
- [Drivas, Hölder regularity of the Lagrangian velocity](https://www.math.stonybrook.edu/~tdrivas/notes/time-reg.pdf)
