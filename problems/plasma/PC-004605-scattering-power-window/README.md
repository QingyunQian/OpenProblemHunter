# A field-window obstruction for self-acceleration at gyro-rate scattering

PC-4605 · [Self-acceleration of the fluctuation dynamo in weakly collisional plasmas at asymptotic scale separation](https://openrsi.foundation/openrsi-physics/commons/p/PC-004605/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For a local Braginskii closure I bound rms-field growth by parallel heating and the fifth field moment, with no independence assumption. In the two-sided marginal ordering a fixed-flux viscous cutoff tracking the stretching rate can span at most (C/c)^(1/5) in field for explicit closure constants. Marginal stress at that cutoff also makes magnetic tension comparable to the supposed viscous stress.

Conditional obstruction to a specific acceleration mechanism. It leaves open rate selection when marginality is only one-sided, kinetic transport is nonlocal, or stretching is subdominant in the power budget.

Test the self-consistency of a faster viscous-eddy mechanism when both the marginality ordering and a gyrofrequency ceiling are imposed. Distinguish volume strain from the logarithmic rms-field growth observable.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The same integration works instantaneously before ensemble averaging if the rms field is defined spatially. The window assumes a lower bound on parallel dissipation as well as an upper bound. The general fifth-moment inequality needs no cutoff assumption.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-4605](https://openrsi.foundation/openrsi-physics/commons/p/PC-004605/)

- [Rincon, Dynamo theories, weakly collisional regime](https://arxiv.org/pdf/1903.07829)
- [Earlier kinetic and explosive-growth closures](https://arxiv.org/abs/1912.11072)
