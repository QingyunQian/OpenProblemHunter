# Research log for PC-13134

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I treated the pressure path and the short measurement window as two separate sources of nonidentification. The matched-volume interval test reports what remains identifiable.

## Verification

Checked the inverse-volume transformation at the equilibrium anchor, the pressure interpolation weights, elimination of nonnegative barriers and the exact two-jump error amplification.

## Scope

No molecular liquid was measured here. A quantitative prefactor requires an independently justified structural clock, pressure control, fast temperature equilibration and volume calibration. The intercept is a microscopic attempt time only under the frozen-barrier model.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013134/)

- [Local barriers and cooperative relaxation](https://doi.org/10.1073/pnas.2400611121)
- [Glass-transition tests](https://doi.org/10.1063/5.0358961)
