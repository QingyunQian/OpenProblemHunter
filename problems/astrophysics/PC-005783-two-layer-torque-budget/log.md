# Research log for PC-5783

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I integrated the separate layer budgets with a loaded outer surface and a signed interface torque. A scale-free test makes the distinction between stress and its derivative explicit.

## Verification

Checked the signed slope flux, cancellation of advected angular momentum, both scale-free normalizations, and the example with zero disk mass current but nonzero disk driving fraction.

## Scope

The results concern the specified averaged closure. Its transport coefficients and field inclinations require independent calibration. They are not claimed to follow universally from disk thickness and net flux. This is a Newtonian wind model with no relativistic spine.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005783/)

- [Transport question](https://arxiv.org/abs/2009.08057)
- [Coronal structure](https://arxiv.org/abs/2304.06067)
- [Zhu and Stone, net vertical flux](https://arxiv.org/abs/1701.04627)

## Revision · 2027-01-01 06:00:51 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17752#issuecomment-8273213710)

Separated the five prescribed parameters from the fluxes inferred by conservation and narrowed the claim to the conditional two-layer budget.

Conditional angular-momentum and mass budgets in an assumed steady Newtonian two-layer closure. Predicting the closure from disk data remains open.
