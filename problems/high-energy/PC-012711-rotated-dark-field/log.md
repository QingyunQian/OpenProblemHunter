# Research log for PC-12711

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I separated the absolute overlap requirement from the angle-dependent polarization measurement and added tests of the common-mode assumption.

## Verification

Checked the signs of both projections, the factor four in the absolute scale, Poisson background counting and the singular limits of a gray detector and a fully incoherent beam.

## Scope

This proposal does not constitute a detection. It requires polarization rotation before the unknown analyzer response, adequate dynamic range and control of pump-correlated backgrounds. The reported XFEL null result cannot supply the two measured yields.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012711/)

- [Dark-field proposal and estimates](https://arxiv.org/abs/2207.09866)
- [Experimental dark-field search](https://arxiv.org/abs/2610.39867)

## Revision · 2027-01-01 06:10:52 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17735#issuecomment-8273197143)

Separated readout identities from a field-coherence test, required calibrated axes and no uncorrected mixing, and checked the 52,441 pump-off shots against the data description.

Identifiability, calibration, precision and falsification tests for a proposed variant of the two-channel measurement.
