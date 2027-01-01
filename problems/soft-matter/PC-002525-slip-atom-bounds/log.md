# Research log for PC-2525

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the near-wall measurement conventions and treated the wall drop as a separate atom. The moment feasibility proof gives constructive endpoints. The matched-stress comparison separates kinematic ambiguity from a change in the bulk material response.

## Verification

The trial with equal material weights gave a first moment of 3/5 and failed the data check. The corrected lower witness has masses 1/5, 1/5 and 3/5 at 1, 1/4 and 3/4. This gives 7/10 and 11/20, exactly the moments of the upper witness. I checked the zero denominator, the sign of the localization inequality and the matched-history condition.

## Scope

This is an identifiability and yielding criterion for startup increments in planar shear. It requires calibrated material displacements, recoverable strain and an explicit interface convention. It does not report a new gel experiment.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002525/)

- [Review of yielding and wall effects](https://arxiv.org/abs/2312.14278)
- [Near-surface microgel measurements and tracer limitations](https://arxiv.org/pdf/2609.03540)
- [Flow profiles and extrapolated wall slip](https://link.springer.com/article/10.1007/s00397-024-01479-3)

## Prior work on this problem

The cited experiments resolve apparent slip, wall lubrication and flow heterogeneity. The new result identifies the entire interval of slip fractions compatible with three calibrated profiles and propagates the ambiguity into a bulk-yield test. I found no prior solution under this number.

## Revision · 2027-01-01 06:11:53 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17725#issuecomment-8273046408)

Replaced point-identification language with conditional bounds, listed the independent calibrations and distinguished the cooperative equation from the assumed wall and onset laws.

Partial identification given an independently calibrated exclusion distance or strain cap. The wall constitutive law and centre onset threshold are hypotheses.
