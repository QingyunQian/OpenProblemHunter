# Research log for PC-12637

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the two loading protocols before and after exhaustion of a stored structural contribution. An independent integration checks the interval in which only one layer flows.

## Verification

Checked the inactive-set condition, the growth of the rate contrast and the separate inequalities for depletion. Repeated the integration with two step sizes.

## Scope

This is a constitutive existence example. The rate jump is a rapid continuous rise quantified by its 10–90% duration. The weak perturbation fixes a location and a candidate width, and the competition between regions determines whether the rest arrests. No universal switch, microscopic width selection or experimental calibration is claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012637/)

- [Creep and preparation motivation](https://arxiv.org/abs/2312.14278)
- [Different preparation protocol for comparison](https://arxiv.org/abs/2501.17952)

## Revision · 2027-01-01 06:39:13 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17764#issuecomment-8273395865)

Withdrew the independent-layer argument after evaluating its larger second jump. Replaced it with a convex coupled dissipation law and continuous contact loss. Derived the contrast instability, the active-set transition and permanent bulk arrest for both protocols. Compared with Moorcroft and Fielding and checked both integrations on a remote CPU.

Whole problem via the viscoelastic-model option, for a specified rested material with collective plastic dissipation.
