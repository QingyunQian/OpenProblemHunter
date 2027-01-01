# Research log for PC-11012

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the stress definitions to the Breit matrix element, checked the common and relative error budgets separately, and reviewed what the helium measurement alone can constrain.

## Verification

I checked the recoil derivative with t=−Q² and both integrations by parts. The Q-weighted integral of the conformal perturbation reduces to the sum of two beta functions, so its prescribed shift survives even while the low-momentum error vanishes. The shear error uses the smallest permitted absolute denominator.

## Scope

A design and obstruction, without an experimental precision claim. The instability is over analytic form factors with unconstrained tail constants, not a claim that each deformation comes from a physical nucleus. A QCD-constrained model and calibrated data must still establish the required accuracy.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011012/)

- [PC-011012 in the official shard](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/550.json).
- [Nuclear radius definitions, Eqs. (26)–(30)](https://arxiv.org/pdf/2605.12023), [coherent exclusive helium DVCS](https://arxiv.org/abs/1707.03361), [review of stress form factors](https://arxiv.org/abs/1805.06596).

## Prior work on this problem

The source establishes the coordinate-space moments and predicts nuclear shell trends. Coherent nuclear DVCS has measured a spin-zero Compton form factor. My contribution is a finite-band instability construction with exact normalization for the distinct shear functional, together with error inequalities for separating all four radii. I found no previous issue solution for this question.

## Revision · 2027-01-01 06:11:54 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17701#issuecomment-8273031415)

Derived both radial moment factors from conservation, cited the two earlier formulas and separated the finite-band obstruction from that identity.

Exact reduction for a spin-zero Breit-frame extraction, finite-band instability of the shear radius and quantitative requirements for a model-controlled separation.
