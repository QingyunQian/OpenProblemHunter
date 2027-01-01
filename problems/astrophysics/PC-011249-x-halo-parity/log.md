# Research log for PC-11249

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The projected symmetry was tested against the whole broadband forward map. The wind and strain histories were then verified by the Cauchy transport law. A curved-stripe variant separates the measured reversal spacing from the directional fit.

## Verification

The curl construction removes the apparent midplane singularity from the observed volume. Reflection changes the intrinsic polarization angle by π while preserving both the intensity and Faraday phase. The reported 1.9 kpc is a half wavelength. The slab slope is half the background depth. Differentiating the shear displacement along a field line gives exactly the requested line-of-sight field.

## Scope

The answer establishes compatibility and the limits of inference from these observables. It is a test of kinematic wind and local field amplification, without a nonlinear steady dynamo claim, a fit to individual survey pixels, or a selection of the true history of a particular galaxy. The exact parity construction is edge-on and does not assume axisymmetry.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011249/)

- [Official PC-011249 record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/562.json).
- [CHANG-ES XV on NGC 4631, Figs. 5–6 and discussion](https://www.aanda.org/articles/aa/pdf/2019/12/aa35961-19.pdf), [CHANG-ES XXII](https://arxiv.org/abs/2004.14383), [Galactic Dynamos](https://arxiv.org/abs/2211.03476).
- [Computational approaches to modeling galactic dynamos](https://arxiv.org/abs/2401.04015).

## Prior work on this problem

CHANG-ES reports coherent halo structure and northern sign changes in NGC 4631. Magnetic winds and dynamos have both been modeled. The increment here is an explicit degeneracy of the entire wavelength-dependent signal under two distinct parities, with two realizable ideal-induction histories, and separation of signed column constraints from component-wise conclusions. No earlier solution was located in the issue search.

## Revision · 2027-01-01 06:22:48 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17675#issuecomment-8272514819)

Restricted the parity freedom to the sampled layers, derived the global divergence constraint and withdrew the predictive interpretation of the inverse histories.

Non-identifiability in bounded emitting layers with a freely adjusted exterior. Neither global parity ambiguity nor a predictive field-generation mechanism is established.
