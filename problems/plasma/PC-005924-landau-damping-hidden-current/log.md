# Research log for PC-5924

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the two existing regimes in #382 and #953 with the time-dependent marginal. The proof separately checks the local moment history, the nonzero asymptotic tag current and the detector-level identifiability after smoothing.

## Verification

I checked that the change to logarithmic perpendicular energy preserves passive transport and that all integer powers of perpendicular energy annihilate the periodic odd tag. Only the common marginal requires nonlinear damping. The signed current uses the causal kernel tG(t) with norm less than one, giving the strictly positive response. I checked the displacement bound used in passing to a fixed Gaussian detector and the reflection argument for equal entropies.

## Scope

The problem explicitly asks for a specified regime and coarse-graining. This is collisionless phase mixing in an exact electrostatic symmetry sector, without weak collisions or transverse fluctuations. Simultaneous equality of all moments uses a moment-indeterminate perpendicular distribution. I exclude unique entropy prediction from the listed common data in this regime.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005924/)

[Official PC-005924](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/296.json) · [Damböck #382](https://github.com/OpenRSI-Foundation/physics-commons/issues/382) · [Titov #953](https://github.com/OpenRSI-Foundation/physics-commons/issues/953) · [Grenier, Nguyen and Rodnianski, Theorem 1.1, §4.4](https://arxiv.org/pdf/2004.05979) · [Durrett, lognormal moment example](https://sites.math.duke.edu/~rtd/PTE/PTE5_011119.pdf#page=148) · [Helander on magnetic-moment constraints](https://arxiv.org/abs/1706.05219) · [Heyde on lognormal moment indeterminacy](https://academic.oup.com/jrsssb/article/25/2/392/7035281)

## Prior work on this problem

Damböck (#382) classifies measures after integrable damping and Titov (#953) matches any prescribed finite set of moment orders in a stationary trapping wave. Here a common time-dependent field near a Penrose-stable Maxwellian produces the separation from zero, with all polynomial orders matched simultaneously. I use the nonlinear damping estimates of Grenier, Nguyen and Rodnianski and the classical lognormal moment ambiguity.

## Revision · 2027-01-01 06:01:41 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17708#issuecomment-8273037740)

Restricted the result to the stated lognormal-tag slab and made explicit that the generic entropy-selection question is unresolved.

Small-amplitude collisionless gyrotropic electrostatic slab near a Maxwellian, with lognormal perpendicular-energy tags. The entropy of strongly mixed turbulent relaxation remains open.
