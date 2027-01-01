# Research log for PC-10126

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I checked the conventions against challenge #7689, then reviewed the optimization, stationary finite-window covariance and the raw-count registration thresholds separately. The statement is restricted to model predictions.

## Verification

I differentiated the tilted two-state equation at zero and checked the activity ratio by substituting u=(1+g)z. The derivative of the cubic as a function of p changes sign in (0,1/2) only once in the unit interval for X>1. I checked both subintervals in z at their endpoints. For independently missed events the additional variance is proportional to activity, not net current.

## Scope

The two-level Markov model assumes thermal, incoherent, weak coupling throughout. Counts model sign-independent Bernoulli registration. There are no new experimental data. The detector inequalities refer to exact population statistics, without sampling errors.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010126/)

[1] Palmqvist et al., [Impact of Nonlinearities on Local Kinetic and Thermokinetic Uncertainty Relations in Bosonic Transport](https://arxiv.org/abs/2608.06303).

[2] [Physics Commons challenge and numerical orientation](https://github.com/OpenRSI-Foundation/physics-commons/issues/7689).

[3] Sundelin et al., [A quantum thermal machine surpassing the classical thermodynamic limit on precision](https://arxiv.org/abs/2609.37149).

## Prior work on this problem

Palmqvist et al. [1] develop local bounds and their possible violation in spin-boson transport. Challenge [2] already supplies numerical intervals and a coupling threshold near 0.48 for cold occupation 0.01. The canonical thermodynamic uncertainty test of Sundelin et al. [3] involves a different device and inequality. The increment here is the global feasibility theorem and the observation-window and detection-efficiency criteria.
