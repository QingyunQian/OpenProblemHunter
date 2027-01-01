# PC-7000 · Void orientation reversal and growth bias with a fixed observed window

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Orientation selection in redshift-space void–galaxy cross-correlations](https://openrsi.foundation/openrsi-physics/commons/p/PC-007000/)

**Full solution**

Gaussian conditioning gives the selection quadrupole at every radius. It changes sign within one strictly rising underdense wall. With the finder fixed in observed coordinates, radial ratios determine the true line-of-sight distance ratio even in the fitting band. A subsequent one-factor angular fit gives a growth bias of β + 5β²/7 at β = 9/16, with zero geometric bias for this estimator and a nonzero angular residual. Including selection recovers both parameters.

The sign, amplitude and shifts refer to the stated analytic sample and estimator. The earlier perfect-fit and AP degeneracy claims are withdrawn. A simultaneous least-squares fit need not share the two-stage biases.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007000/)

- [PC-007000 in official shard 350](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/350.json), [prior submission #15065](https://github.com/OpenRSI-Foundation/physics-commons/issues/15065) and its [pinned analysis](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-007000/submission/SOLUTION.md).
- [Correa et al., redshift-space void–galaxy correlations](https://arxiv.org/abs/2107.01314), [simulation-based void inference](https://arxiv.org/abs/2407.03221) and [the precision cosmology review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13053520/) for the observational context.

## Prior work on this problem

The conditioned-field mechanism was developed in [#15065](https://github.com/OpenRSI-Foundation/physics-commons/issues/15065). The additional results here are a reversal within a strictly rising underdense interval, fixed-window identifiability and an exact projection bias for a specified estimator.
