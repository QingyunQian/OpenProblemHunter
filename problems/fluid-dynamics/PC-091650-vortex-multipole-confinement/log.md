# Research log for PC-91650

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The fourth-power diameter method is sensitive only to inertia. A multipole subtraction retains the lower complex moments and allows a different spacing in the moment recurrence. The third absolute moment then separates tail escape from time-averaged quadrupole anisotropy.

## Verification

For r ≥ |y| the two subtracted multipoles produce the coefficient q^(b−2−2j)−q^(b−2) in (5). The smallest b is 2m+2, enough for the remainder estimate. The convolution indices sum to n−1, so the Catalan comparison closes with a running moment bound. The tightness argument divides by the historical maximum radius only in the unbounded case. The determinant estimate uses a linear map of determinant one.

## Scope

The extra moment condition for the improved exponents is not automatic. Neither boundedness of all diameters nor an example escaping above every threshold follows.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091650/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16460)

[PC-091650, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/4582.json) · [Cao, Fan and Wang, Theorem 1.1 and Lemma 2.2](https://arxiv.org/pdf/2609.16869) · [Fan, Guo and Luo](https://arxiv.org/abs/2611.23059v1)

## Prior work on this problem

Cao, Fan and Wang obtained the quarter-power bound by a moment convolution. Fan, Guo and Luo obtained arbitrarily large finite excursions with target-dependent initial data. The proof here subtracts lower complex multipoles in a modified convolution to control the growth of an individual patch.
