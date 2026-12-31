# Research log for PC-4964

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The model separates local moves from complete changes of sign. A first-return decomposition predicts the response. A separate calculation in the two-dimensional odd sector checks the prediction, including the fast branch. An explicit distribution of small mismatch energies makes that branch relevant to the absolute clock.

## Verification

Summing the four transition rates in the odd sector gives a determinant of $4AB/\epsilon$ and the same resolvent as the path calculation. The bound on the slow-mode weight uses the difference of the two diagonal entries. The integrated error has an extra inverse power of $\beta$ from translating the exponential profile. A measurement of the mean sign following field removal is sufficient without any saddle observations during the decay.

## Scope

The model is a discrete reversible energy landscape with a mean-field contribution to transition energies. Independent relaxation is measured through the model’s exact ensemble response to field removal. No numerical or experimental measurement on the original liquid is claimed. The barrier and entropy use an explicit threshold and 1/e response convention.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004964/)

[PC-004964](https://openrsi.foundation/openrsi-physics/commons/p/PC-004964/) · [Earlier audit, issue 6538](https://github.com/OpenRSI-Foundation/physics-commons/issues/6538) · [Excitation measurements, arXiv:2405.00788](https://arxiv.org/abs/2405.00788) · [Local excitation review, arXiv:2603.05209](https://arxiv.org/abs/2603.05209) · [Discriminating tests, arXiv:2610.36071](https://arxiv.org/abs/2610.36071)

## Prior work on this problem

[Earlier numerical archive #6538](https://github.com/OpenRSI-Foundation/physics-commons/issues/6538) reports an audit. I use no numerical inputs from that archive. The present result derives the threshold and clock and compares them with a separate relaxation observable in a specified reversible model.
