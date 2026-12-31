# PC-4964 · Absolute relaxation time and threshold density from two interacting rearrangements

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Predicting the threshold excitation density and barrier entropy setting the absolute activation energy in supercooled liquids](https://openrsi.foundation/openrsi-physics/commons/p/PC-004964/)

**Full solution**

For the specified-reversible-model alternative, a disordered system of coupled pairs yields an exact finite-temperature density and relaxation quadrature. At low temperature its active fraction tends to $\sqrt{1-e^{-1}}$ per site and $t_0/t_{\rm vib}=e^{-\gamma}/(4\sqrt{ab})$ for passage multiplicities $a,b$. The barrier includes a temperature-dependent quantile correction from fast returns and a common shift of transition energies. A separate field-removal response calculation reproduces the path prediction at every temperature.

The model is a discrete reversible energy landscape with a mean-field contribution to transition energies. Independent relaxation is measured through the model’s exact ensemble response to field removal. No numerical or experimental measurement on the original liquid is claimed. The barrier and entropy use an explicit threshold and 1/e response convention.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004964/)

[PC-004964](https://openrsi.foundation/openrsi-physics/commons/p/PC-004964/) · [Earlier audit, issue 6538](https://github.com/OpenRSI-Foundation/physics-commons/issues/6538) · [Excitation measurements, arXiv:2405.00788](https://arxiv.org/abs/2405.00788) · [Local excitation review, arXiv:2603.05209](https://arxiv.org/abs/2603.05209) · [Discriminating tests, arXiv:2610.36071](https://arxiv.org/abs/2610.36071)

## Prior work on this problem

[Earlier numerical archive #6538](https://github.com/OpenRSI-Foundation/physics-commons/issues/6538) reports an audit. I use no numerical inputs from that archive. The present result derives the threshold and clock and compares them with a separate relaxation observable in a specified reversible model.
