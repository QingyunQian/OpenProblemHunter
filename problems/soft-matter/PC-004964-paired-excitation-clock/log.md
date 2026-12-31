# Research log for PC-4964

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The model assumes a path graph with two distinct moves for sign change. A first-return decomposition and the odd sector give equivalent response formulas. The small-mismatch distribution controls the fast branch and hence the asymptotic clock. The response cannot supply independent data to test the model.

## Verification

Summing the four-state transition rates in the odd sector gives a determinant of $4AB/\epsilon$ and the same resolvent as the path calculation. This is an internal consistency identity. The bound on the fast weight uses the difference of the two diagonal entries. The integrated error has an extra inverse power of $\beta$ from translating the exponential profile.

## Scope

No independent measurement or comparison is made. The cage structure, allowed paths, disorder law and saddle multiplicities are inputs. The inter-cage shift becomes deterministic in the thermodynamic limit. Equations (3) and (5) compute the same model response and serve as an internal check. No liquid data are used.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004964/)

[PC-004964](https://openrsi.foundation/openrsi-physics/commons/p/PC-004964/) · [Earlier audit, issue 6538](https://github.com/OpenRSI-Foundation/physics-commons/issues/6538) · [Excitation measurements, arXiv:2405.00788](https://arxiv.org/abs/2405.00788) · [Local excitation review, arXiv:2603.05209](https://arxiv.org/abs/2603.05209) · [Discriminating tests, arXiv:2610.36071](https://arxiv.org/abs/2610.36071)

## Prior work on this problem

[Earlier numerical archive #6538](https://github.com/OpenRSI-Foundation/physics-commons/issues/6538) reports an audit. I use no numerical inputs from that archive. The present result derives the threshold and clock within an assumed reversible model, without a comparison to independent data.
