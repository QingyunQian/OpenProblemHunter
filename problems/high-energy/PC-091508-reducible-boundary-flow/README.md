# PC-91508 · A negative AdS₄ free-energy difference with a reducible UV boundary

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is the renormalized free energy in AdS₄ nonincreasing along boundary flows at fixed bulk theory?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091508/)

**Full solution**

The stated hypotheses permit a reducible local boundary condition. Two conformal scalars with an exchange-symmetric two-sector UV boundary, a positive Robin perturbation and a relevant sector splitting give $\Delta F=\zeta(3)/(8\pi^2)-\log 2<0$. The splitting is coupled to a local central projector distinguishable by bulk correlators.

This answers the universal question as written. The UV boundary has more than one dimension-zero operator and its symmetric state fails cluster decomposition. If a unique boundary vacuum or an elementary boundary is separately required, the sign in that narrower class remains open.

## Reproduction

From submission/ run `python verify.py` with mpmath installed. It checks connected-label counting, the scalar spectral multiplicities, the determinant normalization and the sign. The construction and its scope are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091508/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14687)

* [Bason et al., F-theorem for Quantum Field Theories in Anti-de Sitter Space](https://arxiv.org/pdf/2512.18392), Eqs. (1)–(3) for the observable and sign.
* [D. Gaiotto, arXiv:1403.8052](https://arxiv.org/pdf/1403.8052), §3 for the hemisphere scalar normalization.
* [Minimal model boundary flows and c=1 CFT](https://www.sciencedirect.com/science/article/abs/pii/S0550321301002425) and [E. Sharpe, Topological operators, noninvertible symmetries and decomposition](https://arxiv.org/abs/2108.13423) for the lower-dimensional precedents of boundary superpositions and local projectors. The four-dimensional example below uses a direct construction.
