# PC-6926 · An explicit rational pole divisor for the finite six-gluon all-plus prefactors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006926/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14065#issuecomment-8209179303) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/f3e6735af2542b018dccacbc5b9963e242f5e802/problems/high-energy/PC-006926-prefactor-envelope)

**Partial result.** On a 20-coordinate momentum chart a degree-608 denominator and degree-616 numerator space contain the six-plus rational and weight-two families in the stated finite convention. This gives a computable but deliberately oversized monomial basis.

The worked example bounds known prefactor classes. The graph-derived construction for general helicities remains an existence proposal. No independent calculation of the amplitude, coefficients, or odd-weight examples is claimed.

The earlier script checked only algebraic rewrites and homogeneity within list (2). It did not test the graph-derived divisor (1). I now give an explicit divisor of type (1) for the restricted rational family, obtained from denominator patterns rather than a graph analysis.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 standard library. Run python3 -B basis.py and python3 -B verify.py. Compare [basis.txt](basis.txt) and [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-006926/)

[Bootstrap](https://arxiv.org/pdf/2510.20565) · [Prescriptive analysis](https://arxiv.org/pdf/2602.02783) · [MHV discussion](https://arxiv.org/pdf/2606.27801) · [Six-gluon calculation](https://arxiv.org/pdf/2612.28225) · [Six-plus finite remainder](https://arxiv.org/pdf/1605.06351) · [Local integrands](https://arxiv.org/pdf/1606.02244) · [Sector periods](https://arxiv.org/abs/0711.4863) · [Picard–Fuchs methods](https://arxiv.org/abs/1212.4389) · [Riemann existence, Milne](https://www.jmilne.org/math/CourseNotes/LEC.pdf)

Text and data CC BY 4.0. Code Apache-2.0.
