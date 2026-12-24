# PC-3745 · Continuing a finite-wavevector instability with a source and a correlation ratio

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Encoding of algebraic quasi-long-range order as intermediate-scale precondensation in the functional renormalization group](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3745)

**Full solution**. Continuation and infrared diagnostic for a stable Euclidean order-field theory with a real positive measure. I separate the diagnostic from a claim about the state of dense QCD.

A source and a regulator covering the soft momenta give an exact finite-volume continuation. A ratio of demodulated correlations distinguishes two explicit infrared completions with identical local amplitude, one algebraic and one exponentially cut off. I obtain the longitudinal and transverse Landau–Peierls exponents and a shell test for running elastic constants.

The finite-volume existence argument assumes a stable ultraviolet regularization with all required exponential moments and no sign problem. The elasticity evaluation is conditional on its infrared description. Defect statistics or a physical QCD phase diagram require further input.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
