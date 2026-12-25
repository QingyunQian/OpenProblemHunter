# PC-3745 · A finite-volume continuation and a correlation test with running elastic constants

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Encoding of algebraic quasi-long-range order as intermediate-scale precondensation in the functional renormalization group](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3745)

**Partial result**. Conditional diagnostic for positive Euclidean weights. Deriving the long-distance phase from the flow of the effective action after a finite-wavevector instability remains open.

The covariance identity gives a regulated finite-volume continuation. The infrared completions are supplied as examples. The fixed Landau–Peierls exponents apply only in harmonic theory. In the rotationally invariant three-dimensional layered case the running exponent grows as $`(\log r)^{1/5}`$. The diagnostic then gives zero inverse length with a diverging power slope.

The finite-volume existence argument assumes a stable ultraviolet regularization with all required exponential moments and no sign problem. The elasticity evaluation is conditional on its infrared description. Defect statistics or a physical QCD phase diagram require further input.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
