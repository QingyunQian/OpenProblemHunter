# PC-2968 · Optimal coupled truncation ranks for plane waves and the Bargmann–Fock field

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Covariance-kernel characterization of finite-dimensional C^k approximation dimensions for Gaussian reproducing kernel Hilbert spaces](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2968)

**Full solution**. Sharp growth up to multiplicative constants for each fixed derivative order and fixed expected supremum tolerance, directly from spectral measures of the kernels.

The least deterministic rank is $`\Theta(R)`$ for the random plane wave and $`\Theta(R^2\log\log R)`$ for Bargmann–Fock. The lower bound uses a small net of residual evaluation vectors to convert expected uniform accuracy into a trace obstruction. No prescribed basis is required.

The constants may depend on k and the fixed tolerance. These are order estimates, with the same isonormal process in the two fields. I make no claim of sharp leading constants or uniformity as the tolerance tends to zero.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
