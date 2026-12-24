# PC-6191 · A stress-moment criterion for the eight-thirds law and a solvable scalar cavity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of the common D ~ -M^(8/3) scaling for highly excited Q-balls and bag-model hadrons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6191)

**Full solution**. Sufficient-conditions branch, conditional on the reported large-excitation shell scaling for Q-balls. I give a separate analytic model test with an exact finite-node correction.

Extensive shear at radii comparable to the mass radius is decisive. I give two-sided tests that do not require a pointwise limiting pressure profile. For a complex massless scalar confined by vacuum pressure I find $`D/(M^2R^2)=-1/15-1/(2\pi^2 n^2)`$ in the canonical stress convention.

The Q-ball application uses the reported shell growth as input. It does not prove existence and all large-node asymptotics of the nonlinear boundary problem. The scalar comparison uses canonical stress without improvement, a massless wall of zero surface energy, and fixed positive bag pressure.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
