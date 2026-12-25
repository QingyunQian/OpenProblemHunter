# PC-5274 · Auger filling of screening regions reproduces the two-stage to monotone splitting crossover

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Quantitative rate-equation model of non-monotonic picosecond-to-nanosecond Rabi-splitting dynamics in Cu2O Rydberg polaritons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5274)

**Partial result**. A quantitative kinetic realization with two-body conversion, finite screening capacity, density-dependent escape from the probe and a transmission model. The effective rates still need independent microscopic determination.

At pump fluences 100, 450 and 1000 in the paper's units, the normalized coupling at 40 ps is 0.923, 0.467 and 0.459. The low-fluence delayed minimum is approximately 0.815 at 211 ps. The latter two traces recover monotonically over the resolved post-pulse window with endpoint time constants 1.16 and 1.83 ns. Removing density-dependent conversion and escape gives a spurious second minimum at 450.

This is a calibrated effective model. The time constants help set the lifetime law and are not held-out predictions. In particular the law for the overlap time is phenomenological. The fit addresses the features and approximate scales, not every spectral point or the unique origin of the long lifetime.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
