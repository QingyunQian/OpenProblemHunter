# PC-5274 · Auger filling and fast escape as one possible effective description of the splitting crossover

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Quantitative rate-equation model of non-monotonic picosecond-to-nanosecond Rabi-splitting dynamics in Cu2O Rydberg polaritons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5274)

**Partial result**. Partial rate-model illustration. The density dependence of the rates is not established by these traces.

Normalized coupling at 40 ps is 0.923, 0.467 and 0.459 for fluences 100, 450 and 1000. The assumed fast escape and Auger filling are one possible description. At 450 and 1000 both $`k`$ and $`A`$ are effective fit parameters. The fixed-parameter ablation is withdrawn as support for rate growth. The review reports a comparably good fit after refitting the constant-rate model.

This is a calibrated effective model. The time constants help set the lifetime law and are not held-out predictions. In particular the law for the overlap time is phenomenological. The fit addresses the features and approximate scales, not every spectral point or the unique origin of the long lifetime.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
