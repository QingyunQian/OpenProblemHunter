# PC-3619 · Finite-noise detection with interfering poles and an absorption-limited Maxwell certificate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Fundamental lower bounds and quasinormal-mode theory for resonant photonic sensor limits of detection](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3619)

**Full solution**. Fixed unit-power illumination and one normalized transmission or reflection channel with an intensity-averaging passband. I treat reciprocal passive devices and a prescribed dielectric perturbation in a lossy region, also a separated lossless sensing region.

The detection threshold is a finite root test on the coherent sum including its background, with a truncation error bracket. For an additive material perturbation on a region with loss floor $`l`$, the minimum change required is at least $`3\sigma/\int w\|\partial_p\epsilon\|_{\infty}/l`$ for every allowed geometry. A second bound uses design volume and source separation.

The bound is necessary and need not be attained. The two versions have different support hypotheses. They do not give a positive universal floor for arbitrary lossless touching interfaces or completely unrestricted shape motions. Noise is specified on the final normalized measurement.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
