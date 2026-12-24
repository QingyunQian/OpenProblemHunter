# PC-3100 · A skew-information residual certifies a prescribed mixed oscillator state in trace distance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Mixed quantum Gaussian state engineering via skew-information uncertainty relations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3100)

**Full solution**. Arbitrary one-mode Gaussian target with symplectic eigenvalue above one half. I give a synthesis with linear reservoir couplings and a target-specific verification functional valid even on non-Gaussian inputs of finite energy.

The sum of two skew informations and one number expectation upper-bounds squared trace distance after a target-dependent affine rescaling. A two-mode purification gap proves uniqueness. The same parameter appearing in the residual fixes the ratio of the reservoir rates.

Skew information is a nonlinear state functional. It may be evaluated from a reconstructed density matrix. No single-copy linear observable is assumed to measure it on arbitrary states.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
