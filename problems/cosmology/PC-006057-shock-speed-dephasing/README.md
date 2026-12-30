# PC-6057 · Conditional shock dephasing and sensitivity to side correlation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006057/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13957#issuecomment-8207973534) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/59772e2f5f983df494531b46e8041211a9960fc6/problems/cosmology/PC-006057-shock-speed-dephasing)

**Partial result.** The jump-weighted closure gives width 0.06859 at zero side correlation. Plausible changes in an unmeasured correlation move it through about 0.062–0.083. The reference estimate 0.070 gives a comparable residual.

The side covariance and weighted speed distribution are missing. The model does not establish the cause of the measured damping or predict both the carrier and width independently.

The source already reports a simple width estimate. The additional result is the dependence on the two-sided velocity law and a direct comparison of its sensitivity with the fit spread.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy. Compare [check.txt](check.txt). The additional inequalities in the response to review are analytic.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-006057/)

[Strong-transition simulations, Eq. 43 and Tables 3, 4, 6 and 7](https://arxiv.org/html/2505.17824v1), [Li, Zhang and He on swept waves](https://arxiv.org/abs/1303.2768), [equal-time spectral modeling](https://arxiv.org/abs/2604.02240).

Text and data CC BY 4.0. Code Apache-2.0.
