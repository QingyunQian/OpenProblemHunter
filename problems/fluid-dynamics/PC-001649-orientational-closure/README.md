# PC-1649 · A correlation criterion for polar, nematic and joint closures

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001649/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

**Partial result.** The independent orientation power and the incremental predictive information give tests of polar and nematic closures at a chosen tolerance. A synthetic example yields the same spectrum with three different allocations of predictive power. The example covariances illustrate possible slopes. The measured spectra, concentration boundaries and gap-height boundaries remain open.

Run `python3 -B verify.py` with NumPy for synthetic tests of the projection, dynamical memory and spectral slopes. The result is a derived regime criterion. Numerical concentration or gap boundaries need joint orientational statistics and a calibrated velocity response.

## Sources and scope

- [Active Turbulence](https://arxiv.org/abs/2104.02122) for the polar, nematic and momentum-conservation distinctions.
- [Scaling transition of active turbulence from two to three dimensions](https://arxiv.org/pdf/2307.15720), especially the planar spectral convention and Figure 3. The slopes there are discussed separately from the bulk benchmark in the problem.

Text and data CC BY 4.0. Code Apache-2.0.
