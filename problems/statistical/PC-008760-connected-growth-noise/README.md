# PC-8760 · Connected spatial dimension of growth noise in stationary RSOS

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008760/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For two continuations of a stationary RSOS sample I measure the cross-site covariance of accepted deposition fluctuations generated during the observation window. This removes the uniform growth rate, shared prior history and every same-site contribution, including shot noise. The exponent of the resulting block statistic is exactly d for every finite d ≥ 2. It disagrees with the inferred dimension in d = 2 and 3 using independent roughness measurements.

The theorem concerns an operational noise dimension. It does not assert uniqueness among inequivalent temporal filters. Run `python3 -B verify.py` with NumPy and SciPy for finite Markov-chain checks.

## Sources and scope

- [Gomes-Filho, de Castro, Liarte and Oliveira, Eq. (12)](https://arxiv.org/pdf/2402.15576) motivate a spatial correlation exponent for the effective noise.
- [Physics Commons challenge #7650](https://github.com/OpenRSI-Foundation/physics-commons/issues/7650) points out the triviality of positive-density event support and the problem with continuum absolute values.
- [Pagnani and Parisi](https://arxiv.org/abs/1611.08445) and [Marinari, Pagnani and Parisi, Eq. (12) and Table 1](https://arxiv.org/pdf/cond-mat/0005105) give independent stationary roughness estimates for comparison.

Text and data CC BY 4.0. Code Apache-2.0.
