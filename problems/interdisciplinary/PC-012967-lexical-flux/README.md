# PC-12967 · Stationary word frequencies with directional lexical turnover

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012967/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A model of changing context demand and competition for usage gives near-Zipfian frequencies, superlinear traffic across frequency thresholds and several scales of rank diversity. The same model admits correlated topic shocks and unusually stable function and core words at matched ranks. The frequency and flux exponents are linked, so fixing the response to rarity in one range predicts the flux exponent in another.

Run `python3 -B verify.py` with NumPy for a synthetic simulation of the joint process. The empirical comparison uses published summaries. The construction establishes a possible mechanism and makes falsifiable predictions. It does not identify a unique historical cause.

## Sources and scope

- [Piantadosi (2014)](https://sites.socsci.uci.edu/~lpearl/courses/readings/Piantadosi2014InPress_ZipfsLaw.pdf) on changing frequencies and context dependence.
- [Pechenick, Danforth and Dodds](https://arxiv.org/pdf/1503.03512), especially Figures 4 and 5, for the English-fiction frequency and flux slopes.
- [Cocho et al.](https://arxiv.org/abs/1505.03783) for rank diversity and the three regimes.
- [Ruck et al.](https://arxiv.org/abs/1703.10698) for neutral copying with turnover and [Quijano, Dale and Sindi](https://arxiv.org/abs/2107.09948) for multilingual tests of rank stability.

Text and data CC BY 4.0. Code Apache-2.0.
