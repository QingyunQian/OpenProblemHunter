# PC-4787 · A finite-band cooling bound and an age test for steep blazar breaks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004787/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For an unbounded injection power law with common index q ≥ 2, no positive superposition of steady quadratic-loss, constant-escape spectra can give two optically thin synchrotron indices separated by more than 1/2. Harder injection has a calculable exception. Delayed emission gives a tunable larger break and predicts a response to a change of injection distinguishable from two exactly spectrum-matched homogeneous alternatives.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Böttcher's review](https://arxiv.org/pdf/2012.13302) and [Sol & Zech](https://arxiv.org/abs/2211.03580) for the jet context and the anomalous-break question. The characteristic solution and asymptotic cooling break are standard.
* [Abdo et al. 2011, Mrk 501 SSC model parameters](https://inaoe.repositorioinstitucional.mx/jspui/bitstream/1009/1797/1/1%20Abdo_2011_ApJ_727_129.pdf#page=18) and [Liodakis et al. 2022, IXPE](https://arxiv.org/pdf/2209.06227) for the distinct spectral and polarimetric examples. They cover different epochs.

Text and data CC BY 4.0. Code Apache-2.0.
