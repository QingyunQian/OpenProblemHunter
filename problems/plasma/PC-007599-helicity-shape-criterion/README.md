# PC-7599 · What a Batchelor spectrum can decide about magnetic decay

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007599/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

In fully self-similar decay with nonzero conserved helicity variance the trajectory is forced to follow the Hosking scaling. The stated initial spectrum and large Lundquist number do not by themselves select either curve. Two ensembles with identical complete magnetic spectra have different zero-wavenumber helicity variance. Independent control of three instantaneous moment rates gives a second obstruction even in the positive-variance class.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy, one BLAS and FFT thread. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Zhou, Sharma and Brandenburg](https://arxiv.org/abs/2206.07513) for measurement of the Hosking integral. [Hew et al.](https://arxiv.org/abs/2511.09543) for the large-separation conservation conditions. [Anandavijayan and Bhat](https://arxiv.org/html/2601.17955v1) for the competing anastrophy interpretation. [Kasselmann et al.](https://arxiv.org/abs/2606.02617) for helical transfer and high-resolution evidence.

Text and data CC BY 4.0. Code Apache-2.0.
