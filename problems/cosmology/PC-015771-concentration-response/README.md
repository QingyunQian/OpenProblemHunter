# PC-15771 · Transferring a formation response from primordial amplitude to baryon compensation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015771/)

At fixed mass, moving probability across *fixed* concentration cuts changes the bias of the tails. A formation-history model calibrated only on a second response experiment predicts the two tail shifts for the twelve mass–redshift samples in the published CIP experiment. The main tests use the splitting, for which the overall abundance response cancels.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

In Python 3 with NumPy 2.2.6, SciPy 1.15.3 and CAMB 2.1.0 run `python -B verify.py`. The two digitizations and analysis are included. The code computes three linear spectra, derives response coefficients, checks the inferred sign and compares the predictions with the digitized points. No simulation catalogue or external data download is needed. Approximate values from the figures are suitable for scale comparisons only.

## References

- [Barreira, Sec. 4.1 and Fig. 3, CIP response data](https://arxiv.org/pdf/2302.01927)
- [Lazeyras et al., Fig. 4, primordial-amplitude calibration](https://arxiv.org/pdf/2209.07251)
- [Zentner, Sec. VII C, halo formation times](https://arxiv.org/pdf/astro-ph/0611454)

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
