# PC-5273 · A residence-time and saturation test for the Cu2O Kerr discrepancy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005273/) · [Solution](proof.md) · [Verifier](verify.py) · [Output](check.txt) · [Public research log](log.md)

Near 7P, the two published scales require about 2.65 microseconds of resonantly fed population weighted by bleaching per particle under a common calibrated model. Even 2 ns of prompt blockade supplies only 0.076% of the contrast. The half-phase scale tests slope-matched reservoirs independently. A 13 microsecond equal-leverage paraexciton fit with a published two-body loss scale predicts 1677 rather than order 10 mW/mm². The steady observables cannot identify the reservoir fractions.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. Inputs are rounded public plot readings and parameters listed in the solution. The script tests the propagation derivative and asymptote, then solves for half-phase intensities. The printed interval from a corner sweep is a sensitivity range. For visual reproduction, use the PDF versions of bulk Figs. 2–3 (pages 3–4, SHA-256 `013585f2bd771c5b4be58cf958d3b5c7cd3184711d1bdc002392e4810d7c82e6`) and cavity Fig. 4, S11 and Sec. 7.3 (pages 14, 27 and 29–30, `dc3f164577242301961428473d72d6f9824fafd68e720af3538004430f96dd87`). Source papers are not redistributed.

## Sources and scope

[Cavity experiment and supplementary equations](https://arxiv.org/pdf/2401.02868), [bulk phase measurement](https://arxiv.org/pdf/2202.09239), [delayed responses](https://arxiv.org/pdf/2409.14960), [bulk ultrafast measurements](https://arxiv.org/pdf/2508.05806), [paraexciton loss scale](https://iopscience.iop.org/article/10.1088/1367-2630/14/5/055024).

A quantitative explanation and identifiability test at figure precision. The component assignment, population delivery, line model, extrapolation of the two-body loss and rate parameters are conditional. No new spectroscopic data or unique microscopic fit is claimed.

Text and original data CC BY 4.0. Code Apache-2.0.
