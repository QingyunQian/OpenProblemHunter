# PC-15917 · No optimal H1 nonlinearity under a calibrated binary spike model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015917/) · [Solution](proof.md) · [Verifier](verify.py) · [Output](check.txt) · [Public research log](log.md)

For a stationary Gaussian mixture of relaxation times, arbitrary fixed linearly independent finite filters and a 2 ms conditional Bernoulli spike model, the full-train supremum is 178.84 bits/s at 70 and 300 spikes/s mean and peak. No measurable map attains it. All maximizing sequences approach two levels but average to a flat response at every fixed resolution. The four-variance H1 projections instead show over 37-fold velocity contrast.

## Reproduction

Run `python3 -IB verify.py` for the entropy bounds, stripe codes and conversion from the measured row ranges. To repeat the image extraction, run `python3 -IB verify.py br.pdf` with Poppler `pdfimages` and the linked Brenner et al. PDF (SHA-256 `f3e112c72c0d737e72e10ddf08c8574716e482b1f15d215daadc70a91fa952d2`). The first 65 exponentials suffice for the floating-point diagnostics. The theoretical result uses the infinite spectrum. The numerical gap estimates use exact mean calibration in the limit of bisection, a floor of 1e-200 for the exponential and an entropy continuity bound. Tiny estimated gaps refer to the mathematical family, not to floating-point accuracy.

## Sources and scope

[Bialek, Sec. 3](https://arxiv.org/pdf/2401.15538), [Brenner et al., Figs. 5–6](https://www.princeton.edu/~wbialek/our_papers/brenner%2Bal_00a.pdf), [H1 bin model](https://journals.physiology.org/doi/abs/10.1152/jn.00440.2007?doi=10.1152%2Fjn.00440.2007), [natural motion peak rates](https://journals.physiology.org/doi/abs/10.1152/jn.00308.2005).

Full model-specific answer. I use independently anchored bin, mean and peak parameters. Conditional independence across bins and a narrow mixture of exponential stimulus covariances are explicit modeling choices. I treat the 2 and 10 ms correlation times separately. Only projections are published, so the comparison tests a necessary condition for joint agreement.

Text and original data CC BY 4.0. Code Apache-2.0.
