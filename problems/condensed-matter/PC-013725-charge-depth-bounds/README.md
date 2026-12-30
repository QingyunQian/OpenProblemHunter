# PC-13725 · Sharp depth bounds and nonuniqueness in gated boron-vacancy readout

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013725/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

**Partial result.** With a uniform 15 nm layer and the stated response kernels, 3% optical quenching by one-sign conversion gives at most 8.14% NV loss. A continuous family of fitted profiles has identical NV output. The illustrative loss-only model fails the implanted optical control. Neither the depth profile nor the dark charge state is determined.

Run `python3 -B verify.py` with NumPy and SciPy. The script includes the figure readings and all model parameters. The numerical profiles illustrate selected fits and include a failed control.

## Sources and scope

- [Melendez et al.](https://arxiv.org/pdf/2504.09432), [published article](https://www.nature.com/articles/s41467-026-70545-6) and [supplementary PDF from the PMC open-access archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC13103406.1/41467_2026_70545_MOESM1_ESM.pdf), Notes 1 and 8, Figs. S4 and S26. These identify the gating device and its actual probe.
- [Fraunié et al.](https://arxiv.org/pdf/2501.18206), Figs. 1 and 2, for the photoluminescence curves, thin active layer, implanted control and comparison with the thick flake.

Text and data CC BY 4.0. Code Apache-2.0.
