# PC-13725 · Sharp depth bounds and nonuniqueness in gated boron-vacancy readout

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013725/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The published signals constrain weighted profiles and rule out a simple shared interpretation. At the measured probe standoff, 3% optical quenching from one-sign conversion in a uniform 15 nm film implies at most 8.14% NV loss. The two experiments used different devices. I derive quantitative depth limits, give three-state profiles for both devices, check the gate data, and exhibit the remaining ambiguity of the two dark charge states.

Run `python3 -B verify.py` with NumPy and SciPy. The script includes the figure readings and all model parameters. The numerical profiles are realizations of the data constraints, not unique microscopic determinations.

## Sources and scope

- [Melendez et al.](https://arxiv.org/pdf/2504.09432), [published article](https://www.nature.com/articles/s41467-026-70545-6) and [supplementary PDF from the PMC open-access archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC13103406.1/41467_2026_70545_MOESM1_ESM.pdf), Notes 1 and 8, Figs. S4 and S26. These identify the gating device and its actual probe.
- [Fraunié et al.](https://arxiv.org/pdf/2501.18206), Figs. 1 and 2, for the photoluminescence curves, thin active layer, implanted control and comparison with the thick flake.

Text and data CC BY 4.0. Code Apache-2.0.
