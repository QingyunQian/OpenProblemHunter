# PC-3252 · Cubic-mode selection and the apparent 0.4 edge

**Partial result.** The definitions permit different edges at the same low-frequency power. The model cores decouple from the host through third order. The illustrative search law assumes a competitor count, score range and sample size. No fit to a measured mode search or explanation for an observed edge near 0.4 in a specific glass is claimed.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003252/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The definitions permit both a gapless shape distribution and an adjustable gap at identical low-frequency power. The search example is a sensitivity test with assumed inputs. In the fully connected oscillator model of the second reference, localized angular minima with ratios 0.11450 and 0.34274 occur at N = 1024.

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` to reproduce both witnesses, test the sampling law and summarize [the survey](survey.csv). Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py repeat.csv` to regenerate its 64 rows under another filename. The first argument is an output filename. Tested in Python 3.12 with NumPy 2.2.6 and SciPy 1.15.3. Last digits and basin selection in nonconvex quenches can depend on the numerical environment. The analytic results are independent of these simulations.

## Sources and scope

- [Lerner and Bouchbinder, Low-energy quasilocalized excitations in structural glasses](https://arxiv.org/pdf/2108.13859), especially Fig. 11 and the discussion of soft potentials.
- [Suda, Lerner and Bouchbinder, Predicting activation-barrier and plasticity-onset statistics in a model of glasses](https://arxiv.org/pdf/2610.09619), Eq. (1), Fig. 1 and the sampling appendices.

Text and data CC BY 4.0. Code Apache-2.0.
