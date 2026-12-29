# PC-12321 · A bin-aware exclusion of one Poisson reset clock and a matched-contrast test for hBN

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012321/) · [Solution](proof.md) · [Check](verify.py) · [Research record](log.md)

For calibrated 1 mW data, even with three tabulated errors plus 0.02 per value, a single stationary independent Poisson redraw clock requires short-lag contrast ≥0.10007 at 1.30 ns against an upper bound of 0.07590. Any common positive mixture of centered Gaussian increments at the long reference requires contrast ≤0.24898 at 0.45 ns against a lower bound of 0.27585. Both tests assume exponential homogeneous coherence. The two early curves pass a Gaussian shape check. A calibrated harmonic test separates the proposed models at matched first contrast.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy from this directory. The script checks the deposited file digests (including reconstruction of CRLF), reproduces the deterministic bounds and fits, and simulates both the frequency increments and the photon statistics. The raw input tables are in [raw](raw/). Compare [check.txt](check.txt).

## Sources and scope

[Delteil, Buil and Hermier, PCFS of a B center](https://arxiv.org/abs/2511.11428), Eqs. 6–7, Figs. 5–9 and supplement. [Source data by the same authors](https://zenodo.org/records/18771837), version 1, CC BY 4.0, files for Figs. 5a–d, 6, 9b and S4a. The included tables retain the data and headers with normalized line endings.

A model-class test on the released 405 nm experiment, including finite lag bins, error sensitivity and a count-budgeted measurement. The bound assumes accurate delay-dependent calibration. The long-lag bound also needs a common positive phase weighting. More general jumps and non-Gaussian continuous motion are not uniquely identifiable from these observations.

Text CC BY 4.0. Code Apache-2.0. The seven data files under raw are by Delteil, Buil and Hermier, CC BY 4.0 as linked above.
