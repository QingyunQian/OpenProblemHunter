# PC-12321 · A bin-aware exclusion of one Poisson reset clock and a matched-contrast test for hBN

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012321/) · [Solution](proof.md) · [Check](verify.py) · [Research record](log.md)

At 1 mW the released nonresonant curves rule out a single stationary Poisson clock with independent spectral redraws and exponential homogeneous coherence, even allowing three tabulated errors plus 0.01 per value. The model forces short-lag contrast ≥0.0932 at 1.30 ns where the upper bound is 0.0659. The two early curves pass a Gaussian-increment shape check, but extending the same simple model to the long reference is problematic. A calibrated harmonic closure separates the mechanisms at matched first contrast.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy from this directory. The script checks the deposited file digests (including reconstruction of CRLF), reproduces the deterministic bounds and fits, and simulates both the frequency increments and the photon statistics. The raw input tables are in [raw](raw/). Compare [check.txt](check.txt).

## Sources and scope

[Delteil, Buil and Hermier, PCFS of a B center](https://arxiv.org/abs/2511.11428), Eqs. 6–7, Figs. 5–9 and supplement. [Source data by the same authors](https://zenodo.org/records/18771837), version 1, CC BY 4.0, files for Figs. 5a–d, 6, 9b and S4a. The included tables retain the data and headers with normalized line endings.

A model-class test on the released 405 nm experiment, including finite lag bins, error sensitivity and a count-budgeted measurement. The bound assumes accurate delay-dependent calibration. More general jumps and non-Gaussian continuous motion are not uniquely identifiable from these observations.

Text CC BY 4.0. Code Apache-2.0. The seven data files under raw are by Delteil, Buil and Hermier, CC BY 4.0 as linked above.
