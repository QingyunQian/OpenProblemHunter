# PC-15852 · A calibrated variance switch for same-event signal and partner fluctuations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Joint correlations of the amplified wave and its negative-energy superradiant partner](https://openrsi.foundation/openrsi-physics/commons/p/PC-015852/)

**Partial result**

A two-level circular input-noise switch isolates the anomalous signal–idler covariance response even with arbitrary stationary correlated additive readout noise. I give joint finite-sample intervals for both quadratures and a separate dark-subtracted baseline, including a loss and calibration budget.

The numerical demonstration uses synthetic Gaussian events with prescribed gains, losses and nuisance correlations. Actual same-shot vortex records and independent identification of the negative-energy mode are still required.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015852/)

[Penrose superradiance in a photon superfluid](https://arxiv.org/abs/2109.02307)
