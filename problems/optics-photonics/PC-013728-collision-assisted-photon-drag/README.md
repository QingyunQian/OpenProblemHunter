# PC-13728 · A conserving collision-assisted mechanism for backward s-polarized photon drag in gold

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013728/) · [Solution](proof.md) · [Check](verify.py) · [Research record](log.md)

A single momentum-dependent elastic scattering law produces both indirect Drude absorption and a dispersive mobility. With an Au thermopower calibration it gives backward flow at 0.83, 0.95 and 1.55 eV and a glass/free s-signal ratio of 1.453. The electronic recoil is negative even before mobility weighting in this example. The lattice takes the complementary impulse. Direct finite-recoil quadrature verifies the sign and size.

## Reproduction

Run `python3 -B verify.py` with NumPy and SciPy. The script checks the low-transfer continuation, thermal calibration and optical coefficients, then prints the diagnostics in [check.txt](check.txt).

## Sources and scope

[Strait et al., Eqs. 1–2, Table I and Fig. 3](https://arxiv.org/pdf/1812.01673), [NIST project](https://www.nist.gov/programs-projects/photon-drag-metal-films), [Baheti et al., bulk gold reference at 300 K](https://www.cmu.edu/me/malen/Lab_Website/Publications_files/BahetiNanoLetters2008.pdf).

Constructive explanation in the specified smooth Drude setting. The disorder spectrum is a testable hypothesis. Bulk thermopower serves as an independent scale, not a measurement on this film. A unique identification of the scattering potential or an absolute spectral fit is not claimed.

Text and original data CC BY 4.0. Code Apache-2.0.
