# PC-13728 · Conditional collision-assisted drag polarity and an infrared magnitude shortfall

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013728/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14085#issuecomment-8209445894) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/04f1071c5554de5be8b45139d133a4cf0f832eeb/problems/optics-photonics/PC-013728-collision-assisted-photon-drag)

**Partial result.** A steep elastic scattering spectrum can reverse the calculated drag. At 0.83 and 0.95 eV the glass-side estimates at the adopted lossless scale reach only 3.045 and 3.048 GV/(N s), below the readings 5.2 and 4.6.

Conditional sufficient model for a sign reversal. No static scatterer or independent elastic calibration in a smooth Au film has been established.

This revision adds the required signed efficiencies and throughput bounds from the two Fig. 3(b) readings in the review. I withdraw the microscopic calibration claim.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py using NumPy and SciPy. See [recomputed output](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013728/)

[Strait et al., Eqs. 1–2, Table I and Fig. 3](https://arxiv.org/pdf/1812.01673), [NIST project](https://www.nist.gov/programs-projects/photon-drag-metal-films), [Baheti et al., bulk gold reference at 300 K](https://www.cmu.edu/me/malen/Lab_Website/Publications_files/BahetiNanoLetters2008.pdf).
