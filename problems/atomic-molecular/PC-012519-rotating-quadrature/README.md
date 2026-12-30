# PC-12519 · Cancellation of the momentum-integrated harmonic in circular readout

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012519/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14332#issuecomment-8228525375) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/3236b18dd73c95a82f726fc9ea2fed51624ffff5/problems/atomic-molecular/PC-012519-rotating-quadrature)

**Partial result.** For a calibrated circular mode a nonzero first angular harmonic permits recovery of the phase quadrature. In the hydrogen SFA example its integrated modulus falls from 0.470 to 0.056 to 0.000020 over one to three nominal Gaussian cycles. Summing radial-bin moduli before normalization gives 0.194 and 0.233 at three and four cycles, respectively. This precludes a general duration cutoff from the integrated statistic.

Partial result for near-single-cycle circular driving. The roughly 70 fs linearly polarized regime of Ma et al. remains open.

I reproduce the radial-bin control suggested in review and identify its value with the optimal phase-aligned harmonic for a calibrated reference.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy using the archived sfa.txt, or pass --full to regenerate the spectra. Run python3 -B duration.py with NumPy and a C++17 g++ compiler to reproduce [the duration control](duration.txt).

For the extended comparison run python3 -B audit.py and compare [audit.txt](audit.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012519/)

- [Ma et al., displaced-BSV electron noise and phase question](https://arxiv.org/pdf/2610.31811)
- [Dietrich, Krausz and Corkum, coherent carrier-phase readout](https://opg.optica.org/ol/abstract.cfm?uri=ol-25-1-16)
- [Li et al., distinct two-colour approach](https://arxiv.org/abs/2610.16077)
