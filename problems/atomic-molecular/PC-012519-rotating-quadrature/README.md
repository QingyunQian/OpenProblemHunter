# PC-12519 · A near-single-cycle circular readout and its duration limit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012519/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14332#issuecomment-8211912124) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/57ab08e880af49c6c7093826e99170d670c646ab/problems/atomic-molecular/PC-012519-rotating-quadrature)

**Partial result.** For a calibrated circular mode a nonzero first angular harmonic permits recovery of the phase quadrature. In the hydrogen SFA example its integrated modulus falls from 0.470 to 0.056 to 0.000020 over one to three nominal Gaussian cycles.

Partial result for near-single-cycle circular driving. The roughly 70 fs linearly polarized regime of Ma et al. remains open.

Circular photoelectron carrier-phase readout is established for coherent fields. Ma et al. identified only the amplitude signal in their displaced-BSV configuration. The increment is a same-mode joint inverse, an amplitude-only null and a quantitative angular-count test for the orthogonal noise. I add a three-grid pulse-duration comparison and a bound on the inverse error.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy using the archived sfa.txt, or pass --full to regenerate the spectra. Run python3 -B duration.py with NumPy and a C++17 g++ compiler to reproduce [the duration control](duration.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012519/)

- [Ma et al., displaced-BSV electron noise and phase question](https://arxiv.org/pdf/2610.31811)
- [Dietrich, Krausz and Corkum, coherent carrier-phase readout](https://opg.optica.org/ol/abstract.cfm?uri=ol-25-1-16)
- [Li et al., distinct two-colour approach](https://arxiv.org/abs/2610.16077)
