# PC-14736 · Height-dependent reversal of the projected harmonic ordering near an oscillating magnetic null

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014736/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13942#issuecomment-8207733664) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1507e3672cf3f3b6a598f0edc6df692fd8bc6c93/problems/plasma/PC-014736-null-wave-spectroscopy)

**Partial result.** At start time 14 the flat-response intensity proxy has median amplitudes (P, P/2) of (0.0141, 0.0619) at z=0.20–0.65 and (0.0733, 0.0326) at z=0.70–1.00. The ordering reverses with height.

These estimates are from a published image and a specified projection model. A strong inner harmonic does not establish outward energy transport. No discrimination test against a simulated incoming wave is claimed.

The new height and start-time audit tests the outer interval highlighted by the reviewer and distinguishes it from the trapped oscillations identified by Schiavo et al.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and Poppler pdfimages. Run python3 -B audit.py for the height comparison. Run python3 -B verify.py with NumPy 2 for the original inner projections. Both accept WAVE_DATA_DIR containing wavecor.pdf or fetch the source and check its digest. Compare [audit.txt](audit.txt) and [check.txt](check.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-014736/)

[Schiavo et al.](https://arxiv.org/html/2601.21520v1), [Fig. 8 data](https://arxiv.org/pdf/2601.21520), [Kumar et al.](https://arxiv.org/abs/2403.02250), [bright point reversal](https://arxiv.org/abs/2505.13859).

Text and data CC BY 4.0. Code Apache-2.0.
