# PC-14736 · Optically thin harmonic projections and a failed repetition test at a coronal null

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014736/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13942#issuecomment-8231304096) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/fd37f524df522115d209e234282dce77ec093e3d/problems/plasma/PC-014736-null-wave-spectroscopy)

**Partial result.** Over z=0.70–1.00, fixed P=7.1 harmonics trained before t=22.7 fail to beat a constant on the held-out interval at all 13 sampled heights. The maximum P/2 amplitude reaches 0.0491 at start 18. I withdraw the inference of a periodic escaping slow wave and its speed from this diagnostic.

An observation model and a test of predictive repetition on digitized simulation output. A traveling transient remains possible. This does not classify the emitting mode or distinguish spontaneous from driven reconnection.

The revision tests periods 7.1, 10 and 14, adds a held-out time block and reports the outermost band. The previous uniform 0.04 bound and the escaping-wave identification are withdrawn.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B window.py with NumPy and Poppler pdfimages. It verifies the paper PDF by SHA-256. An existing copy named wavecor.pdf can be selected via WAVE_DATA_DIR. Compare [the sweep and held-out errors](window.txt). The last five error columns correspond to constant, trend, trend plus fundamental, trend plus both harmonics, and constant plus both harmonics. Earlier interpretation labels in verify.py and the historical report are superseded.

## Sources

- https://openrsi.foundation/openrsi-physics/commons/p/PC-014736/
- https://arxiv.org/html/2601.21520v1
- https://arxiv.org/pdf/2601.21520
- https://arxiv.org/abs/2403.02250
- https://arxiv.org/abs/2505.13859

Text and data CC BY 4.0. Code Apache-2.0.
