# PC-9800 · Fluid-rest-frame spectra and signed work in a transient obstacle experiment

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009800/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14357#issuecomment-8212573441) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/72e67a54f1c871b244623b0a9b1df81f42271a9c/problems/fluid-dynamics/PC-009800-grid-work-and-transfer)

**Partial result.** Removing the imposed winding gives weak-grid potential work 7.47 versus upscale export 1.46, yet the band-to-infrared ratio is only 1.028. After grid removal the pulsed and unpulsed ratios are 1.613 and 1.584 respectively. Temporal accumulation and a spectral excess remain distinct.

This calculation concerns a transient with one initial noise realization. I withdraw the strong pulse-specific spectral explanation and any universal bottleneck or continuity criterion.

The new calculation transforms the field before forming the weighted velocity, differentiates that same observable and regenerates the spectra, budget and vortex diagnostics for all trials. The earlier laboratory-frame tables are superseded.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Use python3 -B rest.py to read [rest.npz](rest.npz) and independently rerun the first checkpoint, or python3 -B rest.py --generate to regenerate every case. Compare the case summaries with [rest.txt](rest.txt). The old verify.py and budget.npz retain the superseded frame. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-009800/)

[Bradley and Anderson, Eqs. (29)–(41) and grid experiment](https://arxiv.org/abs/1204.1103) · [Reeves et al., Figs. 3–4](https://arxiv.org/abs/1209.5824) · [Point-vortex transport comparison](https://arxiv.org/abs/1411.5755)
