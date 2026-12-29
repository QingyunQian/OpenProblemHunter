# PC-14490 · Area variation required for winding in a fixed-mass scalar Kerr family

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14490) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11246#issuecomment-8161298199) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-014490-kerr-exceptional-points-dynamical-overtone)

**Partial result.** A closed path clearing a vertical area interval of half-width d at an exceptional point requires negative area variation of at least 2d per net turn. The bound is sharp. Monotone Kerr area forbids a closed traversal.

This addresses path admissibility at fixed field mass under an instantaneous Kerr area hypothesis. Signal survival, transfer on open paths, actual accretion and time-dependent Klein–Gordon evolution remain unresolved.

## Revision

Withdrew the universal damping argument, unconverged late-time interpretations and dynamical claims based on frozen propagators. The prior extraction methods disagree.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B winding.py
```

[Output](verification_output.txt). Exact crossing and area variation checks on sharp polygons in both orientations, including an open monotone arc with explicit closure.

## Sources

- J. P. Cavalcante, M. Richartz, and B. Carneiro da Cunha, Ergodic Hysteresis of the Kerr black hole spectrum: https://arxiv.org/abs/2511.16640
- J. P. Cavalcante, M. Richartz, and B. Carneiro da Cunha, Exceptional Point and Hysteresis in Perturbations of Kerr Black Holes, Phys. Rev. Lett. 133, 261401 (2024): https://arxiv.org/abs/2407.20850
- J. P. Cavalcante, M. Richartz, and B. Carneiro da Cunha, Massive scalar perturbations in Kerr black holes: Near extremal analysis, Phys. Rev. D 110, 124064 (2024): https://arxiv.org/abs/2408.13964
- T. J. Milburn, J. Doppler, C. A. Holmes, S. Portolan, S. Rotter, and P. Rabl, General description of quasi-adiabatic dynamical phenomena near exceptional points, Phys. Rev. A 92, 052124 (2015): https://arxiv.org/abs/1410.1882
- J. Doppler et al., Dynamically encircling an exceptional point for asymmetric mode switching, Nature 537, 76 (2016): https://arxiv.org/abs/1603.02325
- S. R. Dolan, Instability of the massive Klein-Gordon field on the Kerr spacetime, Phys. Rev. D 76, 084001 (2007): https://arxiv.org/abs/0705.2880
- H. Koyama and A. Tomimatsu, Asymptotic tails of massive scalar fields in Schwarzschild background, Phys. Rev. D 63, 064032 (2001): https://arxiv.org/abs/gr-qc/0103086
