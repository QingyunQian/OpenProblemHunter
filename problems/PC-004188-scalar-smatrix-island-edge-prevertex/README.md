# PC-4188 · Scalar spectral concentration bounds and a sensitivity test of the prevertex scans

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4188) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12183#issuecomment-8177173865) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7941c399e8ef75a74aaf05c228141e2be5c3b71a/problems/PC-004188-scalar-smatrix-island-edge-prevertex)

**Partial result.** A dispersive moment inequality bounds the spin-zero spectral weight from below using g3 and g4 and quantifies threshold concentration near the upper g3 ratio. The original finite-offset points suggest a face contrast. The two g4 scans disagree even on their common grid, so the minimum is unresolved.

The jump of either threshold observable, the physical feature selecting D and any separation from the ratio minima remain open. The analytic bounds apply under the stated fixed-t dispersion assumptions.

## Revision

The leading spin-two normal combination is corrected, and no sign of the full dual function is assumed. The two original scans and their distinct limitations are now compared.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). Extracted Suite 5b and Suite 7 rows in samples.txt are checked for signs, intermediate threshold coefficient and shared-grid minima.

## Sources

- J. Elias Miro, A. Guerrieri, and M. A. Gumus, The Phases of the Scalar S-Matrix Island (2026): https://arxiv.org/abs/2605.06613
- L. Cordova, Y. He, M. Kruczenski, and P. Vieira, The O(N) S-matrix Monolith, JHEP 04 (2020) 142: https://arxiv.org/abs/1909.06495
- J. Elias Miro, A. Guerrieri, and M. A. Gumus, Bridging positivity and S-matrix bootstrap bounds, JHEP 05 (2023) 001: https://arxiv.org/abs/2210.01502
- A. Guerrieri and A. Sever, Rigorous Bounds on the Analytic S Matrix, Phys. Rev. Lett. 127 (2021) 251601: https://arxiv.org/abs/2106.10257

[Original numerical record](https://github.com/QingyunQian/OpenProblemHunter/blob/7941c399e8ef75a74aaf05c228141e2be5c3b71a/problems/PC-004188-scalar-smatrix-island-edge-prevertex/verification_output.txt). The new check reads published rows as data. It does not rerun the original solver.
