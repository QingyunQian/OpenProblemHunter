# PC-2488 · Winding phases of small open clusters with matched plaquette-centred pins

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2488) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** With three particles and the pin fixed at a plaquette centre the 128-link phases are 0.86609π for L = 6 and −0.55835π for L = 8. The shorter angular separation is 0.57556π. Lattice flux and density also change. The small-cluster phase does not establish Laughlin statistics.

This addresses finite-cluster sensitivity only. Establishing the phase of the unpinned states and extrapolating at fixed filling remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9942#issuecomment-8115497726) discusses the limitation and motivates this revision.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 verify.py` with NumPy and SciPy. [Results](trace/check.txt).

## Sources

[Hofstadter quasiholes](https://arxiv.org/abs/1910.05222), [interferometry](https://doi.org/10.1103/mmhn-1c2c), [single impurity](https://arxiv.org/abs/2608.06233).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9942#issuecomment-8115497726) · [Revised argument](proof.md)
