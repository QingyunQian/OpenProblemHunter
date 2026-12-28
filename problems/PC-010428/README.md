# PC-10428 · Path dephasing in two-state Walsh maps with a half-scar and regular controls

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10428) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** With incoming paths and output cells fixed by the nuclear partition, a population contrast detects packet-dependent recombination and vanishes for all digit permutations with conditional spin rotations. On a spin-dressed half-scar at eight base-four digits the probability of the last output digit being zero is 0.68603, falling to 0.25000 after dephasing and 0.39534 with the coupling disabled on the same input. A cyclic relay and a four-step regular population cycle have zero contrast.

This validates specific interference controls. The sensitivity to a specified path phase is packet dependent. It does not diagnose chaos. I use the known classical stretching separately, withdraw the general classifier and distinguish the old fractal product eigenstate from a half-scar on a periodic orbit.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9797#issuecomment-8113216408) gives the cyclic relay counterexample and identifies the earlier product eigenstate and the half-scar literature.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy. [Captured checks](trace/check.txt).

## Sources

[Molecular quantum chaos](https://pmc.ncbi.nlm.nih.gov/articles/PMC9857761/), [Walsh baker eigenstates](https://arxiv.org/abs/math-ph/0512052), [nonadiabatic energy flow](https://doi.org/10.1073/pnas.2221690120).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9797#issuecomment-8113216408) · [Revised argument](proof.md)


Run `OPENBLAS_NUM_THREADS=1 python3 -B halfscar.py` for the new example and regular controls. [Expected output](halfscar.txt).
