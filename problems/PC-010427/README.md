# PC-10427 · Resolving coherent exchange from independent short propagator columns

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10427) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I give a phase-resolved reconstruction and error bound, and demonstrate it on an isolated two-torsion dispersing billiard with two narrow passages. For 264 and 520 retained states the reconstructed spectra resolve the exchange line at a first-zero resolution of 3.7451×10⁻⁷, using independent runs of length 1/4.

Full complex channel overlaps preserve the two ordered basin histories. An exact Schur complement retains arbitrarily late returns. A direct long-time Hamiltonian reference agrees within 2×10⁻⁶ absolute error on all 29 fine bins in each model, including the adjacent bins around the exchange peak.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy (tested with NumPy 2.4.3 and SciPy 1.17.1). The [captured table](trace/check.txt) uses grid kinetic units. The tolerances in the script are the comparison criteria.

The construction trades propagation time for the number and precision of initial states. The benchmark uses two finite grids of a model internal rotor system. It is not a continuum convergence or a molecular speedup claim.

## Sources

[Molecular chaos review](https://pmc.ncbi.nlm.nih.gov/articles/PMC9857761/), [cross-correlation filter diagonalization](https://doi.org/10.1021/acs.jpca.3c00576), [transfer tensors](https://arxiv.org/abs/1307.7743), [Hyperbolic billiards and statistical physics](https://people.cas.uab.edu/~mosya/papers/ICM.pdf).
