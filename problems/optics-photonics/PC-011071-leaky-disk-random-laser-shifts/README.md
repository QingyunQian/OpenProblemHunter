# PC-11071 · A corrected SVEA shift criterion and three reproducible finite-disk tests

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011071/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15264#issuecomment-8229974581) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/357cfc93e91ccb46631122c81df598ea0f85c8c1/problems/optics-photonics/PC-011071-leaky-disk-random-laser-shifts)

**Partial result.** The SVEA collective shift has an additional factor (1+r²)/(1−σr) at r=δ/γ. Finite-disk median ratios are 0.163, 0.086, 0.119 in SVEA and 0.308, 0.202, 0.150 without it at kₐR=10,20,30 for one disorder seed.

Only a conditional algebraic criterion and a finite numerical example. No bound uniform in size, typicality claim or conclusion about diffusive scaling is retained.

I withdraw Tables 1–4 and the assertions concerning the larger disks and independent-width selection. All numerical claims here use the packaged three-case run. The bounds below keep the extra factor.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 identity.py for the rational checks and python3 screen.py for the three solves using NumPy and SciPy with one BLAS thread. [Algebra](check.txt) and [fresh solves](screen.txt).

## Sources

- H. E. Tureci, L. Ge, S. Rotter, and A. D. Stone, "Strong Interactions in Multimode Random Lasers", Science 320, 643–646 (2008): https://arxiv.org/abs/0805.4496
- H. E. Tureci, L. Ge, S. Rotter, and A. D. Stone, Supporting Online Material for "Strong Interactions in Multimode Random Lasers" (2008): https://arxiv.org/abs/0805.4497
- L. Ge, "Steady-state Ab Initio Laser Theory and its Applications in Random and Complex Media", PhD Thesis, Yale University (May 2010): https://www.eng.yale.edu/stonegroup/publications/LiThesis.pdf
- H. E. Tureci, A. D. Stone, and B. Collier, "Self-consistent multimode lasing theory for complex or random lasing media", Phys. Rev. A 74, 043822 (2006): https://arxiv.org/abs/cond-mat/0605673
- H. E. Tureci, A. D. Stone, and L. Ge, "Theory of the spatial structure of nonlinear lasing modes", Phys. Rev. A 76, 013813 (2007): https://arxiv.org/abs/cond-mat/0610229
- H. E. Tureci, A. D. Stone, L. Ge, S. Rotter, and R. J. Tandy, "Ab initio self-consistent laser theory and random lasers", Nonlinearity 22, C1–C18 (2009): https://arxiv.org/abs/0811.3542
- L. Ge, Y. D. Chong, and A. D. Stone, "Steady-state ab initio laser theory: Generalizations and analytic results", Phys. Rev. A 82, 063824 (2010): https://arxiv.org/abs/1008.0628
