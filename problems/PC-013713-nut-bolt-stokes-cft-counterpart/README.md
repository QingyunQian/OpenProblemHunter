# PC-13713 · Finite-volume displacement of the two dS Bolt folds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13713) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11398#issuecomment-8162545353) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0d0c0aadbb0119927b16f276c8eb0a0b61c82530/problems/PC-013713-nut-bolt-stokes-cft-counterpart)

**Partial result.** The two local double roots have a real displacement of order V^(−2/3) and a nonzero imaginary displacement of order V^(−1). A polynomial recursion certifies both branches through fourth order in a regular local parameter.

I locate local dS coalescences. I do not determine global thimble coefficients, the CFT saddle set or whether an analytic continuation can give the bulk selection.

## Revision

Credited the known saddle ranking and thresholds, withdrew the no-dual claim and restricted the six AdS samples to numerical evidence.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B fold.py
```

[Output](verification_output.txt). Checks both saddle equations coefficient by coefficient in the quadratic number field.

## Sources

- J.-L. Lehners, NUTs, Bolts and Stokes Phenomena in the No-Boundary Wave Function (Phys. Rev. D 111, 063503, 2025): https://arxiv.org/abs/2402.10501
- T. Hertog, O. Janssen, and J. Karlsson, The Kontsevich-Segal Criterion in the No-Boundary State Constrains Anisotropy (Phys. Rev. D 111, 046008, 2025): https://arxiv.org/abs/2408.02652
- O. Janssen, J. J. Halliwell, and T. Hertog, The no-boundary proposal in biaxial Bianchi IX minisuperspace (Phys. Rev. D 99, 123531, 2019): https://arxiv.org/abs/1904.11602
- N. Bobev, T. Hertog, and Y. Vreys, The NUTs and Bolts of Squashed Holography (JHEP 11, 140, 2016): https://arxiv.org/abs/1610.01497
- T. Hertog and J. Hartle, Holographic No-Boundary Measure (JHEP 05, 095, 2012): https://arxiv.org/abs/1111.6090
- A. Chamblin, R. Emparan, C. V. Johnson, and R. C. Myers, Large N Phases, Gravitational Instantons, and the NUTs and Bolts of AdS Holography (Phys. Rev. D 59, 064010, 1999): https://arxiv.org/abs/hep-th/9808177
- S. A. Hartnoll and S. P. Kumar, The O(N) model on a squashed S^3 and the Klebanov-Polyakov correspondence (JHEP 06, 012, 2005): https://arxiv.org/abs/hep-th/0503238
- D. Anninos, F. Denef, and D. Harlow, The Wavefunction of Vasiliev's Universe (A Few Slices Thereof) (Phys. Rev. D 88, 084049, 2013): https://arxiv.org/abs/1207.5517
- D. Martelli, A. Passias, and J. Sparks, The gravity dual of supersymmetric gauge theories on a squashed three-sphere (Nucl. Phys. B 864, 840, 2012): https://arxiv.org/abs/1110.6400
